#' Mixed-binomial (logit-normal) exon-usage test -- the rMATS proxy (single-cell)
#'
#' Single-cell DTU test in the mixed-binomial parameterization: a binomial GLMM with
#' an observation-level (per-cell) random effect that induces logit-normal
#' overdispersion. This is jaquino's "mixedbinomial" arm, whose DESIGN INTENT is to
#' proxy rMATS -- so its dispersion follows **rMATS logit-normal logic** as the
#' primary mode, with an empirical-Bayes variant for comparison.
#'
#' Structure matches the beta-binomial reference (`test_model_glmmTMB_EB`): ONE
#' glmmTMB fit of `cbind(y, n-y) ~ 0 + groups + (1 | id)` with the random-effect
#' variance FIXED via `map`, then a Wald test of the case-vs-control group contrast
#' on the logit scale. This single-fit + fixed-variance + contrast structure avoids
#' jaquino's asymmetric full/reduced LRT, in which the full and reduced models
#' differed in BOTH the mean and the random structure (conflating the two effects).
#'
#' Dispersion modes (the `disp` argument):
#'  - "rmats" (primary): the logit-normal variance is SHARED across conditions and
#'    fixed at rMATS-turbo's regularized value `max(0.01, 10 * var(psi_hat))`, with
#'    psi_hat = y/n and the empirical variance pooled within group. rMATS applies this
#'    psi-scale variance as the logit-scale spread (a known rMATS scale inconsistency);
#'    we reproduce it faithfully so the arm is a true rMATS proxy. See
#'    `rmats_logitnormal_var`.
#'  - "EB": the variance is empirical-Bayes-moderated through the SAME shared
#'    `moderate_phi_log_scale` moderator as the other models (`estimate_logitnormal_var`
#'    emits the RE SD as `phi`, so moderation happens on the log-SD = glmmTMB `theta`
#'    scale, and `z_mod` is used directly as the fixed `theta`).
#'
#' STATUS: implemented to the reference pattern; requires validation on real events
#' (glmmTMB (1|id) variance-fixing via map on `theta`, and the group contrast).

## ---- rMATS-style regularized logit-normal variance ---------------------------
#' rMATS-turbo's regularized PSI variance for one event: max(0.01, 10 * var(psi_hat)),
#' with the empirical variance pooled within group (condition-specific means removed).
#' This is the variance rMATS fixes its logit-normal spread at (used here on the
#' logit-scale random effect, matching rMATS's own psi-var-as-logit-var usage).
#' @param dd one event's rows: y (=diff/inclusion), n (=total), groups.
#' @return a single positive variance (numeric).
#' @export
rmats_logitnormal_var <- function(dd) {
  dd <- dd[dd$n > 0, ]
  psi <- dd$y / dd$n
  g   <- as.character(dd$groups)
  # pooled within-group variance: remove each condition's mean, then combine.
  ss <- 0; dfree <- 0
  for (lvl in unique(g)) {
    p <- psi[g == lvl]
    if (length(p) >= 2) { ss <- ss + sum((p - mean(p))^2); dfree <- dfree + (length(p) - 1) }
  }
  var_emp <- if (dfree > 0) ss / dfree else stats::var(psi)
  if (!is.finite(var_emp)) var_emp <- 0
  max(0.01, 10 * var_emp)                      # rMATS-turbo regularization
}

## ---- per-event logit-normal variance estimate (for the EB variant) -----------
#' Estimate the logit-normal (observation-level) variance per event under the full
#' design. Analog of `phi_estimate_glmmTMB` / `estimate_theta`; emits the SAME columns
#' so the shared `moderate_phi_log_scale` EB moderator consumes it unchanged. The
#' random-effect SD is reported as `phi` (so moderation is on the log-SD = glmmTMB
#' `theta` scale); identifiability = mixed-binomial vs plain-binomial LRT.
#' @param dd one event's rows: gene, event, y (=diff), n, groups.
#' @return data.frame(gene, event, phi, var_phi, identifiable) or NULL.
#' @export
estimate_logitnormal_var <- function(dd) {
  gene  <- unique(dd$gene)
  event <- unique(dd$event)
  d <- .mixed_binom_data(dd)
  if (is.null(d)) return(NULL)
  full <- length(unique(d$groups)) >= 2
  form <- stats::as.formula(
    paste0("cbind(y, ref) ~ ", if (full) "0 + groups" else "1", " + (1 | id)"))
  # plain-binomial null (no random effect) to test whether the logit-normal
  # overdispersion is identifiable -- mirrors the betabinomial-vs-binomial check.
  form0 <- stats::as.formula(
    paste0("cbind(y, ref) ~ ", if (full) "0 + groups" else "1"))
  m0 <- tryCatch(glmmTMB::glmmTMB(form0, data = d, family = stats::binomial),
                 error = function(e) NULL)
  m1 <- tryCatch(glmmTMB::glmmTMB(form, data = d, family = stats::binomial),
                 error = function(e) NULL)
  if (is.null(m1) || is.na(stats::logLik(m1))) return(NULL)

  vc_re <- tryCatch(glmmTMB::VarCorr(m1)$cond$id, error = function(e) NULL)
  if (is.null(vc_re)) return(NULL)
  re_var <- as.numeric(vc_re[1, 1])            # logit-normal variance
  re_sd  <- sqrt(re_var)                        # phi = SD -> moderate on log-SD (theta)
  if (!is.finite(re_sd) || re_sd <= 0) return(NULL)

  # Var(theta) where theta = log(SD); delta -> Var(SD) = SD^2 * Var(theta), so the
  # moderator's var_z = var_phi/phi^2 recovers Var(theta) exactly (log-SD scale).
  vc <- tryCatch(stats::vcov(m1, full = TRUE), error = function(e) NULL)
  th_row <- if (!is.null(vc)) grep("^theta", rownames(vc)) else integer(0)
  var_theta <- if (length(th_row) == 1) vc[th_row, th_row] else NA_real_
  var_sd <- (re_sd^2) * var_theta               # delta method: Var(SD)

  identifiable <- FALSE
  if (!is.null(m0) && !is.na(stats::logLik(m0))) {
    test <- tryCatch(stats::anova(m1, m0, test = "LRT"), error = function(e) NULL)
    if (!is.null(test) && !is.na(test$`Pr(>Chisq)`[2]) && test$`Pr(>Chisq)`[2] < 0.05)
      identifiable <- TRUE
  }
  data.frame(gene = gene, event = event, phi = re_sd,
             var_phi = var_sd, identifiable = identifiable,
             stringsAsFactors = FALSE)
}

## ---- the test ---------------------------------------------------------------
#' Mixed-binomial (rMATS-proxy) exon-usage test, logit-normal variance fixed.
#' @param dd one event's rows: gene, event, y (=diff), n, groups; plus `z_mod`
#'   (moderated log-SD from `moderate_phi_log_scale`) when disp = "EB".
#' @param L contrast matrix over the fit's fixef; the case-vs-control group contrast
#'   is built here (`.mixed_contrast`) if L is NULL.
#' @param model_label written to the `model` column.
#' @param disp "rmats" (fixed rMATS variance, primary) or "EB" (moderated variance).
#' @return data.frame(gene,event,contrast,LRT,p.value,model,phi,effect_size) or NULL.
#' @export
test_model_mixedbinom <- function(dd, L = NULL, model_label = "mixedbinom_rmats",
                                  disp = c("rmats", "EB")) {
  disp  <- match.arg(disp)
  gene  <- unique(dd$gene)
  event <- unique(dd$event)
  d <- .mixed_binom_data(dd)
  if (is.null(d) || length(unique(d$groups)) < 2) return(NULL)
  if (mean(d$y) == 0) return(NULL)

  # target theta = log(SD) of the (1|id) logit-normal random effect, fixed via map.
  if (disp == "rmats") {
    target_log_sd <- 0.5 * log(rmats_logitnormal_var(dd))    # var -> log-SD
  } else {
    if (is.null(dd$z_mod) || is.na(dd$z_mod[1])) return(NULL)
    target_log_sd <- dd$z_mod[1]                             # moderated log-SD
  }
  if (!is.finite(target_log_sd)) return(NULL)

  m1 <- tryCatch(
    glmmTMB::glmmTMB(
      cbind(y, ref) ~ 0 + groups + (1 | id),
      data = d, family = stats::binomial,
      start = list(theta = target_log_sd),
      map   = list(theta = factor(NA))),        # fix the logit-normal variance
    error = function(e) NULL)
  if (is.null(m1) || is.na(stats::logLik(m1))) return(NULL)

  beta     <- glmmTMB::fixef(m1)$cond
  V        <- stats::vcov(m1)$cond
  coef_nms <- names(beta)
  phi_val  <- exp(2 * target_log_sd)            # report the fixed variance as phi

  Lm <- if (is.null(L)) .mixed_contrast(coef_nms) else L
  results <- lapply(colnames(Lm), function(ctr_name) {
    l_full <- Lm[, ctr_name]
    if (!all(names(l_full)[l_full != 0] %in% coef_nms)) return(NULL)
    l_use  <- l_full[coef_nms]; l_use[is.na(l_use)] <- 0
    est    <- as.numeric(l_use %*% beta)
    se     <- sqrt(as.numeric(t(l_use) %*% V %*% l_use))
    if (!is.finite(se) || se <= 0) return(NULL)
    z2 <- (est / se)^2
    data.frame(gene = gene, event = event, contrast = ctr_name,
               LRT = z2, p.value = stats::pchisq(z2, df = 1, lower.tail = FALSE),
               model = model_label, phi = phi_val, effect_size = est,
               stringsAsFactors = FALSE)
  })
  dplyr::bind_rows(Filter(Negate(is.null), results))
}

## ---- helpers ----------------------------------------------------------------
# one event's per-cell rows -> binomial data (y successes, ref failures, one id/cell).
.mixed_binom_data <- function(dd) {
  dd <- dd[dd$n > 0, ]
  if (nrow(dd) < 2) return(NULL)
  ref <- dd$n - dd$y
  if (any(ref < 0, na.rm = TRUE)) return(NULL)
  id <- if ("id" %in% names(dd)) as.character(dd$id) else as.character(seq_len(nrow(dd)))
  data.frame(
    y      = dd$y,
    ref    = ref,
    groups = droplevels(factor(dd$groups)),
    id     = factor(id),
    stringsAsFactors = FALSE)
}

# case-vs-control contrast on the `0 + groups` logit coefficients (level2 - level1).
.mixed_contrast <- function(coef_nms) {
  grp_nms <- grep("^groups", coef_nms, value = TRUE)
  L <- matrix(0, nrow = length(coef_nms), ncol = 1,
              dimnames = list(coef_nms, "group_diff_usage"))
  if (length(grp_nms) == 2) {                   # control first, case second (factor order)
    L[grp_nms[1], 1] <- -1
    L[grp_nms[2], 1] <-  1
  }
  L
}
