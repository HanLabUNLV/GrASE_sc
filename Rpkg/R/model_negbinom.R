#' Negative-binomial exon-usage test with EB-moderated dispersion (single-cell)
#'
#' Single-cell DTU test in the negative-binomial "counts" parameterization, added
#' alongside the beta-binomial (`test_model_glmmTMB_EB`) and mixed-binomial models.
#' Follows the SAME structure as the beta-binomial EB model: one glmmTMB fit with
#' the dispersion (theta) FIXED at its empirical-Bayes-moderated value, then a Wald
#' test of the differential-usage contrast -- NOT jaquino's `anova(full, reduced)`
#' LRT, and without his fixed-`id` nuisance parameterization (we use a random cell
#' effect instead).
#'
#' Data model: each event's per-cell rows (`y` = diff/inclusion count, `n` = total,
#' `ref = n - y`) are stacked long into two "parts" per cell -- diff and ref -- and
#' modelled as counts with a cell random effect. The differential-transcript-usage
#' signal is the `groups:part` interaction (does the diff-vs-ref split change by
#' condition), which is what the contrast tests.
#'
#' STATUS: implemented to the reference pattern; requires validation on real events
#' (glmmTMB nbinom2 dispersion-fixing via map, and interaction-contrast indexing)
#' before use in the grid.

## ---- per-event NB dispersion (theta) estimate --------------------------------
#' Estimate the NB dispersion (theta) per event under the full design.
#' Analog of `phi_estimate_glmmTMB`; emits the SAME columns so the shared
#' `moderate_phi_log_scale` EB moderator consumes it unchanged (no NB-specific EB):
#'   phi = theta, var_phi = Var(theta) (delta method), identifiable = NB vs Poisson.
#' @param dd one event's rows: gene, event, y (=diff), n, groups.
#' @return data.frame(gene, event, phi, var_phi, identifiable) or NULL.
#' @export
estimate_theta <- function(dd, norm = "none") {
  gene  <- unique(dd$gene)
  event <- unique(dd$event)
  dd <- dd[dd$n > 0, ]
  if (nrow(dd) < 2) return(NULL)
  ld <- .nb_long(dd)
  if (is.null(ld)) return(NULL)
  full <- length(unique(ld$groups)) >= 2
  form <- .nb_formula(full, norm)
  # Poisson null (same mean design) to test whether the NB dispersion is
  # identifiable (significant overdispersion beyond Poisson) -- mirrors the
  # beta-binomial-vs-binomial check in phi_estimate_glmmTMB.
  m0 <- tryCatch(glmmTMB::glmmTMB(form, data = ld, family = stats::poisson),
                 error = function(e) NULL)
  m1 <- tryCatch(glmmTMB::glmmTMB(form, data = ld, family = glmmTMB::nbinom2),
                 error = function(e) NULL)
  if (is.null(m1) || is.na(stats::logLik(m1))) return(NULL)

  theta <- as.numeric(glmmTMB::sigma(m1))          # nbinom2 dispersion (theta)
  vc <- tryCatch(stats::vcov(m1, full = TRUE), error = function(e) NULL)
  disp_row <- if (!is.null(vc)) grep("^disp~\\(Intercept\\)$", rownames(vc)) else integer(0)
  var_log_theta <- if (length(disp_row) == 1) vc[disp_row, disp_row] else NA_real_
  var_theta <- (theta^2) * var_log_theta           # delta method: Var(theta)

  identifiable <- FALSE
  if (!is.null(m0) && !is.na(stats::logLik(m0))) {
    test <- tryCatch(stats::anova(m1, m0, test = "LRT"), error = function(e) NULL)
    if (!is.null(test) && !is.na(test$`Pr(>Chisq)`[2]) && test$`Pr(>Chisq)`[2] < 0.05)
      identifiable <- TRUE
  }
  data.frame(gene = gene, event = event, phi = theta,
             var_phi = var_theta, identifiable = identifiable,
             stringsAsFactors = FALSE)
}

## ---- the test ---------------------------------------------------------------
#' NB exon-usage test, dispersion fixed at the EB-moderated theta.
#' @param dd one event's rows, joined with `z_mod` (log-scale moderated theta from
#'   `moderate_phi_log_scale`), plus gene, event, y, n, groups.
#' @param L contrast matrix over the fit's fixef (columns = named contrasts). For
#'   the NB parameterization the diff-vs-ref-by-group contrast is built here if L is
#'   NULL (see .nb_contrast).
#' @param model_label written to the `model` column.
#' @return data.frame(gene,event,contrast,LRT,p.value,model,phi,effect_size) or NULL.
#' @export
test_model_negbinom <- function(dd, L = NULL, model_label = "negbinom_EBapprox",
                                norm = "none") {
  gene  <- unique(dd$gene)
  event <- unique(dd$event)
  dd <- dd[dd$n > 0, ]
  if (nrow(dd) < 2 || length(unique(dd$groups)) < 2) return(NULL)
  if (mean(dd$y) == 0) return(NULL)

  target_log_theta <- dd$z_mod[1]
  if (is.na(target_log_theta)) return(NULL)

  ld <- .nb_long(dd)
  if (is.null(ld)) return(NULL)
  ld$groups <- droplevels(factor(ld$groups))

  m1 <- tryCatch(
    glmmTMB::glmmTMB(
      .nb_formula(TRUE, norm),
      data = ld, family = glmmTMB::nbinom2,
      start = list(betadisp = target_log_theta),
      map   = list(betadisp = factor(NA))),   # fix theta (log-disp) at the EB value
    error = function(e) NULL)
  if (is.null(m1) || is.na(stats::logLik(m1))) return(NULL)

  beta     <- glmmTMB::fixef(m1)$cond
  V        <- stats::vcov(m1)$cond
  coef_nms <- names(beta)
  theta_val <- glmmTMB::sigma(m1)

  # When exontest.R passes the standard groups-contrast L (rownames "groups<level>",
  # colnames the contrast names), translate it into the groups:part interaction contrast
  # on this fit's coefficients, PRESERVING the contrast names so downstream joins
  # (lfc_summary, eval) key identically to the beta-binomial arm.
  Lm <- if (is.null(L)) .nb_contrast(coef_nms) else .nb_contrast_from_groupL(L, coef_nms)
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
               model = model_label, phi = theta_val, effect_size = est,
               stringsAsFactors = FALSE)
  })
  dplyr::bind_rows(Filter(Negate(is.null), results))
}

## ---- helpers ----------------------------------------------------------------
# stack an event's per-cell (y=diff, n) into long counts with a diff/ref `part`.
.nb_long <- function(dd) {
  dd$ref <- dd$n - dd$y
  if (any(dd$ref < 0, na.rm = TRUE)) return(NULL)
  # id identifies the CELL, so a cell's diff row and ref row share a random effect.
  # The count table carries no explicit id column -> use the per-cell row index.
  id <- if ("id" %in% names(dd)) as.character(dd$id) else as.character(seq_len(nrow(dd)))
  ld <- data.frame(
    count  = c(dd$y, dd$ref),
    part   = factor(rep(c("diff", "ref"), each = nrow(dd)), levels = c("ref", "diff")),
    groups = factor(rep(as.character(dd$groups), 2)),
    id     = factor(rep(id, 2)),
    stringsAsFactors = FALSE)
  # optional per-cell size-factor offset (log scale); a cell's diff and ref rows share it.
  if ("log_sf" %in% names(dd)) ld$log_sf <- rep(dd$log_sf, 2)
  ld
}

# build the NB mean formula for a given normalization mode:
#   "none"        count ~ <mean> + (1|id)                        [current default]
#   "offset_id"   count ~ <mean> + (1|id) + offset(log_sf)       [RE + size-factor offset]
#   "offset_only" count ~ <mean> + offset(log_sf)                [offset replaces the RE;
#                                                                 no random effect -> no integration]
.nb_formula <- function(full, norm = "none") {
  mean_part <- if (full) "0 + groups:part" else "0 + part"
  re  <- if (norm == "offset_only") "" else " + (1 | id)"
  off <- if (norm %in% c("offset_id", "offset_only")) " + offset(log_sf)" else ""
  stats::as.formula(paste0("count ~ ", mean_part, re, off))
}

# Translate a standard groups-contrast L (rownames "groups<level>", one column per
# named contrast, -1 ref / +1 trt) into the groups:part interaction contrast on the NB
# fit's coefficients ("groups<level>:partdiff" / ":partref"), preserving the column
# names. The differential-usage signal for a trt-vs-ref contrast is the change in the
# (partdiff - partref) split between the two group levels.
.nb_contrast_from_groupL <- function(L, coef_nms) {
  out <- matrix(0, nrow = length(coef_nms), ncol = ncol(L),
                dimnames = list(coef_nms, colnames(L)))
  for (cn in colnames(L)) {
    trt <- rownames(L)[L[, cn] > 0]        # "groups<trt>"
    ref <- rownames(L)[L[, cn] < 0]        # "groups<ref>"
    if (length(trt) != 1 || length(ref) != 1) next
    td <- paste0(trt, ":partdiff"); tr <- paste0(trt, ":partref")
    rd <- paste0(ref, ":partdiff"); rr <- paste0(ref, ":partref")
    if (all(c(td, tr, rd, rr) %in% coef_nms)) {
      out[td, cn] <-  1; out[tr, cn] <- -1
      out[rd, cn] <- -1; out[rr, cn] <-  1
    }
  }
  out
}

# differential-usage contrast on the groups:part interaction coefficients:
# the (case - control) difference in the diff-vs-ref log-mean split.
.nb_contrast <- function(coef_nms) {
  # coef names look like "groups<g>:partdiff" / "groups<g>:partref"; the DTU signal
  # is the change in (partdiff - partref) between the two group levels.
  diff_nms <- grep(":partdiff$", coef_nms, value = TRUE)
  ref_nms  <- grep(":partref$",  coef_nms, value = TRUE)
  if (length(diff_nms) != 2 || length(ref_nms) != 2) {
    # fall back: single column of zeros (skips this event) if parameterization differs
    L <- matrix(0, nrow = length(coef_nms), ncol = 1,
                dimnames = list(coef_nms, "group_diff_usage"))
    return(L)
  }
  L <- matrix(0, nrow = length(coef_nms), ncol = 1,
              dimnames = list(coef_nms, "group_diff_usage"))
  # (diff-ref) for group2 minus (diff-ref) for group1
  L[diff_nms[2], 1] <- 1;  L[ref_nms[2], 1] <- -1
  L[diff_nms[1], 1] <- -1; L[ref_nms[1], 1] <- 1
  L
}
