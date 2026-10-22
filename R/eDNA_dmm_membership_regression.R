# =============================================================================
# eDNA_dmm_membership_regression(): regress posterior community assignments on
# further predictors
# =============================================================================


#' Regress posterior community assignments on additional predictors
#'
#' @description
#'
#' Once a mixture model has assigned every sample to a community, those
#' assignments can be modelled like any other categorical response. This
#' function fits a Bayesian multinomial logistic regression, through
#' **brms** (`family = categorical()`), of each sample's most probable
#' community on predictors of your choice.
#'
#' Two situations make this useful:
#' - **a subset of samples.** A predictor may only make sense for part of the
#'   data, e.g. surface conditions for the surface samples only. Refitting the
#'   mixture on the subset gives communities that need not match the ones of
#'   the full model; regressing the full model's assignments keeps the same
#'   communities throughout.
#' - **an alternative to the covariate formulation.** The coefficients of
#'   [eDNA_dmm()] are estimated jointly with the communities. Here the
#'   communities are fixed first and the predictors are tested afterwards,
#'   which some analyses prefer, and which lets predictors be added without
#'   refitting the mixture.
#'
#' The coefficients are reported exactly like those of [eDNA_dmm()]: centred
#' across communities, so each is that community's deviation from the mean
#' across communities, and they can be drawn with [eDNA_dmm_beta_intervals()]
#' in the same style and community colours.
#'
#' @section What is and is not propagated:
#' The response is each sample's maximum a posteriori community. Uncertainty in
#' the assignments themselves is not carried into the regression, so check
#' `fit$sample_info$assignment_certainty` for the samples used; where most are
#' assigned with high certainty this matters little.
#'
#' @param fit An `edna_dmm_fit` from [eDNA_dmm()] (relabelled or not).
#' @param metadata Data frame with one row per sample, holding the predictors
#'   and the sample identifiers.
#' @param predictors Character vector of predictor column names in `metadata`.
#' @param sample_id_col Column of `metadata` matching `fit$sample_info$sample_id`.
#'   Default `"sample_id"`.
#' @param samples Optional vector of sample identifiers to use (e.g. the
#'   surface samples only). Default `NULL` uses every sample in both `fit` and
#'   `metadata`.
#' @param min_samples Communities assigned fewer samples than this (among the
#'   samples used) are dropped, with their samples, because a category with a
#'   handful of members cannot be estimated. Default `5`.
#' @param scale_predictors Standardise the predictors (mean 0, SD 1), as
#'   [eDNA_dmm()] does with its covariates. Default `TRUE`.
#' @param prior_sd Standard deviation of the normal prior on the slopes.
#'   Default `1`.
#' @param chains,iter,warmup,seed,cores Passed to [brms::brm()]. Defaults
#'   `4`, `4000`, `2000`, `13`, and one core per chain.
#' @param verbose Print progress. Default `TRUE`.
#'
#' @return An object of class `edna_dmm_regression`, a list with:
#' \describe{
#'   \item{`brmsfit`}{The fitted [brms::brm()] model.}
#'   \item{`data`}{The samples used: identifier, community, predictors.}
#'   \item{`communities`}{The communities modelled, as named in `fit`.}
#'   \item{`dropped`}{Communities dropped by `min_samples`, with their counts.}
#'   \item{`draws`}{draws by community by (intercept + predictors) array of
#'     centred coefficients.}
#'   \item{`table`}{Posterior median and 90% and 95% intervals per
#'     coefficient.}
#'   \item{`diagnostics`}{Largest Rhat and smallest bulk ESS of the slopes.}
#'   \item{`K_parent`, `covariate_names`, `scale_info`}{Metadata.}
#' }
#'
#' @seealso [eDNA_dmm_beta_intervals()] to plot the result,
#'   [eDNA_dmm()] for the joint covariate formulation.
#'
#' @examples
#' \dontrun{
#' fit <- eDNA_dmm(counts, covariates, K = 7)
#'
#' # Does recent upwelling predict which community a surface sample belongs to?
#' surface <- subset(metadata, depth == 0)
#' reg <- eDNA_dmm_membership_regression(
#'   fit, metadata = surface, predictors = c("upwelling", "bottom_depth"),
#'   sample_id_col = "sample_id")
#'
#' reg$table                              # centred coefficients
#' eDNA_dmm_beta_intervals(reg)$plot      # same style as the model's own
#' }
#'
#' @export
eDNA_dmm_membership_regression <- function(
    fit,
    metadata,
    predictors,
    sample_id_col    = "sample_id",
    samples          = NULL,
    min_samples      = 5,
    scale_predictors = TRUE,
    prior_sd         = 1,
    chains           = 4,
    iter             = 4000,
    warmup           = 2000,
    seed             = 13,
    cores            = chains,
    verbose          = TRUE
) {
  check_stan_fit_object(fit, "eDNA_dmm_membership_regression")
  if (!requireNamespace("brms", quietly = TRUE))
    rlang::abort(c("Package `brms` is required for the membership regression.",
                   i = 'install.packages("brms")'))
  missing_cols <- setdiff(c(sample_id_col, predictors), names(metadata))
  if (length(missing_cols) > 0)
    rlang::abort(paste0("Column(s) not in `metadata`: ", paste(missing_cols, collapse = ", ")))

  K  <- fit$K
  si <- fit$sample_info
  ids <- intersect(si$sample_id, metadata[[sample_id_col]])
  if (!is.null(samples)) ids <- intersect(ids, samples)
  if (length(ids) < 10) rlang::abort("Fewer than 10 samples to model.")

  comm_num <- as.integer(sub("Community ", "", as.character(si$z_hat[match(ids, si$sample_id)])))
  md  <- metadata[match(ids, metadata[[sample_id_col]]), , drop = FALSE]
  dat <- data.frame(sample_id = ids, community = comm_num,
                    md[, predictors, drop = FALSE], stringsAsFactors = FALSE)
  if (anyNA(dat[predictors])) rlang::abort("Predictors contain NA for the samples used.")

  # Communities with too few samples cannot be estimated as categories.
  counts  <- table(factor(dat$community, levels = seq_len(K)))
  keep    <- as.integer(names(counts)[counts >= min_samples])
  dropped <- counts[counts > 0 & counts < min_samples]
  if (length(keep) < 2) rlang::abort("Fewer than two communities have `min_samples` samples.")
  if (length(dropped) > 0 && verbose)
    message(sprintf("Dropping communities with fewer than %d samples: %s",
                    min_samples, paste(sprintf("%s (%d)", names(dropped), dropped), collapse = ", ")))
  dat <- dat[dat$community %in% keep, , drop = FALSE]

  scale_info <- NULL
  if (scale_predictors) {
    scale_info <- list(center = colMeans(dat[predictors]),
                       scale  = vapply(dat[predictors], stats::sd, numeric(1)))
    for (p in predictors) dat[[p]] <- (dat[[p]] - scale_info$center[[p]]) / scale_info$scale[[p]]
  }

  # Category names brms can turn into parameter names: "C1", "C2", ...
  lev <- paste0("C", keep)
  dat$y <- factor(paste0("C", dat$community), levels = lev)
  dpars <- paste0("mu", lev[-1])
  priors <- do.call(c, lapply(dpars, function(dp)
    brms::set_prior(sprintf("normal(0, %s)", prior_sd), class = "b", dpar = dp)))

  if (verbose) message(sprintf("Multinomial logistic regression: %d samples, communities %s, predictors %s",
                               nrow(dat), paste(keep, collapse = ", "), paste(predictors, collapse = ", ")))
  bfit <- brms::brm(
    stats::as.formula(paste("y ~", paste(predictors, collapse = " + "))),
    data = dat, family = brms::categorical(), prior = priors,
    chains = chains, iter = iter, warmup = warmup, seed = seed, cores = cores,
    refresh = 0, silent = 2)

  # Coefficient draws: the reference category (first level) is zero; centring
  # across categories gives each community's deviation from the mean, the
  # parameterisation eDNA_dmm() reports.
  dm   <- posterior::as_draws_matrix(bfit)
  labs <- c("intercept", predictors)
  d <- array(0, dim = c(nrow(dm), length(keep), length(labs)),
             dimnames = list(NULL, paste0("Community ", keep), labs))
  for (i in seq_along(lev)[-1]) for (j in seq_along(labs)) {
    nm <- sprintf("b_mu%s_%s", lev[i], if (labs[j] == "intercept") "Intercept" else labs[j])
    d[, i, j] <- as.numeric(dm[, nm])
  }
  for (j in seq_along(labs)) d[, , j] <- d[, , j] - rowMeans(d[, , j])

  tbl <- do.call(rbind, lapply(labs[-1], function(cv) do.call(rbind, lapply(seq_along(keep), function(i) {
    x <- d[, i, cv]
    data.frame(community = paste0("Community ", keep[i]), covariate = cv,
               median = stats::median(x),
               ci_5 = stats::quantile(x, 0.05, names = FALSE), ci_95 = stats::quantile(x, 0.95, names = FALSE),
               ci_2.5 = stats::quantile(x, 0.025, names = FALSE), ci_97.5 = stats::quantile(x, 0.975, names = FALSE),
               prob_positive = mean(x > 0), stringsAsFactors = FALSE)
  }))))

  slopes <- grep(paste0("^b_mu.*_(", paste(predictors, collapse = "|"), ")$"), colnames(dm), value = TRUE)
  # One Rhat and one ESS per slope, each from that slope's iterations x chains
  # matrix; posterior::rhat() on a multi-variable draws object would pool them.
  per_slope <- function(f) vapply(slopes, function(v)
    f(posterior::extract_variable_matrix(bfit, v)), numeric(1))
  diag <- list(max_rhat = max(per_slope(posterior::rhat), na.rm = TRUE),
               min_ess_bulk = min(per_slope(posterior::ess_bulk)))
  if (verbose) message(sprintf("  slopes: max Rhat %.3f, min bulk ESS %.0f", diag$max_rhat, diag$min_ess_bulk))

  structure(list(brmsfit = bfit, data = dat, communities = paste0("Community ", keep),
                 dropped = dropped, draws = d, table = tbl, diagnostics = diag,
                 K_parent = K, covariate_names = predictors, scale_info = scale_info),
            class = c("edna_dmm_regression", "list"))
}

#' @export
print.edna_dmm_regression <- function(x, ...) {
  cat("Multinomial logistic regression of posterior community assignments\n")
  cat(sprintf("  samples: %d | communities: %s | predictors: %s\n", nrow(x$data),
              paste(sub("Community ", "", x$communities), collapse = ", "),
              paste(x$covariate_names, collapse = ", ")))
  if (length(x$dropped) > 0)
    cat(sprintf("  dropped (too few samples): %s\n",
                paste(sprintf("Community %s (%d)", names(x$dropped), x$dropped), collapse = ", ")))
  cat(sprintf("  slopes: max Rhat %.3f, min bulk ESS %.0f\n", x$diagnostics$max_rhat, x$diagnostics$min_ess_bulk))
  cat("Coefficients are centred across communities; see $table, or plot with eDNA_dmm_beta_intervals().\n")
  invisible(x)
}
