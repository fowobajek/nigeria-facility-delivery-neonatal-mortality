# Standalone post hoc benchmark. No fitting takes place when this file is sourced.
gcomp_design <- function(d) {
  spline_spec <- list(maternal_birth_age=c(15, 20, 30, 40, 49),
                      bord=c(1, 2, 4, 6, 12), b11=c(0, 18, 30, 48, 96),
                      v438=c(1300, 1500, 1600, 1700, 1900))
  fixed_fill <- c(maternal_birth_age=30, bord=4, b11=30, v438=1600)
  x <- list(intercept=matrix(1, nrow(d), 1L))
  for (v in names(spline_spec)) {
    knots <- spline_spec[[v]]
    value <- d[[v]]
    missing <- !is.finite(value)
    value[missing] <- fixed_fill[[v]]
    x[[v]] <- splines::ns(value, knots=knots[2:4], Boundary.knots=knots[c(1,5)])
    if (any(missing)) x[[paste0(v, "_missing")]] <- as.numeric(missing)
  }
  # Include both long-term calendar time and round-specific intercepts.
  stopifnot(all(is.finite(d$birth_year)))
  x$birth_year <- (d$birth_year - 2016) / 10
  for (v in setdiff(CAUSAL_X, c(names(spline_spec), "birth_year"))) {
    value <- as.character(d[[v]])
    value[is.na(value)] <- "(missing)"
    levels_v <- sort(unique(value), method="radix")
    if (length(levels_v) > 1L) {
      x[[v]] <- outer(value, levels_v[-1L], "==") * 1
      colnames(x[[v]]) <- levels_v[-1L]
    }
  }
  round <- factor(d$year)
  z <- model.matrix(~round, contrasts.arg=list(round="contr.treatment"))
  x$round <- z[, -1L, drop=FALSE]
  x <- do.call(cbind, unname(x))
  stopifnot(all(is.finite(x)), all(is.finite(z)))
  list(x=x, z=z)
}

# Minimise the survey-weighted mean Bernoulli loss plus lambda * ||slopes||^2 / 2.
# The fixed weak ridge keeps sparse categories in both models, including missing levels.
gcomp_logistic <- function(x, y, w, lambda=1e-5) {
  penalty <- c(0, rep(lambda, ncol(x)-1L))
  beta <- numeric(ncol(x))
  beta[1L] <- qlogis(sum(w*y))
  loss <- function(b) {
    eta <- drop(x %*% b)
    sum(w * (pmax(eta, 0) - y*eta + log1p(exp(-abs(eta))))) + sum(penalty*b^2)/2
  }
  for (iter in seq_len(50L)) {
    p <- drop(plogis(x %*% beta))
    score <- drop(crossprod(x, w*(y-p))) - penalty*beta
    info <- crossprod(x, x * (w*p*(1-p))) + diag(penalty)
    if (max(abs(score)) < 1e-10)
      return(list(beta=beta, p=p, info=info, iterations=iter, max_score=max(abs(score))))
    step <- solve(info, score)
    scale <- 1
    current <- loss(beta)
    while (loss(beta + scale*step) > current + 1e-14 && scale > 2^-20) scale <- scale/2
    if (scale <= 2^-20) stop("Benchmark logistic regression line search failed")
    beta <- beta + scale*step
  }
  stop("Benchmark logistic regression did not converge")
}

# At the observed and shifted exposure distributions, including derivatives with
# respect to the logits for exposure, outcome baseline, and outcome exposure terms.
gcomp_components <- function(eta, baseline, treatment, delta=2) {
  e <- plogis(eta)
  q <- plogis(eta + log(delta))
  m0 <- plogis(baseline)
  m1 <- plogis(baseline + treatment)
  u0 <- m0*(1-m0)
  u1 <- m1*(1-m1)
  list(e=e, q=q, natural=m0+e*(m1-m0), shifted=m0+q*(m1-m0),
       rd=(q-e)*(m1-m0), grad_e=(q*(1-q)-e*(1-e))*(m1-m0),
       grad_base=(q-e)*(u1-u0), grad_treatment=(q-e)*u1)
}

gcomp_psu_variance <- function(d, w, influence, frame) {
  # Each round's weights sum to a fixed share. Differentiate its denominator too.
  centered <- influence - ave(seq_along(w), d$year,
                              FUN=function(i) weighted.mean(influence[i], w[i]))
  domain <- data.table(psu=d$psu, contribution=w*centered)[, .(total=sum(contribution)), by=psu]
  idx <- match(d$psu, frame$psu)
  stopifnot(!anyDuplicated(frame$psu), !anyNA(idx), all(d$strata == frame$strata[idx]))
  u <- copy(frame)
  u[, total := domain$total[match(psu, domain$psu)]]
  u[is.na(total), total := 0]
  by_h <- u[, .(component=if (.N>1L) .N*var(total) else 0, df=.N-1L), by=strata]
  list(variance=sum(by_h$component), df=sum(by_h$df))
}

run_parametric_gcomp_extension <- function() {
  if (PROFILE != "full") stop("Run this benchmark with ML_PROFILE=full for the saved primary comparison")
  for (f in c("11_sap7_inputs.R", "11_sap7_safeguards.R", "sap07_causal.R"))
    source(file.path(BASE, "R", f))
  main_dir <- file.path(OUT, "sap7")
  primary <- fread(file.path(main_dir, "Table_primary_contrast.csv"))
  curve <- fread(file.path(main_dir, "Table_standardisation.csv"))[odds_multiplier==2]
  stopifnot(nrow(primary)==1L, nrow(curve)==1L, primary$successful==1000L,
            primary$failed==0L, primary$requested==1000L,
            all(is.finite(c(primary$estimate,primary$lower,primary$upper))),
            abs(primary$estimate-curve$risk_difference_per_1000)<1e-10)
  log_msg("Benchmark: loading the original analytic cohort and checking its primary signature")
  d <- sap7_prepare_inputs(report=FALSE)$primary
  cfg <- list(trees=300L, depth=2L, leaf=50L, rate=.03)
  stamp <- readLines(file.path(main_dir, "primary_refit_bootstrap.csv.signature"), warn=FALSE)
  if (!identical(stamp, sap7_checkpoint_signature(d, cfg)))
    stop("Cohort, design, primary software or model specification differs from the saved primary signature")
  a <- d$facility
  y <- d$y
  w <- weights_round(d)
  stopifnot(all(a %in% 0:1), all(y %in% 0:1), all(is.finite(w) & w>0),
            length(unique(a))==2L, length(unique(y))==2L, abs(sum(w)-1)<1e-10)
  design <- gcomp_design(d)
  x <- design$x
  z <- design$z
  outcome_x <- cbind(x, z*a)
  log_msg("Benchmark: fitting weighted spline logistic regression for facility delivery")
  exposure <- gcomp_logistic(x, a, w)
  log_msg("Benchmark: fitting weighted spline logistic regression for neonatal mortality")
  outcome <- gcomp_logistic(outcome_x, y, w)
  base_cols <- seq_len(ncol(x))
  components <- gcomp_components(drop(x %*% exposure$beta),
                                 drop(x %*% outcome$beta[base_cols]),
                                 drop(z %*% outcome$beta[-base_cols]))
  g <- components
  grad_a <- crossprod(x, w*g$grad_e)
  grad_y <- rbind(crossprod(x, w*g$grad_base), crossprod(z, w*g$grad_treatment))
  influence <- g$rd + (a-exposure$p)*drop(x %*% solve(exposure$info, grad_a)) +
    (y-outcome$p)*drop(outcome_x %*% solve(outcome$info, grad_y))
  design_var <- gcomp_psu_variance(d, w, influence, sap7_design_frame())
  estimate <- 1000*sum(w*g$rd)
  se <- 1000*sqrt(design_var$variance)
  stopifnot(is.finite(estimate), is.finite(se), se>0, design_var$df>0)
  margin <- qt(.975, design_var$df)*se
  comparison <- data.table(
    analysis=c("Prespecified cross-fitted ensemble", "Post hoc parametric g-computation"),
    odds_multiplier=2, births=nrow(d), deaths=sum(y),
    natural_facility=c(curve$natural_facility, sum(w*g$e)),
    shifted_facility=c(curve$policy_facility, sum(w*g$q)),
    natural_risk=c(curve$natural_risk, sum(w*g$natural)),
    shifted_risk=c(curve$standardised_risk, sum(w*g$shifted)),
    difference_per_1000=c(primary$estimate, estimate),
    lower_95=c(primary$lower, estimate-margin), upper_95=c(primary$upper, estimate+margin),
    interval_method=c("1,000 rescaled PSU bootstrap refits", "Joint stratified PSU Taylor linearisation"))
  dest <- file.path("sap7", "post_hoc_gcomp")
  publication_table(comparison, dest, "Table_primary_and_benchmark",
                    "Facility-delivery odds doubling and neonatal mortality in Nigeria",
                    "Risks and facility-delivery probabilities are proportions. Differences and their 95% intervals are per 1,000 eligible live births, with equal survey-round weights. The primary row reproduces saved results. The post hoc benchmark uses two weakly ridge-penalised spline logistic regressions. Both rows describe adjusted observed-data contrasts.")
  log_msg("Benchmark complete: ", file.path(OUT, dest, "Table_primary_and_benchmark.html"))
  invisible(comparison)
}
