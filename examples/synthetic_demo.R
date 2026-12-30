# Standalone demonstration of the core statistical approach using base R.
# All observations and effect sizes are artificial; no study data are used.

simulate_cohort <- function(n = 5000L, seed = 2025L,
                            interaction = 0.8, intercept = -1.2) {
  set.seed(seed)
  d <- data.frame(
    mir_expr = rnorm(n),             # synthetic expression, standardized units
    ics = rbinom(n, 1, 0.5),        # artificial exposure: 0 = non-ICS, 1 = ICS
    age = runif(n, 5, 15),
    sex = rbinom(n, 1, 0.5)
  )
  eta <- intercept + 0.10 * d$mir_expr - 0.4 * d$ics +
    interaction * d$mir_expr * d$ics + 0.05 * (d$age - 10) + 0.2 * d$sex
  d$exacerbation <- rbinom(n, size = 1, prob = plogis(eta))
  d
}

fit_interaction <- function(d) {
  fit <- glm(exacerbation ~ mir_expr * ics + age + sex,
             data = d, family = binomial(link = "logit"))
  if (!fit$converged) stop("Synthetic interaction model did not converge")
  fit
}

effect_summary <- function(beta, se) {
  stopifnot(length(beta) == 1L, is.finite(beta),
            length(se) == 1L, is.finite(se), se > 0)
  z <- qnorm(0.975)
  data.frame(
    beta = unname(beta),
    se = unname(se),
    odds_ratio = unname(exp(beta)),
    ci_lower = unname(exp(beta - z * se)),
    ci_upper = unname(exp(beta + z * se)),
    p_value = unname(2 * pnorm(-abs(beta / se)))
  )
}

extract_interaction <- function(fit) {
  term <- "mir_expr:ics"
  coefs <- coef(summary(fit))
  if (!term %in% rownames(coefs)) stop("Interaction term missing: ", term)
  effect_summary(coefs[term, "Estimate"], coefs[term, "Std. Error"])
}

ivw_meta <- function(estimates) {
  stopifnot(nrow(estimates) >= 2L,
            all(is.finite(estimates$beta)),
            all(is.finite(estimates$se)), all(estimates$se > 0))
  w <- 1 / estimates$se^2
  effect_summary(sum(w * estimates$beta) / sum(w), sqrt(1 / sum(w)))
}

plot_predictions <- function(fits, datasets, path) {
  # A PDF is portable and works in noninteractive/headless R.
  pdf(path, width = 8.5, height = 4.5)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 0.8), oma = c(0, 0, 2.5, 0))
  x <- seq(-2.5, 2.5, length.out = 150)
  cols <- c("#2166AC", "#B2182B")
  for (i in seq_along(fits)) {
    # Representative covariate values: mean age and reference sex (0).
    grid <- expand.grid(mir_expr = x, ics = 0:1)
    grid$age <- mean(datasets[[i]]$age)
    grid$sex <- 0
    grid$probability <- predict(fits[[i]], newdata = grid, type = "response")
    plot(x, rep(NA_real_, length(x)), type = "n", ylim = c(0, 1),
         xlab = "Simulated miRNA expression",
         ylab = "Predicted exacerbation probability", main = names(fits)[i])
    for (j in 0:1) {
      g <- grid[grid$ics == j, ]
      lines(g$mir_expr, g$probability, col = cols[j + 1L], lwd = 2.5)
    }
    legend("topleft", legend = c("Non-ICS", "ICS"), col = cols,
           lty = 1, lwd = 2.5, bty = "n", cex = 0.85)
  }
  mtext("Synthetic miRNA x ICS interaction (not cohort data)",
        outer = TRUE, font = 2, cex = 1.05)
  invisible(path)
}

run_synthetic_demo <- function(output_dir = file.path("results", "synthetic_demo")) {
  datasets <- list(
    "Synthetic discovery" = simulate_cohort(seed = 2025L, intercept = -1.2),
    "Synthetic replication" = simulate_cohort(seed = 2026L, intercept = -1.0)
  )
  fits <- lapply(datasets, fit_interaction)
  estimates <- do.call(rbind, lapply(fits, extract_interaction))
  combined <- rbind(estimates, ivw_meta(estimates))
  results <- data.frame(
    cohort = c(names(datasets), "Fixed-effect meta-analysis"),
    combined,
    row.names = NULL
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(results, file.path(output_dir, "interaction_estimates.csv"),
            row.names = FALSE)
  plot_predictions(fits, datasets, file.path(output_dir, "predicted_probabilities.pdf"))
  print(results, row.names = FALSE, digits = 4)
  message("Synthetic demonstration complete: ", output_dir)
  invisible(list(estimates = results, fits = fits, datasets = datasets))
}

# Source this file without producing outputs; execute only when called directly.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Usage: Rscript examples/synthetic_demo.R [output_dir]")
  out <- if (length(args)) args[1L] else file.path("results", "synthetic_demo")
  run_synthetic_demo(out)
}
