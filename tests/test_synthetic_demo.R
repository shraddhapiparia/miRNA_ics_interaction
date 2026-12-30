# Lightweight base-R checks of the standalone demonstration.
# Run from the repository root: Rscript --vanilla tests/test_synthetic_demo.R
source("examples/synthetic_demo.R")

assert_equal <- function(actual, expected, tolerance = 1e-10) {
  stopifnot(isTRUE(all.equal(unname(actual), unname(expected),
                            tolerance = tolerance)))
}

test_demo <- function() {
  out_dir <- tempfile("mirna-demo-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  demo <- run_synthetic_demo(out_dir)
  estimates <- demo$estimates
  stopifnot(nrow(estimates) == 3L)
  estimates_only <- estimates[1:2, ]
  truth <- 0.8

  # Regression term and uncertainty agree with the fitted model directly.
  for (i in seq_along(demo$fits)) {
    fit <- demo$fits[[i]]
    row <- estimates_only[i, ]
    expected <- coef(summary(fit))["mir_expr:ics", ]
    assert_equal(row$beta, expected[["Estimate"]])
    assert_equal(row$se, expected[["Std. Error"]])
    assert_equal(row$odds_ratio, exp(expected[["Estimate"]]))
    assert_equal(row$p_value, expected[["Pr(>|z|)"]])
    assert_equal(row$ci_lower, exp(row$beta - qnorm(0.975) * row$se))
    assert_equal(row$ci_upper, exp(row$beta + qnorm(0.975) * row$se))

    # A strong, known positive effect should be recovered in both cohorts.
    stopifnot(row$beta > 0, abs(row$beta - truth) < 0.4,
              row$ci_lower > 1, row$ci_lower < row$odds_ratio,
              row$odds_ratio < row$ci_upper, row$p_value < 0.05)
  }
  message("PASS: model coefficient, odds ratio, confidence interval, p-value and simulated effect direction")

  # Closed-form inverse-variance weighted example: weights 4 and 1.
  toy <- ivw_meta(data.frame(beta = c(1, 2), se = c(0.5, 1)))
  assert_equal(toy$beta, 1.2)
  assert_equal(toy$se, 1 / sqrt(5))
  meta <- estimates[3, ]
  stopifnot(meta$beta >= min(estimates_only$beta),
            meta$beta <= max(estimates_only$beta),
            meta$se < min(estimates_only$se))
  message("PASS: fixed-effect meta-analysis")

  # Independently check the interpretation of the interaction using predictions
  # on the log-odds scale, with age and sex held constant.
  fit <- demo$fits[[1]]
  grid <- data.frame(mir_expr = c(0, 1, 0, 1), ics = c(0, 0, 1, 1),
                     age = 10, sex = 0)
  logits <- predict(fit, newdata = grid, type = "link")
  assert_equal((logits[4] - logits[3]) - (logits[2] - logits[1]),
               estimates_only$beta[1])
  message("PASS: interaction equals difference in expression slopes on log-odds scale")

  # Verify the CLI's generated artifact contents and existence.
  outputs <- file.path(out_dir, c("interaction_estimates.csv",
                                 "predicted_probabilities.pdf"))
  stopifnot(all(file.exists(outputs)), all(file.info(outputs)$size > 0))
  csv <- read.csv(outputs[1])
  stopifnot(identical(as.character(csv$cohort), estimates$cohort))
  assert_equal(csv$odds_ratio, estimates$odds_ratio)
  message("PASS: CSV and predicted-probability PDF")
}

test_demo()
message("All synthetic demonstration tests passed.")
