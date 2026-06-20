test_that("gate IRLS: softmax is a valid distribution and reduces to a constant gate", {
  set.seed(1)
  n <- 200; Z1 <- matrix(1, n, 1)          # intercept-only gate
  P <- cbind(runif(n), 0); P[, 2] <- 1 - P[, 1]
  fit <- mixqrgate:::irls_multinom_fit(Z1, P, lambda = 0)
  pr <- mixqrgate:::gate_predict(fit$gamma, Z1)
  expect_equal(rowSums(pr), rep(1, n), tolerance = 1e-10)
  ## intercept-only gate => every row has the same probability (constant gate)
  expect_lt(max(apply(pr, 2, function(c) diff(range(c)))), 1e-8)
  ## and that constant equals the column mean of the soft labels
  expect_equal(unname(pr[1, ]), unname(colMeans(P)), tolerance = 1e-4)
})

test_that("gate IRLS matches nnet::multinom on hard labels", {
  skip_if_not_installed("nnet")
  set.seed(2)
  n <- 400; z <- rnorm(n)
  Z <- cbind(1, z)
  p2 <- plogis(0.3 + 1.2 * z); cls <- ifelse(runif(n) < p2, 2L, 1L)
  P <- cbind(as.numeric(cls == 1), as.numeric(cls == 2))
  ours <- mixqrgate:::irls_multinom_fit(Z, P, lambda = 0)$gamma[, 1]
  nn <- suppressWarnings(coef(nnet::multinom(cls ~ z, trace = FALSE)))
  expect_equal(unname(ours), unname(nn), tolerance = 1e-3)
})

test_that("mixqrgate reduces to a constant gate when gating = ~1", {
  set.seed(3)
  d <- sim_gate2(n = 300)
  fit <- mixqrgate(y ~ x, data = d, gating = ~1, G = 2, tau = 0.5,
                   control = mixqrgate_control(seed = 3, nstart = 8))
  ## constant gate: fitted prior identical across observations
  pr <- fit$prior[, , 1]
  expect_lt(max(apply(pr, 2, function(c) diff(range(c)))), 1e-6)
  ## class-average gate prob equals that constant and matches posterior means
  expect_equal(unname(fit$gate_prob[, 1]), unname(colMeans(fit$posterior[, , 1])),
               tolerance = 1e-4)
})

test_that("mixqrgate recovers the concomitant gate and component slopes", {
  set.seed(4)
  d <- sim_gate2(n = 600, gamma = c(0, 1.5), b1 = c(2, -3), b2 = c(-2, 3))
  fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5,
                   control = mixqrgate_control(seed = 4, nstart = 12))
  ## components ordered by slope: comp1 slope ~ -3, comp2 slope ~ +3
  expect_lt(fit$beta["x", 1, 1], 0)
  expect_gt(fit$beta["x", 2, 1], 0)
  ## gate slope on z (comp2 vs comp1) ~ 1.5 and significant
  gslope <- fit$gamma["z", 1, 1]
  expect_gt(gslope, 0.6)
  se <- sqrt(diag(fit$gate_vcov[[1]]))[2]
  expect_gt(abs(gslope) / se, 2)
})

test_that("no spurious tau-variation on a location-invariant gate", {
  set.seed(5)
  d <- sim_gate2(n = 500, gamma = c(0, 1.5))
  fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2,
                   tau = c(0.25, 0.5, 0.75), vary_gating = "discrete",
                   control = mixqrgate_control(seed = 5, nstart = 8))
  expect_equal(dim(fit$gate_prob), c(2L, 3L))
  ## class-average gate prob roughly constant across tau (true gate is constant)
  expect_lt(diff(range(fit$gate_prob[2, ])), 0.15)
})

test_that("S3 methods run", {
  set.seed(6)
  d <- sim_gate2(n = 250)
  fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2,
                   tau = c(0.5, 0.75), vary_gating = "discrete",
                   control = mixqrgate_control(seed = 6, nstart = 6))
  expect_output(print(fit))
  expect_output(print(summary(fit)))
  expect_true(is.array(coef(fit, "gating")))
  pr <- predict(fit, type = "prob", tau = 0.75)
  expect_equal(dim(pr), c(250L, 2L))
  expect_length(predict(fit, type = "class"), 250L)
  expect_false(any(is.na(AIC(fit))))
})

test_that("KDE path runs end to end", {
  set.seed(7)
  d <- sim_gate2(n = 250)
  fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5,
                   method = "kde",
                   control = mixqrgate_control(seed = 7, nstart = 5))
  expect_s3_class(fit, "mixqrgate")
  expect_true(is.na(fit$loglik[1]))          # semiparametric: no likelihood
})

test_that("stochEM variance, confint and AIC(k=) work", {
  set.seed(8)
  d <- sim_gate2(n = 300)
  fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5,
                   variance = "stochEM", gate_B = 60,
                   control = mixqrgate_control(seed = 8, nstart = 6))
  expect_identical(fit$se_method, "stochEM")
  expect_true(all(diag(fit$gate_vcov[[1]]) > 0))
  ci <- confint(fit)
  expect_equal(nrow(ci), 2L)
  expect_true(all(ci[, 1] < ci[, 2]))
  expect_false(isTRUE(all.equal(AIC(fit), AIC(fit, k = log(300)))))
})

test_that("Louis gate variance is classification-aware (wider than the sandwich)", {
  set.seed(10)
  d <- sim_gate2(n = 400)
  fs <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5,
                  variance = "sandwich",
                  control = mixqrgate_control(seed = 10, nstart = 6))
  fl <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5,
                  variance = "louis",
                  control = mixqrgate_control(seed = 10, nstart = 6))
  expect_identical(fl$se_method, "louis")
  se_sw <- sqrt(diag(fs$gate_vcov[[1]]))
  se_lo <- sqrt(diag(fl$gate_vcov[[1]]))
  ## Louis subtracts the missing information, so I_obs < A and SEs are larger
  expect_true(all(se_lo >= se_sw - 1e-8))
  expect_true(all(se_lo > 0))
})

test_that("missing data is handled with aligned rows", {
  set.seed(9)
  d <- sim_gate2(n = 200)
  d$z[c(3, 50, 120)] <- NA                    # gate covariate missing
  fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5,
                   control = mixqrgate_control(seed = 9, nstart = 5))
  expect_equal(fit$nobs, 197L)                # NA rows dropped, designs aligned
  expect_equal(nrow(fit$z), 197L)
})
