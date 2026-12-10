context("Survey weights")

set.seed(429153)

n <- 1e4
W1 <- rbinom(n, size = 1, prob = 0.5)
W2 <- rbinom(n, size = 1, prob = 0.65)
A <- rbinom(n, size = 1, prob = plogis(-0.4 + 0.2 * W2 + 0.15 * W1))
Y.1 <- rbinom(n, size = 1, prob = plogis(-1 + 1 + 1.5 * W1 + 0.3 * W2))
Y.0 <- rbinom(n, size = 1, prob = plogis(-1 + 0 + 1.5 * W1 + 0.3 * W2))

Y <- Y.1 * A + Y.0 * (1 - A)
tmp <- data.frame(W1, W2, A, Y, Y.1, Y.0)
truth <- mean(tmp$Y.1)

prob_S <- plogis(2 * W1 - 1)
S <- rbinom(n, 1, prob_S)
tmp <- tmp[S == 1, ]
wts <- 1 / prob_S[S == 1]

tmle <- sw(lmtp_tmle(tmp, "A", "Y", baseline = c("W1", "W2"), shift = static_binary_on,
                  weights = wts, folds = 2))

sdr <- sw(lmtp_sdr(tmp, "A", "Y", baseline = c("W1", "W2"), shift = static_binary_on,
                weights = wts, folds = 2))

tmle2 <- sw(ltmle(tmp, "A", "Y", baseline = c("W1", "W2"), weights = wts, folds = 2))

# tests
test_that("survey weight fidelity", {
  expect_equal(truth, tmle$estimate@x, tolerance = 0.01)
  expect_equal(truth, sdr$estimate@x, tolerance = 0.01)
  expect_equal(truth, as.vector(tmle2$estimates$`1`@x), tolerance = 0.01)
})

# Outcome-dependent sampling at a rate that differs by treatment: every treated
# row, every untreated row with the outcome, and 1 in 20 of the other untreated
# rows. The fitted models describe the population only if the learners receive
# the weights; without them the SDR estimate is far outside [0, 1].
set.seed(429153)

n <- 2e4
W <- rnorm(n)
A <- rbinom(n, size = 1, prob = plogis(-1 + W))
Y <- rbinom(n, size = 1, prob = plogis(-3 + W + 0.5 * W^2))
truth_cc <- mean(Y) # A has no effect on Y

S <- A == 1 | Y == 1 | runif(n) < 1 / 20
cc <- data.frame(W, A, Y)[S, ]
wts_cc <- ifelse(cc$A == 0 & cc$Y == 0, 20, 1)

tmle_cc <- sw(lmtp_tmle(cc, "A", "Y", baseline = "W", shift = static_binary_off,
                        weights = wts_cc, folds = 2))

sdr_cc <- sw(lmtp_sdr(cc, "A", "Y", baseline = "W", shift = static_binary_off,
                      weights = wts_cc, folds = 2))

test_that("fidelity with outcome-dependent sampling weights", {
  expect_lt(abs(tmle_cc$estimate@x - truth_cc), 0.02)
  expect_lt(abs(sdr_cc$estimate@x - truth_cc), 0.02)
})

test_that("learners receive the weights", {
  set.seed(52)
  n <- 2000
  d <- data.frame(id = seq_len(n), x = rnorm(n))
  d$y <- rbinom(n, size = 1, prob = plogis(-1 + d$x))
  w <- ifelse(d$y == 1, 1, 5)

  fit <- sw(run_ensemble(d, "y", "SL.glm", "binomial", "id", 2, w))
  expected <- glm(y ~ x, data = d, family = binomial(), weights = w)
  unweighted <- sw(run_ensemble(d, "y", "SL.glm", "binomial", "id", 2))
  expected_unweighted <- glm(y ~ x, data = d, family = binomial())

  expect_equal(unname(coef(fit$fitLibrary[[1]]$object)), unname(coef(expected)))
  expect_equal(unname(coef(unweighted$fitLibrary[[1]]$object)), unname(coef(expected_unweighted)))
  expect_error(run_ensemble(d, "y", "SL.glm", "binomial", "id", 2, w[-1]))
})
