# survexpm() is a local copy of an unexported function from survival. Check each
# of its branches against transition probabilities that are known exactly.

survexpm <- mstate:::survexpm
tol <- 1e-10

# 1. No transitions: identity
expect_equal(survexpm(matrix(0, 3, 3)), diag(3), tolerance = tol)

# 2. One state with departures (competing risks, 1 -> 2 and 1 -> 3)
Q <- rbind(c(-0.5, 0.2, 0.3), 0, 0)
P_exact <- function(t) {
  p11 <- exp(-0.5 * t)
  rbind(c(p11, (1 - p11) * 0.2 / 0.5, (1 - p11) * 0.3 / 0.5),
        c(0, 1, 0),
        c(0, 0, 1))
}
expect_equal(survexpm(Q), P_exact(1), tolerance = tol)
expect_equal(survexpm(Q, time = 3), P_exact(3), tolerance = tol)

# 3. One state with arrivals (1 -> 3 and 2 -> 3)
Q <- rbind(c(-0.4, 0, 0.4), c(0, -1.5, 1.5), 0)
P_exact <- function(t) {
  rbind(c(exp(-0.4 * t), 0, 1 - exp(-0.4 * t)),
        c(0, exp(-1.5 * t), 1 - exp(-1.5 * t)),
        c(0, 0, 1))
}
expect_equal(survexpm(Q), P_exact(1), tolerance = tol)
expect_equal(survexpm(Q, time = 3), P_exact(3), tolerance = tol)

# 4. Pade approximation, illness-death model (1 -> 2, 1 -> 3, 2 -> 3).
# The largest absolute column sum of Q is 0.5, so these times use, in order,
# the four approximations for small norms (up to 0.015, 0.25, 0.95 and 2.1),
# degree 13 without scaling, and degree 13 with scaling and squaring.
Q <- rbind(c(-0.4, 0.3, 0.1), c(0, -0.2, 0.2), 0)
P_exact <- function(t) {
  p11 <- exp(-0.4 * t)
  p22 <- exp(-0.2 * t)
  p12 <- 0.3 / (0.4 - 0.2) * (p22 - p11)
  rbind(c(p11, p12, 1 - p11 - p12),
        c(0, p22, 1 - p22),
        c(0, 0, 1))
}
for (t in c(0.02, 0.2, 1, 3, 8, 40)) {
  expect_equal(survexpm(Q, time = t), P_exact(t), tolerance = tol,
               info = paste("illness-death, time =", t))
}

# 5. Pade approximation, reversible model (1 <-> 2), so Q is not triangular
Q <- rbind(c(-0.7, 0.7), c(0.3, -0.3))
P_exact <- function(t) {
  e <- exp(-(0.7 + 0.3) * t)
  rbind(c(0.3 + 0.7 * e, 0.7 - 0.7 * e),
        c(0.3 - 0.3 * e, 0.7 + 0.3 * e))
}
for (t in c(0.5, 10)) {
  expect_equal(survexpm(Q, time = t), P_exact(t), tolerance = tol,
               info = paste("reversible, time =", t))
}
