## Illustrative worked example for the oncology portfolio CDP framework:
## biomarker-driven population strategy comparison for one Phase 3 decision.
##
## Model: log-HR in biomarker-positive (B+) and -negative (B-) patients,
## theta_plus and theta_minus, updated from randomized Phase 2 data with a
## skeptical prior on the interaction (subgroup differences shrink toward 0).
## Phase 3 strategies are then compared on assurance (Bayesian PoS), sample
## size, screening burden, time to readout, and addressable population.
## All inputs are hypothetical.  Base R only.

set.seed(20261206)

## ---------- 1. Evidence: hypothetical randomized Phase 2 -------------------
prev      <- 0.45                 # B+ prevalence at the current cutoff
hr_plus   <- 0.60; ev_plus  <- 80 # observed HR and events in B+
hr_minus  <- 0.92; ev_minus <- 70 # observed HR and events in B-

## ---------- 2. Prior and posterior (linear-Gaussian, closed form) ---------
## Parameterize theta = (theta_bar, delta): theta_plus = theta_bar + (1-prev)*delta,
## theta_minus = theta_bar - prev*delta, so theta_bar is the prevalence-weighted
## all-comer log-HR and delta = theta_plus - theta_minus is the interaction.
prior_mean <- c(theta_bar = log(0.80), delta = 0)
prior_sd   <- c(0.40, 0.20)   # weak on overall effect, skeptical on interaction
A  <- rbind(c(1, 1 - prev), c(1, -prev))             # maps (theta_bar, delta) -> (theta_plus, theta_minus)
y  <- c(log(hr_plus), log(hr_minus))
V  <- diag(c(4 / ev_plus, 4 / ev_minus))              # log-HR sampling variances
P0 <- diag(1 / prior_sd^2)
Ppost <- P0 + t(A) %*% solve(V) %*% A
Spost <- solve(Ppost)
mpost <- as.vector(Spost %*% (P0 %*% prior_mean + t(A) %*% solve(V) %*% y))
names(mpost) <- names(prior_mean)
## posterior for (theta_plus, theta_minus)
m_pm <- as.vector(A %*% mpost); S_pm <- A %*% Spost %*% t(A)
cat("Posterior HR  B+:", round(exp(m_pm[1]), 3), " (sd log-HR", round(sqrt(S_pm[1, 1]), 3), ")\n")
cat("Posterior HR  B-:", round(exp(m_pm[2]), 3), " (sd log-HR", round(sqrt(S_pm[2, 2]), 3), ")\n")
cat("Posterior HR all:", round(exp(mpost[1]), 3), " (sd log-HR", round(sqrt(Spost[1, 1]), 3), ")\n")
cat("P(interaction delta < 0):", round(pnorm(0, mpost[2], sqrt(Spost[2, 2])), 3), "\n\n")

## ---------- 3. Timeline model: uniform accrual, exponential survival -------
med_ctrl <- 12               # control median PFS, months
screen_rate <- 60            # patients screened per month (site capacity)
fu_min <- 6                  # minimum follow-up before readout, months
expected_events <- function(t, n, acc_rate, lam_c, hr) {
  T_acc <- n / acc_rate; u_max <- min(t, T_acc)
  lam <- c(lam_c, lam_c * hr)
  sum(sapply(lam, function(l) (acc_rate / 2) * (u_max - (1 - exp(-l * u_max)) * exp(-l * (t - u_max)) / l)))
}
time_to_events <- function(D, n, acc_rate, hr) {
  lam_c <- log(2) / med_ctrl
  f <- function(t) expected_events(t, n, acc_rate, lam_c, hr) - D
  uniroot(f, c(0.1, 400))$root
}
events_needed <- function(hr_alt, alpha = 0.025, power = 0.9)
  ceiling(4 * (qnorm(1 - alpha) + qnorm(power))^2 / log(hr_alt)^2)

## ---------- 4. Strategies -----------------------------------------------
nsim <- 50000
draw <- function(n, mu, Sigma) {
  L <- chol(Sigma); matrix(rnorm(n * length(mu)), n) %*% L + matrix(mu, n, length(mu), byrow = TRUE)
}
th <- draw(nsim, m_pm, S_pm); th_plus <- th[, 1]; th_minus <- th[, 2]
th_all <- prev * th_plus + (1 - prev) * th_minus     # approx all-comer log-HR
zcrit <- qnorm(0.975)

## A. All-comers, powered for HR 0.75
D_A <- events_needed(0.75); N_A <- ceiling(D_A / 0.70)
pos_A <- mean(rnorm(nsim, th_all * sqrt(D_A) / 2) < -zcrit)
t_A <- max(time_to_events(D_A, N_A, screen_rate, exp(mpost[1])), N_A / screen_rate + fu_min)

## B. B+ only, powered for HR 0.65
D_B <- events_needed(0.65); N_B <- ceiling(D_B / 0.70)
pos_B <- mean(rnorm(nsim, th_plus * sqrt(D_B) / 2) < -zcrit)
t_B <- max(time_to_events(D_B, N_B, screen_rate * prev, exp(m_pm[1])), N_B / (screen_rate * prev) + fu_min)

## C. All-comers with alpha split: B+ (0.02) and all (0.005), no recycling
D_C <- D_A; N_C <- N_A; D_Cp <- round(prev * D_C)
z_all <- rnorm(nsim, th_all * sqrt(D_C) / 2)
## B+ statistic correlated with all-comer statistic through shared events
rho   <- sqrt(prev)
z_pl  <- rho * z_all + sqrt(1 - rho^2) * rnorm(nsim) + (th_plus * sqrt(D_Cp) / 2 - rho * th_all * sqrt(D_C) / 2)
pos_C_any <- mean(z_pl < qnorm(1 - 0.02) * -1 | z_all < qnorm(1 - 0.005) * -1)
pos_C_all <- mean(z_all < -qnorm(1 - 0.005))
t_C <- t_A

## D. Adaptive enrichment (two-stage, inverse-normal combination, closed test)
##    Stage 1: all-comers to D1 events.  Interim: if B- looks weak, restrict
##    stage 2 to B+ only; else continue all-comers.  Illustrative decision rule.
D1 <- 200; D1p <- round(prev * D1); D1m <- D1 - D1p
D2_all <- D_A - D1; D2_plus <- 150
w1 <- sqrt(0.4); w2 <- sqrt(0.6)
z1p <- rnorm(nsim, th_plus * sqrt(D1p) / 2); z1m <- rnorm(nsim, th_minus * sqrt(D1m) / 2)
z1a <- (sqrt(D1p) * z1p + sqrt(D1m) * z1m) / sqrt(D1)
restrict <- z1m > -0.5                      # B- not showing benefit at interim
simes <- function(p1, p2) pmin(2 * pmin(p1, p2), pmax(p1, p2))
p1_int <- simes(pnorm(z1a), pnorm(z1p))     # stage-1 intersection p-value
z1_int <- -qnorm(p1_int)                     # as a "z" in the rejection direction
## stage 2
D2p_r <- D2_plus
z2p_r <- rnorm(nsim, th_plus * sqrt(D2p_r) / 2)                  # restricted path
D2p_c <- round(prev * D2_all); D2m_c <- D2_all - D2p_c
z2p_c <- rnorm(nsim, th_plus * sqrt(D2p_c) / 2); z2m_c <- rnorm(nsim, th_minus * sqrt(D2m_c) / 2)
z2a_c <- (sqrt(D2p_c) * z2p_c + sqrt(D2m_c) * z2m_c) / sqrt(D2_all)
comb <- function(z1, z2) w1 * z1 + w2 * z2
## restricted: reject H+ needs intersection and H+ both rejected
Zint_r <- w1 * z1_int + w2 * (-z2p_r)            # stage-2 only tests B+, valid for intersection
Zplus_r <- w1 * (-z1p) + w2 * (-z2p_r)
succ_r <- Zint_r > zcrit & Zplus_r > zcrit
## continued: test H_all (and H+) under closed testing
p2_int <- simes(pnorm(z2a_c), pnorm(z2p_c)); z2_int <- -qnorm(p2_int)
Zint_c <- w1 * z1_int + w2 * z2_int
Zall_c <- w1 * (-z1a) + w2 * (-z2a_c); Zplus_c <- w1 * (-z1p) + w2 * (-z2p_c)
succ_c <- Zint_c > zcrit & (Zall_c > zcrit | Zplus_c > zcrit)
succ_D <- ifelse(restrict, succ_r, succ_c)
pos_D <- mean(succ_D); p_restrict <- mean(restrict)
## timeline: stage 1 all-comers then either B+ only or all-comers
N1 <- ceiling(D1 / 0.5)   # patients enrolled by interim (approx)
t_D_c <- t_A
t_D_r <- N1 / screen_rate + ceiling(D2_plus / 0.7) / (screen_rate * prev) + fu_min
t_D <- p_restrict * t_D_r + (1 - p_restrict) * t_D_c
N_D <- p_restrict * (N1 + ceiling(D2_plus / 0.7)) + (1 - p_restrict) * N_A

## ---------- 5. Report ------------------------------------------------------
tab <- data.frame(
  strategy = c("A. All-comers (HR 0.75)", "B. B+ only (HR 0.65)",
               "C. All-comers, alpha split B+/all", "D. Adaptive enrichment (2-stage)"),
  events   = c(D_A, D_B, D_C, paste0(D1, "+", D2_plus, "/", D2_all)),
  randomized = c(N_A, N_B, N_C, round(N_D)),
  screened = c(N_A, ceiling(N_B / prev), N_C, NA),
  months_to_readout = round(c(t_A, t_B, t_C, t_D), 1),
  PoS = round(c(pos_A, pos_B, pos_C_any, pos_D), 3),
  addressable_share = c(1, prev, 1, round(p_restrict * prev + (1 - p_restrict) * 1, 2))
)
tab$screened[4] <- round(p_restrict * (N1 + ceiling(D2_plus / 0.7) / prev) + (1 - p_restrict) * N_A)
print(tab, row.names = FALSE)
cat("\nStrategy C: P(all-comer win at 0.005) =", round(pos_C_all, 3),
    "; Strategy D: P(restrict at interim) =", round(p_restrict, 3), "\n")

## ---------- 6. Value of information for waiting --------------------------
## Suppose a parallel Phase 2 in another indication will report in 6 months
## and is modeled as an additional 60-event study in B- sharing the same
## theta_minus (full borrowing, for illustration). EVSI = expected gain in
## value from choosing A vs B after seeing it, minus 0 for choosing now.
value <- function(pos, share, months) pos * share * 1000 * exp(-0.10 * months / 12)  # rNPV-like, arbitrary units
v_now <- c(A = value(pos_A, 1, t_A), B = value(pos_B, prev, t_B))
cat("\nValue now:  A =", round(v_now["A"]), " B =", round(v_now["B"]), " -> choose", names(which.max(v_now)), "\n")
## preposterior: simulate future data, update theta_minus, recompute PoS of A and B
nfut <- 4000; gain <- numeric(nfut)
for (i in seq_len(nfut)) {
  th_true <- draw(1, m_pm, S_pm)
  yfut <- rnorm(1, th_true[2], sqrt(4 / 60))
  ## update (theta_plus, theta_minus) with observation on theta_minus
  H <- matrix(c(0, 1), 1); Sv <- 4 / 60
  K <- S_pm %*% t(H) %*% solve(H %*% S_pm %*% t(H) + Sv)
  m_new <- as.vector(m_pm + K %*% (yfut - H %*% m_pm)); S_new <- S_pm - K %*% H %*% S_pm
  thn <- draw(4000, m_new, S_new)
  posA <- mean(rnorm(4000, (prev * thn[, 1] + (1 - prev) * thn[, 2]) * sqrt(D_A) / 2) < -zcrit)
  posB <- mean(rnorm(4000, thn[, 1] * sqrt(D_B) / 2) < -zcrit)
  vA <- value(posA, 1, t_A + 6); vB <- value(posB, prev, t_B + 6)
  gain[i] <- max(vA, vB)
}
evsi_wait <- mean(gain) - max(v_now)
cat("Expected value if we wait 6 months then decide:", round(mean(gain)),
    "\nNet value of waiting (EVSI minus delay cost):", round(evsi_wait), "\n")

## ---------- 7. Sensitivity: how skeptical is the interaction prior? -------
cat("
Sensitivity of PoS to the interaction-prior sd (A = all-comers, B = B+ only):
")
for (sd_delta in c(0.10, 0.20, 0.40, 0.80)) {
  P0s <- diag(1 / c(prior_sd[1], sd_delta)^2)
  Ss  <- solve(P0s + t(A) %*% solve(V) %*% A)
  ms  <- as.vector(Ss %*% (P0s %*% prior_mean + t(A) %*% solve(V) %*% y))
  mp  <- as.vector(A %*% ms); Sp <- A %*% Ss %*% t(A)
  ths <- draw(nsim, mp, Sp); ta <- prev * ths[, 1] + (1 - prev) * ths[, 2]
  pA <- mean(rnorm(nsim, ta * sqrt(D_A) / 2) < -zcrit)
  pB <- mean(rnorm(nsim, ths[, 1] * sqrt(D_B) / 2) < -zcrit)
  cat(sprintf("  sd(delta)=%.2f  HR+ %.3f  HR- %.3f  PoS A %.3f  PoS B %.3f  value A %4.0f  value B %4.0f
",
              sd_delta, exp(mp[1]), exp(mp[2]), pA, pB, value(pA, 1, t_A), value(pB, prev, t_B)))
}
