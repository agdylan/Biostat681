# =============================================================
# BIOSTAT 681 Final Project
# Step 2: IPW estimate of the effect of a back-to-back on point margin
#         (+ outcome regression and AIPW as robustness checks)
#
# Input : nba_b2b.csv (made by 01_preprocess.R), in the working folder
# Output: printed results, ps_overlap.png, results_table.csv
#
# Follows the course labs 03IPWBalEst and 04ORDREst.
# Run once first: install.packages("ggplot2")
# =============================================================

library(ggplot2)

# ---- 0. Load data and restore variable types -----------------
nba <- read.csv("nba_b2b.csv")

nba$opp_rest <- factor(nba$opp_rest, levels = c("0", "1", "2", "3+"))
nba$season   <- factor(nba$season)
# D: merge the sparse value 4 into "3+" (only 88 team-games had 4)
nba$D <- factor(pmin(nba$games_3to7, 3), levels = 0:3, labels = c("0", "1", "2", "3+"))

A <- nba$A          # treatment: 1 = back-to-back, 0 = one day of rest
Y <- nba$margin     # outcome: point margin

dim(nba)

# ---- 1. Baseline differences (like Table 12.1) ---------------
baseline <- rbind(
  "Home game, %"                 = tapply(nba$home, A, mean) * 100,
  "Opponent on back-to-back, %"  = tapply(nba$opp_rest == "0", A, mean) * 100,
  "Opponent 1 day rest, %"       = tapply(nba$opp_rest == "1", A, mean) * 100,
  "Games in days 3-7 (mean)"     = tapply(nba$games_3to7, A, mean),
  "Opponent prior-season win %"  = tapply(nba$opp_prev_wpct, A, mean) * 100,
  "Team prior-season win %"      = tapply(nba$team_prev_wpct, A, mean) * 100
)
colnames(baseline) <- c("A=0 (1 day rest)", "A=1 (back-to-back)")
round(baseline, 2)

# ---- 2. Propensity-score model -------------------------------
PS.formula <- A ~ home + opp_rest + D +
  opp_prev_wpct + I(opp_prev_wpct^2) +
  team_prev_wpct + I(team_prev_wpct^2) +
  season

PS <- glm(PS.formula, data = nba, family = binomial())
PS.Est <- predict(PS, type = "response")
round(c(min = min(PS.Est), mean = mean(PS.Est), max = max(PS.Est)), 3)

# ---- 3. IPW estimates: Horvitz-Thompson and Hajek ------------
IPW.HT <- mean((A / PS.Est - (1 - A) / (1 - PS.Est)) * Y)

IPW.Weight <- A / PS.Est + (1 - A) / (1 - PS.Est)
IPW.Hajek  <- coef(lm(Y ~ A, weights = IPW.Weight))["A"]   # main estimate

round(c(Horvitz_Thompson = IPW.HT, Hajek = IPW.Hajek), 3)

# ---- 4. IPW diagnostics --------------------------------------
summary(PS.Est)

# Mean weight should be about 2; each arm about 1
round(c(mean(IPW.Weight), mean(A / PS.Est), mean((1 - A) / (1 - PS.Est))), 4)

# Largest weights
round(summary(IPW.Weight), 2)

# Effective sample size
ESS.IPW <- sum(IPW.Weight)^2 / sum(IPW.Weight^2)
round(c(ESS = ESS.IPW, n = nrow(nba)), 1)

# Overlap plot (positivity)
p_overlap <- ggplot(data.frame(ps = PS.Est,
                               group = ifelse(A == 1, "Back-to-back", "One day rest")),
                    aes(x = ps, fill = group)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 alpha = 0.55, position = "identity") +
  scale_fill_manual(values = c("Back-to-back" = "#E69F00", "One day rest" = "#56B4E9")) +
  labs(x = "Estimated propensity score  P(back-to-back | X)", y = "Density", fill = NULL) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top")
print(p_overlap)
ggsave("ps_overlap.png", p_overlap, width = 7, height = 4.5, dpi = 300, bg = "white")

# ---- 5. Covariate balance: standardized mean differences -----
# SMD = (mean in A=1 - mean in A=0) / pooled SD, before and after weighting.
# Rule of thumb: |SMD| < 0.1 is good balance.
Xmat <- model.matrix(~ home + opp_rest + D + opp_prev_wpct + team_prev_wpct + season,
                     data = nba)[, -1]

smd <- function(x, w) {
  m1 <- weighted.mean(x[A == 1], w[A == 1])
  m0 <- weighted.mean(x[A == 0], w[A == 0])
  s  <- sqrt((var(x[A == 1]) + var(x[A == 0])) / 2)
  (m1 - m0) / s
}
balance <- data.frame(
  before = apply(Xmat, 2, smd, w = rep(1, nrow(nba))),
  after  = apply(Xmat, 2, smd, w = IPW.Weight)
)
round(balance, 3)
round(c(max_abs_before = max(abs(balance$before)),
        max_abs_after  = max(abs(balance$after))), 3)

# ---- 6. Outcome regression (standardization) -----------------
OR.formula <- margin ~ A + home + opp_rest + D +
  opp_prev_wpct + I(opp_prev_wpct^2) +
  team_prev_wpct + I(team_prev_wpct^2) +
  season + A:home

OR <- lm(OR.formula, data = nba)

data1 <- data0 <- nba
data1$A <- 1
data0$A <- 0
OR1.Est <- predict(OR, newdata = data1)
OR0.Est <- predict(OR, newdata = data0)

ATE.OR <- mean(OR1.Est - OR0.Est)

# ---- 7. AIPW / doubly robust ---------------------------------
ATE.DR <- mean(A * (Y - OR1.Est) / PS.Est -
                 (1 - A) * (Y - OR0.Est) / (1 - PS.Est) +
                 (OR1.Est - OR0.Est))

ATE.Unadj <- mean(Y[A == 1]) - mean(Y[A == 0])

round(c(Unadjusted = ATE.Unadj, IPW_HT = IPW.HT, IPW_Hajek = unname(IPW.Hajek),
        OR = ATE.OR, AIPW = ATE.DR), 3)

# ---- 8. Bootstrap (resampling GAMES, not rows) ---------------
# Each game appears twice (once per team), so both rows of a game are kept
# together. Everything else follows the lab: refit PS and OR in each draw.
set.seed(681)
B <- 200
ATE.Boot <- matrix(NA_real_, B, 3)
colnames(ATE.Boot) <- c("IPW", "OR", "AIPW")

rows_by_game <- split(seq_len(nrow(nba)), nba$game_id)
n_games <- length(rows_by_game)

for (bb in 1:B) {
  Index <- unlist(rows_by_game[sample(n_games, n_games, replace = TRUE)],
                  use.names = FALSE)
  data.Boot <- nba[Index, ]
  A.Boot <- data.Boot$A
  Y.Boot <- data.Boot$margin
  
  PS.Boot <- glm(PS.formula, data = data.Boot, family = binomial())
  PS.Est.Boot <- predict(PS.Boot, type = "response")
  
  OR.Boot <- lm(OR.formula, data = data.Boot)
  data1.Boot <- data0.Boot <- data.Boot
  data1.Boot$A <- 1
  data0.Boot$A <- 0
  OR1.Boot <- predict(OR.Boot, newdata = data1.Boot)
  OR0.Boot <- predict(OR.Boot, newdata = data0.Boot)
  
  W.Boot <- A.Boot / PS.Est.Boot + (1 - A.Boot) / (1 - PS.Est.Boot)
  ATE.IPW.Boot <- coef(lm(Y.Boot ~ A.Boot, weights = W.Boot))["A.Boot"]
  ATE.OR.Boot  <- mean(OR1.Boot - OR0.Boot)
  ATE.DR.Boot  <- mean(A.Boot * (Y.Boot - OR1.Boot) / PS.Est.Boot -
                         (1 - A.Boot) * (Y.Boot - OR0.Boot) / (1 - PS.Est.Boot) +
                         (OR1.Boot - OR0.Boot))
  ATE.Boot[bb, ] <- c(ATE.IPW.Boot, ATE.OR.Boot, ATE.DR.Boot)
  
  if (bb %% 20 == 0) cat("bootstrap draw", bb, "of", B, "\n")
}

# ---- 9. Results table ----------------------------------------
results <- data.frame(
  Estimator = c("IPW (Hajek)", "Outcome regression", "AIPW"),
  ATE = c(unname(IPW.Hajek), ATE.OR, ATE.DR),
  SE  = apply(ATE.Boot, 2, sd),
  LCL = apply(ATE.Boot, 2, quantile, probs = 0.025),
  UCL = apply(ATE.Boot, 2, quantile, probs = 0.975)
)
results[, -1] <- round(results[, -1], 3)
results

write.csv(results, "results_table.csv", row.names = FALSE)