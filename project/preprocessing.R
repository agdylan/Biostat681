# =============================================================
# BIOSTAT 681 Final Project
# Step 1: Preprocess games.csv into the analytic dataset
#
# Input : games.csv (Kaggle "NBA games" dataset), in the working folder
# Output: nba_b2b.csv, one row per team per game, ready for IPW
#
# Run once first: install.packages("dplyr")
# =============================================================

library(dplyr)

games <- read.csv("games.csv")

# ---- 1. Clean the game-level data ---------------------------
games <- games %>%
  mutate(date    = as.Date(GAME_DATE_EST),
         game_id = as.character(GAME_ID)) %>%
  # Regular season only: GAME_ID starts with 2
  # (1 = preseason, 3 = All-Star, 4 = playoffs, 5 = play-in)
  filter(substr(game_id, 1, 1) == "2") %>%
  # Drop games with missing scores, then duplicate games
  filter(!is.na(PTS_home), !is.na(PTS_away)) %>%
  distinct(game_id, .keep_all = TRUE)

# Check the date range: the Kaggle file ends partway through 2022-23
range(games$date)
table(games$SEASON)

# Keep complete seasons only (2003-04 through 2021-22)
games <- games %>% filter(SEASON >= 2003, SEASON <= 2021)

# Drop the 2020 "bubble" games (Orlando, neutral site: no real home team)
games <- games %>%
  filter(!(SEASON == 2019 & date >= as.Date("2020-07-30")))

# ---- 2. Reshape: one row per team per game -------------------
home_rows <- games %>%
  transmute(game_id, date, season = SEASON,
            team = HOME_TEAM_ID, opp = VISITOR_TEAM_ID,
            home = 1, pts = PTS_home, opp_pts = PTS_away)

away_rows <- games %>%
  transmute(game_id, date, season = SEASON,
            team = VISITOR_TEAM_ID, opp = HOME_TEAM_ID,
            home = 0, pts = PTS_away, opp_pts = PTS_home)

tg <- bind_rows(home_rows, away_rows) %>%
  mutate(margin = pts - opp_pts,          # outcome Y
         win    = as.numeric(margin > 0))

# ---- 3. Rest days and schedule density -----------------------
# D = games on days 3-7 before today. Days 1 and 2 are left out because they
# define the treatment: a back-to-back team played on day 1 (and never on day 2,
# since the NBA doesn't schedule 3 games in 3 nights); a one-day-rest team
# played on day 2. Counting them would make D separate the two groups.
count_days_3_to_7 <- function(d) {
  sapply(seq_along(d), function(i) sum(d >= d[i] - 7 & d <= d[i] - 3))
}

tg <- tg %>%
  arrange(team, season, date) %>%
  group_by(team, season) %>%
  mutate(rest_days   = as.numeric(date - lag(date)) - 1,  # NA for season opener
         games_3to7  = count_days_3_to_7(date)) %>%       # D
  ungroup()

# ---- 4. Opponent rest (R) ------------------------------------
opp_rest <- tg %>% select(game_id, opp = team, opp_rest_days = rest_days)

tg <- tg %>%
  left_join(opp_rest, by = c("game_id", "opp")) %>%
  mutate(opp_rest = case_when(
    is.na(opp_rest_days) ~ "3+",     # opponent's season opener: long rest
    opp_rest_days == 0   ~ "0",
    opp_rest_days == 1   ~ "1",
    opp_rest_days == 2   ~ "2",
    TRUE                 ~ "3+"),
    opp_rest = factor(opp_rest, levels = c("0", "1", "2", "3+")))

# ---- 5. Prior-season strength (Q for the team, O for the opponent) ----
season_wpct <- tg %>%
  group_by(team, season) %>%
  summarise(wpct = mean(win), .groups = "drop") %>%
  mutate(season = season + 1)              # last season's win % attached to this season

tg <- tg %>%
  left_join(season_wpct %>% rename(team_prev_wpct = wpct),
            by = c("team", "season")) %>%
  left_join(season_wpct %>% rename(opp = team, opp_prev_wpct = wpct),
            by = c("opp", "season"))

# ---- 6. Treatment and analytic sample ------------------------
nba <- tg %>%
  filter(!is.na(rest_days),               # drop each team's season opener
         rest_days %in% c(0, 1),          # back-to-back vs. exactly one day off
         season >= 2004,                  # 2003-04 has no prior season for Q and O
         !is.na(team_prev_wpct),          # expansion team (Charlotte 2004-05)
         !is.na(opp_prev_wpct)) %>%       #   has no prior season either
  mutate(A = as.numeric(rest_days == 0))  # treatment

# ---- 7. Checks -----------------------------------------------
nrow(nba)                                  # analytic sample size
mean(nba$A)                                # share of back-to-backs
length(unique(nba$game_id))                # number of distinct games
colSums(is.na(nba))                        # all 0 except opp_rest_days (not used)

table(nba$season, nba$A)                   # back-to-backs by season
table(nba$games_3to7, nba$A)               # positivity check for D
table(nba$opp_rest, nba$A)                 # positivity check for R

# Unadjusted difference in mean margin (no confounding adjustment)
with(nba, tapply(margin, A, mean))
with(nba, mean(margin[A == 1]) - mean(margin[A == 0]))

# ---- 8. Save -------------------------------------------------
nba_out <- nba %>%
  select(game_id, date, season, team, opp,
         A, margin, home, opp_rest, games_3to7,
         opp_prev_wpct, team_prev_wpct)

write.csv(nba_out, "nba_b2b.csv", row.names = FALSE)
