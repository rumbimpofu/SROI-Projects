# ==============================================================================
# Probabilistic SROI Modeling (Monte Carlo Simulation)
# ------------------------------------------------------------------------------
# Instead of one fixed SROI ratio, every uncertain input (financial proxy,
# deadweight, attribution) is drawn from a triangular distribution
# (min / most likely / max), and the calculation is repeated 10,000 times.
# Output: a distribution of SROI values, a 95% interval, and a sensitivity view.
#
# >>> Replace the placeholder numbers in the `outcomes` table with your own. <<<
# ==============================================================================

library(tidyverse)

set.seed(42)          # reproducible results
n_sims       <- 10000 # number of simulations
discount_rate <- 0.035 # social discount rate (3.5% is a common choice)

# ------------------------------------------------------------------------------
# 1. Helper: random draws from a triangular distribution (no extra package needed)
# ------------------------------------------------------------------------------
rtri <- function(n, min, mode, max) {
  u  <- runif(n)
  fc <- (mode - min) / (max - min)
  ifelse(
    u < fc,
    min + sqrt(u * (max - min) * (mode - min)),
    max - sqrt((1 - u) * (max - min) * (max - mode))
  )
}

# ------------------------------------------------------------------------------
# 2. Inputs
# ------------------------------------------------------------------------------
# Total investment (could also be made uncertain with rtri() if you want)
investment <- 100000

# One row per outcome. Each uncertain input has a min / mode / max.
#   proxy       = financial value of the outcome per participant per year ($)
#   deadweight  = share that would have happened anyway (0-1)
#   attribution = share caused by your program rather than others (0-1)
#   duration    = years the outcome lasts
#   dropoff     = yearly decline in the outcome after year 1 (0-1)
outcomes <- tribble(
  ~outcome,               ~participants, ~proxy_min, ~proxy_mode, ~proxy_max,
  ~dw_min, ~dw_mode, ~dw_max, ~attr_min, ~attr_mode, ~attr_max, ~duration, ~dropoff,
  "Improved employment",   60,           6000,       9000,        12000,
  0.15,    0.25,     0.40,   0.60,      0.75,       0.90,       3,         0.30,
  "Better mental health",  80,           800,        1500,        2500,
  0.20,    0.30,     0.45,   0.50,      0.65,       0.80,       2,         0.40,
  "Reduced social isolation", 100,       300,        600,         1000,
  0.10,    0.20,     0.35,   0.50,      0.70,       0.85,       2,         0.50
)

# ------------------------------------------------------------------------------
# 3. Simulate one outcome
# ------------------------------------------------------------------------------
# Present-value multiplier: sums benefits over `duration` years, applying
# the yearly drop-off and discounting each year.
pv_factor <- function(duration, dropoff, rate) {
  years <- seq_len(duration)
  sum((1 - dropoff)^(years - 1) / (1 + rate)^years)
}

simulate_outcome <- function(outcome, participants,
                             proxy_min, proxy_mode, proxy_max,
                             dw_min, dw_mode, dw_max,
                             attr_min, attr_mode, attr_max,
                             duration, dropoff,
                             n = n_sims, rate = discount_rate) {
  tibble(
    sim         = seq_len(n),
    outcome     = outcome,
    proxy       = rtri(n, proxy_min, proxy_mode, proxy_max),
    deadweight  = rtri(n, dw_min,    dw_mode,    dw_max),
    attribution = rtri(n, attr_min,  attr_mode,  attr_max),
    pv          = pv_factor(duration, dropoff, rate)
  ) |>
    mutate(
      value = participants * proxy * (1 - deadweight) * attribution * pv
    )
}

# ------------------------------------------------------------------------------
# 4. Run the simulation
# ------------------------------------------------------------------------------
sim_long <- pmap_dfr(outcomes, simulate_outcome)

sim_total <- sim_long |>
  group_by(sim) |>
  summarise(total_value = sum(value), .groups = "drop") |>
  mutate(sroi = total_value / investment)

# ------------------------------------------------------------------------------
# 5. Summary statistics
# ------------------------------------------------------------------------------
sroi_summary <- sim_total |>
  summarise(
    mean       = mean(sroi),
    median     = median(sroi),
    sd         = sd(sroi),
    lower_95   = quantile(sroi, 0.025),
    upper_95   = quantile(sroi, 0.975),
    prob_above_1 = mean(sroi > 1)  # probability the program returns more than it costs
  )

print(round(sroi_summary, 2))

cat(sprintf(
  "\nWe are 95%% confident the social return falls between $%.2f and $%.2f for every $1 invested (median $%.2f).\n",
  sroi_summary$lower_95, sroi_summary$upper_95, sroi_summary$median
))
cat(sprintf("Probability SROI exceeds $1.00: %.1f%%\n", 100 * sroi_summary$prob_above_1))

# ------------------------------------------------------------------------------
# 6. Plot: distribution of SROI with 95% interval
# ------------------------------------------------------------------------------
p_density <- ggplot(sim_total, aes(x = sroi)) +
  geom_density(fill = "#4C78A8", alpha = 0.5, colour = "#2F4B7C") +
  geom_vline(xintercept = sroi_summary$median, linewidth = 1) +
  geom_vline(xintercept = c(sroi_summary$lower_95, sroi_summary$upper_95),
             linetype = "dashed", colour = "firebrick") +
  geom_vline(xintercept = 1, linetype = "dotted", colour = "grey30") +
  labs(
    title    = "Probabilistic SROI: Distribution of Social Return",
    subtitle = sprintf("%s simulations | solid = median, dashed = 95%% interval, dotted = break-even ($1)",
                       format(n_sims, big.mark = ",")),
    x = "SROI ($ of social value per $1 invested)",
    y = "Density"
  ) +
  theme_minimal(base_size = 13)

print(p_density)

# ------------------------------------------------------------------------------
# 7. Which outcomes drive the uncertainty?
# ------------------------------------------------------------------------------
# Correlation between each outcome's simulated value and the total SROI.
# Higher = that outcome contributes more of the overall uncertainty.
sensitivity <- sim_long |>
  select(sim, outcome, value) |>
  pivot_wider(names_from = outcome, values_from = value) |>
  left_join(select(sim_total, sim, sroi), by = "sim") |>
  select(-sim) |>
  summarise(across(-sroi, ~ cor(.x, sroi, method = "spearman"))) |>
  pivot_longer(everything(), names_to = "outcome", values_to = "correlation")

p_sens <- ggplot(sensitivity, aes(x = reorder(outcome, correlation), y = correlation)) +
  geom_col(fill = "#F58518") +
  coord_flip() +
  labs(
    title = "Sensitivity: Which Outcomes Drive SROI Uncertainty?",
    x = NULL,
    y = "Spearman correlation with total SROI"
  ) +
  theme_minimal(base_size = 13)

print(p_sens)

# Optional: sensitivity of each *input* (proxy, deadweight, attribution)
# across all outcomes combined
input_sensitivity <- sim_long |>
  select(sim, outcome, proxy, deadweight, attribution) |>
  pivot_wider(names_from = outcome,
              values_from = c(proxy, deadweight, attribution)) |>
  left_join(select(sim_total, sim, sroi), by = "sim") |>
  select(-sim) |>
  summarise(across(-sroi, ~ cor(.x, sroi, method = "spearman"))) |>
  pivot_longer(everything(), names_to = "input", values_to = "correlation") |>
  arrange(desc(abs(correlation)))

print(input_sensitivity)

# ------------------------------------------------------------------------------
# 8. Save results (optional)
# ------------------------------------------------------------------------------
# ggsave("sroi_distribution.png", p_density, width = 8, height = 5, dpi = 300)
# ggsave("sroi_sensitivity.png",  p_sens,    width = 8, height = 4, dpi = 300)
# write_csv(sim_total, "sroi_simulations.csv")
