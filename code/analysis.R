# Medicaid Expansion Event Study Analysis
#
# Analyzes the effect of Medicaid expansion on health insurance coverage
# and healthcare employment using difference-in-differences event studies.
#
# Uses simulated data in ../data/simulated/ for demonstration since
# the original data includes proprietary information.

library(pacman)
pacman::p_load(
  data.table, dplyr, tidyr, purrr, stringr, lubridate, janitor,
  ggplot2, scales, patchwork,
  fixest
)

# =============================================================================
# Configuration
# =============================================================================

CONFIG <- list(
  # Use simulated data for demonstration
  data_dir = "../data/simulated/",
  output   = "../output_test/", 

  # Plot dimensions
  plot_width  = 6,
  plot_height = 4,

  # Analysis parameters
  regress_start_year = 2010,

  # State filters
  max_state_fips = 56,
  dc_fips        = 11,

  # SEER age codes 5-14 = ages 15-64
  working_age_min = 5,
  working_age_max = 14
)

# Outcome labels for plots
OUTCOME_LABELS <- list(
  # Insurance outcomes (ACS)
  shr_hin_any  = "Share with Any Health Insurance",
  shr_hin_priv = "Share with Private Insurance",
  shr_hin_aid  = "Share with Medicaid",
  shr_hin_emp  = "Share with Employer Insurance",
  log_hin_any  = "Log Population with Any Insurance",
  log_hin_priv = "Log Population with Private Insurance",
  log_hin_aid  = "Log Population with Medicaid",
  oa_hin_priv  = "Share of Insured with Private",
  oa_hin_aid   = "Share of Insured with Medicaid",
  oa_hin_emp   = "Share of Insured with Employer",

  # Employment outcomes (QCEW)
  log_emplvl_10  = "Log Workers (All Industries)",
  log_emplvl_62  = "Log Healthcare Workers",
  prop_emplvl_10 = "Share of Population Working",
  prop_emplvl_62 = "Share of Population in Healthcare",
  health_shr     = "Share of Workers in Healthcare",
  log_emplvl_621 = "Log Outpatient Workers",
  log_emplvl_622 = "Log Hospital Workers",
  log_emplvl_623 = "Log Nursing Facility Workers",

  # Wage outcomes
  log_wage_bill_62 = "Log Healthcare Wage Bill",
  wages_62         = "Avg Wages per Healthcare Worker"
)

# Outcomes for summary tables
TABLE_OUTCOMES <- list(
  insurance  = c("shr_hin_any", "shr_hin_priv", "shr_hin_aid", "oa_hin_priv", "oa_hin_aid"),
  employment = c("log_emplvl_10", "log_emplvl_62", "prop_emplvl_10", "prop_emplvl_62", "health_shr"),
  wages      = c("log_wage_bill_62", "wages_62")
)

# =============================================================================
# Data Loading
# =============================================================================

load_treatment_status <- function() {
  treat <- fread(paste0(CONFIG$data_dir, "medicaid_expansion/treatment.csv"))

  # exp_treat: 1 = expanded during study period, 0 = never expanded
  # Drop states that expanded before 2014 (already treated) or after 2019 (not enough post-period)
  treat <- treat %>%
    select(statefips, exp_year, exp_date) %>%
    distinct() %>%
    mutate(
      exp_date = as.Date(exp_date),
      exp_treat = case_when(
        is.na(exp_year)         ~ 0,
        exp_year %in% 2014:2019 ~ 1,
        TRUE                    ~ NA_real_
      )
    )

  return(treat)
}

load_population <- function() {
  seer <- fread(paste0(CONFIG$data_dir, "seer_demographics.csv"))

  pop <- seer %>%
    filter(age >= CONFIG$working_age_min & age <= CONFIG$working_age_max) %>%
    rename(statefips = state_fips) %>%
    group_by(statefips, year) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")

  return(pop)
}

# =============================================================================
# Data Cleaning
# =============================================================================

apply_spec_filter <- function(df, spec) {
  # "2014" spec: cleaner DiD with single treatment date (main results)
  # "all" spec: includes staggered adopters 2014-2019 (robustness)
  if (spec == "2014") {
    df <- df %>% filter(is.na(exp_date) | exp_date == as.Date("2014-01-01"))
  }
  return(df)
}

clean_acs <- function(treat, spec) {
  # ACS = American Community Survey (annual, individual-level insurance data)
  acs <- fread(paste0(CONFIG$data_dir, "all_acs.csv"))

  acs_clean <- acs %>%
    filter(
      year >= CONFIG$regress_start_year,
      statefips <= CONFIG$max_state_fips,
      statefips != CONFIG$dc_fips
    ) %>%
    select(year, statefips, starts_with("hin_"), perwt) %>%
    mutate(across(starts_with("hin_"), ~ . * perwt)) %>%
    group_by(year, statefips) %>%
    summarise(
      total = sum(perwt, na.rm = TRUE),
      across(starts_with("hin_"), sum),
      .groups = "drop"
    ) %>%
    mutate(
      across(starts_with("hin_"), log, .names = "log_{.col}"),
      across(starts_with("hin_"), ~ . / total, .names = "shr_{.col}"),
      across(starts_with("hin_"), ~ . / hin_any, .names = "oa_{.col}")
    ) %>%
    left_join(treat, by = "statefips") %>%
    filter(!is.na(exp_treat)) %>%
    apply_spec_filter(spec) %>%
    mutate(reltime = if_else(is.na(exp_year), 0L, as.integer(year - exp_year))) %>%  # years relative to expansion
    rename(date = year)

  message("ACS sample size: ", nrow(acs_clean), " state-years")
  return(acs_clean)
}

clean_qcew <- function(treat, pop, spec) {
  # QCEW = Quarterly Census of Employment and Wages (state-quarter employment data)
  qcew <- fread(paste0(CONFIG$data_dir, "state_qcew_qtr.csv"))

  qcew_clean <- qcew %>%
    mutate(
      date = as.Date(date),
      statefips = area_fips %/% 1000
    ) %>%
    filter(
      date >= as.Date(paste0(CONFIG$regress_start_year, "-01-01")),
      statefips <= CONFIG$max_state_fips,
      statefips != CONFIG$dc_fips
    ) %>%
    mutate(
      emplvl_62_priv = if_else(own_code == 5, emplvl_62, 0),
      emplvl_62_pub  = if_else(own_code != 5, emplvl_62, 0)
    ) %>%
    group_by(statefips, date, year) %>%
    summarise(
      across(starts_with("emplvl_"), ~ sum(.x, na.rm = TRUE)),
      wages_62     = sum(real_qtrly_wages_62, na.rm = TRUE) / sum(emplvl_62, na.rm = TRUE),
      wage_bill_62 = sum(real_qtrly_wages_62, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      health_shr = emplvl_62 / emplvl_10,
      across(starts_with("emplvl_"), log, .names = "log_{.col}"),
      log_wage_bill_62 = log(wage_bill_62)
    ) %>%
    left_join(pop, by = c("statefips", "year")) %>%
    mutate(across(starts_with("emplvl_"), ~ . / population, .names = "prop_{.col}")) %>%
    left_join(treat, by = "statefips") %>%
    filter(!is.na(exp_treat)) %>%
    apply_spec_filter(spec) %>%
    mutate(
      statefips   = as.character(statefips),
      exp_quarter = floor_date(exp_date, "quarter"),
      reltime     = if_else(  # quarters relative to expansion (0 for never-treated)
        is.na(exp_quarter) | exp_year > 2019,
        0L,
        as.integer(quarters_between(exp_quarter, date))
      )
    )

  message("QCEW sample size: ", nrow(qcew_clean), " state-quarters")
  return(qcew_clean)
}

aggregate_for_plot <- function(df) {
  df %>%
    group_by(date, exp_treat) %>%
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
}

# =============================================================================
# Regression
# =============================================================================

run_event_study <- function(df, outcome) {
  # Standard event study with state + time FEs, relative time indicators for treated states
  # ref = -1 normalizes to the period before expansion
  spec <- as.formula(paste0(outcome, " ~ i(reltime, exp_treat == 1, ref = -1) | statefips + date"))
  model <- feols(spec, cluster = "statefips", data = df)
  return(model)
}

summarize_effects <- function(model, is_annual) {
  # Average treatment effects over different horizons (equally weighted)
  if (is_annual) {
    periods <- list(immediate = 0, short_run = 0:3, medium_run = 0:5)
  } else {
    periods <- list(year_1 = 0:4, year_3 = 0:12, year_5 = 0:20)
  }

  results <- map_dfr(names(periods), function(name) {
    times <- periods[[name]]
    coef_names <- paste0("reltime::", times, ":exp_treat == 1")
    coef_names <- coef_names[coef_names %in% names(coef(model))]

    if (length(coef_names) == 0) return(NULL)

    weights <- rep(1 / length(coef_names), length(coef_names))
    coefs   <- coef(model)[coef_names]
    ses     <- vcov(model)[coef_names, coef_names]

    tibble(
      horizon   = name,
      estimate  = sum(weights * coefs),
      std_error = sqrt(t(weights) %*% ses %*% weights)[1, 1]
    )
  })

  return(results)
}

save_table <- function(df, path, label) {
  cat(paste0("<tab:", label, ">\n"), file = path)
  write.table(df, file = path, append = TRUE, sep = "\t",
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}

# =============================================================================
# Plotting
# =============================================================================

get_y_scale <- function(outcome) {
  if (str_starts(outcome, "hin_|emplvl_")) {
    return(scale_y_continuous(labels = label_number(scale = 1e-6, suffix = "M")))
  } else if (str_starts(outcome, "wage_bill")) {
    return(scale_y_continuous(labels = label_number(scale = 1e-9, suffix = "B")))
  }
  return(NULL)
}

plot_time_series <- function(df, outcome, title, spec) {
  labels <- if (spec == "2014") {
    c("Never Expanded", "Expanded in 2014")
  } else {
    c("Never Expanded", "Expanded 2014-2019")
  }

  p <- ggplot(df, aes(x = date, y = .data[[outcome]], color = factor(exp_treat))) +
    geom_line() +
    scale_color_discrete(labels = labels) +
    labs(x = "Date", y = title, color = "Medicaid Expansion") +
    theme_minimal() +
    theme(legend.position = "bottom")

  y_scale <- get_y_scale(outcome)
  if (!is.null(y_scale)) p <- p + y_scale

  return(p)
}

plot_distribution <- function(df, outcome, title, spec) {
  labels <- if (spec == "2014") {
    c("Never Expanded", "Expanded in 2014")
  } else {
    c("Never Expanded", "Expanded 2014-2019")
  }

  hist_plot <- ggplot(df, aes(x = .data[[outcome]], fill = factor(exp_treat))) +
    geom_histogram(aes(y = after_stat(density)), alpha = 0.5, bins = 30, position = "identity") +
    scale_fill_discrete(labels = labels) +
    labs(x = title, y = "Density", fill = "Medicaid Expansion") +
    theme_minimal() +
    theme(legend.position = "bottom")

  stats <- summary(df[[outcome]])
  stats_text <- sprintf(
    "N:    %d\nMean: %.2f\nSD:   %.2f\nMin:  %.2f\n25%%:  %.2f\n50%%:  %.2f\n75%%:  %.2f\nMax:  %.2f",
    nrow(df), mean(df[[outcome]], na.rm = TRUE), sd(df[[outcome]], na.rm = TRUE),
    stats["Min."], stats["1st Qu."], stats["Median"], stats["3rd Qu."], stats["Max."]
  )

  stats_plot <- ggplot() +
    annotate("text", x = 0.1, y = 0.5, label = stats_text,
             hjust = 0, family = "mono", size = 3) +
    theme_void()

  hist_plot + stats_plot + plot_layout(widths = c(4, 1))
}

plot_event_study <- function(model, outcome, time_range, spec) {
  coef_tbl <- as.data.frame(model$coeftable) %>%
    clean_names() %>%
    mutate(
      reltime  = as.numeric(str_extract(rownames(model$coeftable), "(?<=reltime::)-?\\d+")),
      ci_upper = estimate + 1.96 * std_error,
      ci_lower = estimate - 1.96 * std_error
    ) %>%
    filter(reltime >= time_range[1] & reltime <= time_range[2]) %>%
    bind_rows(tibble(reltime = -1, estimate = 0, ci_upper = 0, ci_lower = 0))

  p <- ggplot(coef_tbl, aes(x = reltime, y = estimate)) +
    geom_hline(yintercept = 0, color = "red") +
    geom_vline(xintercept = -1, color = "red", linetype = "dashed") +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.2, fill = "steelblue") +
    geom_line(color = "steelblue") +
    geom_point(color = "steelblue", size = 2) +
    labs(x = "Relative Time", y = "Estimate") +
    theme_minimal()

  if (spec == "2014") {
    is_annual <- grepl("hin", outcome)
    if (is_annual) {
      p <- p + scale_x_continuous(
        breaks = seq(time_range[1], time_range[2], by = 2),
        labels = function(x) 2014 + x
      )
    } else {
      p <- p + scale_x_continuous(
        breaks = seq(time_range[1], time_range[2], by = 8),
        labels = function(x) 2014 + (x %/% 4)
      )
    }
  }

  return(p)
}

# =============================================================================
# Helpers
# =============================================================================

quarters_between <- function(start, end) {
  interval(start, end) %/% months(3)
}

# =============================================================================
# Main
# =============================================================================

run_analysis <- function(spec) {
  message("\n", strrep("=", 60))
  message("Running analysis: ", spec)
  message(strrep("=", 60))

  treat <- load_treatment_status()
  pop   <- load_population()

  acs_df  <- clean_acs(treat, spec)
  qcew_df <- clean_qcew(treat, pop, spec)

  acs_plot  <- aggregate_for_plot(acs_df)
  qcew_plot <- aggregate_for_plot(qcew_df)

  effects <- list(insurance = NULL, employment = NULL, wages = NULL)

  fig_dir <- paste0(CONFIG$output, "figures/")
  tab_dir <- paste0(CONFIG$output, "tables/")
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

  spec_suffix <- if (spec == "all") "" else paste0("_", spec)

  for (outcome in names(OUTCOME_LABELS)) {
    title <- OUTCOME_LABELS[[outcome]]
    message("  Processing: ", outcome)

    is_insurance <- grepl("^(hin_|shr_hin|log_hin|oa_hin)", outcome)
    df       <- if (is_insurance) acs_df else qcew_df
    plot_df  <- if (is_insurance) acs_plot else qcew_plot
    time_range <- if (is_insurance) c(-4, 5) else c(-16, 20)

    if (!outcome %in% names(df)) {
      message("    Skipping: not in data")
      next
    }

    p_time <- plot_time_series(plot_df, outcome, title, spec)
    ggsave(paste0(fig_dir, outcome, "_time", spec_suffix, ".pdf"),
           plot = p_time, width = CONFIG$plot_width, height = CONFIG$plot_height)

    p_distr <- plot_distribution(df, outcome, title, spec)
    ggsave(paste0(fig_dir, outcome, "_distr", spec_suffix, ".pdf"),
           plot = p_distr, width = CONFIG$plot_width + 1, height = CONFIG$plot_height)

    model <- run_event_study(df, outcome)
    p_es  <- plot_event_study(model, outcome, time_range, spec)
    ggsave(paste0(fig_dir, outcome, "_es", spec_suffix, ".pdf"),
           plot = p_es, width = CONFIG$plot_width + 2, height = CONFIG$plot_height)

    for (category in names(TABLE_OUTCOMES)) {
      if (outcome %in% TABLE_OUTCOMES[[category]]) {
        effect_df <- summarize_effects(model, is_annual = is_insurance)
        effect_df$outcome <- outcome
        effects[[category]] <- bind_rows(effects[[category]], effect_df)
      }
    }
  }

  for (category in names(effects)) {
    if (!is.null(effects[[category]])) {
      save_table(
        effects[[category]],
        paste0(tab_dir, "avg_effects_", category, spec_suffix, ".txt"),
        paste0("avg_effects_", category, spec_suffix)
      )
    }
  }

  message("Done!")
}

main <- function() {
  for (spec in c("all", "2014")) {
    run_analysis(spec)
  }
}

main()
