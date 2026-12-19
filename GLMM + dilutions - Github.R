###############################################################################
# Miracula nipponica - Vertical Distribution & Decoupling (Q1 & Q2 + Sensitivity)
# Adapted for Repository.xlsx (sheets: Annual_BIO and Annual_ENV)
#
# Purpose:
#   Reproduces the binomial GLMMs testing:
#     (Q1) whether qPCR detection shifts deeper over spring (Depth10 * Week),
#     (Q2) whether that shift persists after controlling for host abundance (LogHost),
#     (Q3) sensitivity to reclassifying 6 dilution-rescued 0 m samples as positive.
#
###############################################################################

library(readxl)     # Read Excel sheets without leaving R/Excel formula artifacts
library(dplyr)      # Data wrangling and grouped summaries
library(tidyr)      # Reshaping environmental depth profiles (pivot_wider)
library(lubridate)  # Safe date parsing and elapsed-week arithmetic
library(lme4)       # Binomial generalized linear mixed-effects models (glmer)

# ---- 0. CONFIGURATION & THRESHOLDS ------------------------------------------
# Centralizing thresholds keeps the assay cutoff and depth-layer definitions
# explicit and auditable across both primary and sensitivity analyses.
REPO_FILE <- "Repository.xlsx"
CQ_MAX    <- 37.7   # Upper Cq cutoff defining a positive qPCR detection
SURF_MAX  <- 20     # Surface layer (0-20 m) used for host-peak definitions
DEEP_MIN  <- 40     # Deep layer (40-100 m); 30 m is treated as transition zone

# bobyqa with a higher maxfun limit improves convergence stability for binomial
# GLMMs with random intercepts when separation or sparse cells occur.
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# ---- 1. DATA PREPARATION ----------------------------------------------------
bio <- read_excel(REPO_FILE, sheet = "Annual_BIO")

# Compute vertical thermal stratification (0 m minus 40 m) per sampling date
# from Annual_ENV; averaged first in case duplicate casts exist on a date.
env <- read_excel(REPO_FILE, sheet = "Annual_ENV") %>%
  mutate(
    Date      = as_date(Date),
    Depth_num = as.numeric(Depth),
    Temp_val  = as.numeric(Temperature)
  ) %>%
  dplyr::filter(Depth_num %in% c(0, 40), !is.na(Temp_val)) %>%
  group_by(Date, Depth_num) %>%
  summarise(Temp_val = mean(Temp_val, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Depth_num, values_from = Temp_val, names_prefix = "T") %>%
  transmute(Date, dT_0_40 = T0 - T40)

# Restrict to spring campaigns (March-May) and standardize predictor scales:
#   - Depth10: depth in 10 m units so interaction ORs apply per 10 m step
#   - Week: continuous elapsed weeks since each year's first sampling date
#   - DateID: random intercept accounting for repeated depths within a cruise date
#   - LogHost: log10(TotalHost + 1) to handle zeros and right-skewed counts
df <- bio %>%
  transmute(
    Date       = ymd(as.character(Date)),
    Year       = factor(year(Date)),
    Depth      = as.numeric(gsub("m", "", as.character(Depth))),
    Cq         = as.numeric(CqValues),
    Detected   = as.integer(!is.na(Cq) & Cq <= CQ_MAX),
    Infected   = as.numeric(`Lugol counts of infected cells/L`),
    TotalHost  = as.numeric(`TOTAL Leptocylindrus cells/L`),
    Prevalence = as.numeric(`Prevalence of Infection`)
  ) %>%
  dplyr::filter(month(Date) %in% 3:5, !is.na(Date), !is.na(Depth)) %>%
  group_by(Year) %>%
  mutate(Week = as.numeric(Date - min(Date)) / 7) %>%
  ungroup() %>%
  mutate(
    Depth10  = Depth / 10,
    DateID   = factor(Date),
    LogHost  = log10(pmax(TotalHost, 0, na.rm = TRUE) + 1),
    Seen     = as.integer(!is.na(Infected) & Infected > 0),
    Anything = as.integer(Detected == 1 | Seen == 1),
    Layer    = case_when(
      Depth <= SURF_MAX ~ "surface 0-20 m",
      Depth >= DEEP_MIN ~ "deep 40-100 m",
      TRUE              ~ "30 m"
    )
  ) %>%
  left_join(env, by = "Date")

# Identify the initial surface host peak per year to classify sampling periods
# relative to the bloom (-1 to +1 week window around peak host abundance).
peaks <- df %>%
  dplyr::filter(Depth <= SURF_MAX) %>%
  group_by(Year, Date) %>%
  summarise(h = max(TotalHost, na.rm = TRUE), .groups = "drop") %>%
  group_by(Year) %>%
  slice_max(h, n = 1, with_ties = FALSE) %>%
  transmute(Year, Peak = Date)

df <- left_join(df, peaks, by = "Year") %>%
  mutate(Period = case_when(
    Date < Peak - 7  ~ "before host peak",
    Date <= Peak + 7 ~ "at host peak (+-1 wk)",
    TRUE             ~ "after host peak"
  ))

cat(sprintf("Total samples (n) = %d | qPCR positives = %d | Max detected Cq = %.2f\n\n",
            nrow(df), sum(df$Detected, na.rm = TRUE),
            max(df$Cq[df$Detected == 1], na.rm = TRUE)))

# ---- HELPER FUNCTION: LRT & ODDS RATIO --------------------------------------
# Compares nested binomial GLMMs with vs. without the Depth10:Week interaction
# via likelihood ratio test (LRT) and back-transforms the interaction log-odds
# (b) into an odds ratio (OR) with Wald 95% CIs on the response scale.
lrt_int <- function(data, y = "Detected", label = "", year = TRUE) {
  yr_term <- if (year && nlevels(droplevels(data$Year)) > 1) "+ Year" else ""
  
  f0 <- as.formula(paste(y, "~ Depth10 + Week", yr_term, "+ (1|DateID)"))
  f1 <- as.formula(paste(y, "~ Depth10 * Week", yr_term, "+ (1|DateID)"))
  
  m0 <- glmer(f0, data = data, family = binomial, control = ctrl)
  m1 <- glmer(f1, data = data, family = binomial, control = ctrl)
  
  a  <- anova(m0, m1)
  ok <- is.null(m1@optinfo$conv$lme4$messages)
  
  coef_summary <- summary(m1)$coefficients
  b  <- coef_summary["Depth10:Week", "Estimate"]
  se <- coef_summary["Depth10:Week", "Std. Error"]
  
  tibble(
    analysis            = label,
    n                   = nrow(data),
    positives           = sum(data[[y]], na.rm = TRUE),
    chisq               = round(a$Chisq[2], 2),
    p                   = format.pval(a$`Pr(>Chisq)`[2], digits = 3, eps = 0.001),
    OR_per_10m_per_week = round(exp(b), 3),
    CI_low              = ifelse(ok, round(exp(b - 1.96 * se), 3), NA),
    CI_high             = ifelse(ok, round(exp(b + 1.96 * se), 3), NA),
    converged           = ok,
    singular            = isSingular(m1)
  )
}

# ---- Q1. MAIN MODEL: VERTICAL SHIFT OVER SPRING -----------------------------
# Primary inference: does odds of qPCR detection change across depths over time?
cat("=== Q1: Vertical shift in qPCR detection across spring ===\n")
q1 <- lrt_int(df, label = "main: qPCR detection ~ depth x week + year + (1|DateID)")
print(as.data.frame(q1))

# ---- Q2. DECOUPLING FROM HOST ABUNDANCE -------------------------------------
# Tests (1) whether adding LogHost improves fit over the interaction model, and
# (2) whether Depth10:Week remains significant after adjusting for LogHost.
cat("\n=== Q2: Does Depth x Week persist after controlling for LogHost? ===\n")
mh0 <- glmer(Detected ~ Depth10 * Week + Year + (1|DateID), data = df, family = binomial, control = ctrl)
mh1 <- glmer(Detected ~ Depth10 * Week + LogHost + Year + (1|DateID), data = df, family = binomial, control = ctrl)
mh2 <- glmer(Detected ~ Depth10 + Week + LogHost + Year + (1|DateID), data = df, family = binomial, control = ctrl)

cat("\n1. Does adding LogHost improve model fit? (LRT):\n")
print(anova(mh0, mh1))

cat("\n2. Does Depth10:Week remain significant after controlling for LogHost? (LRT):\n")
print(anova(mh2, mh1))

# ---- Q3. SENSITIVITY ANALYSIS: 6 DILUTION-RESCUED 0 m SAMPLES (TABLE S3) ----
# Reclassifies only the six 0 m samples that amplified after
# (2025-05-01 remained negative across all dilutions) as Detected = 1 in a
# separate copy (df_sens) so the primary analysis remains untouched.
cat("\n=== Q3: Sensitivity analysis (6 diluted 0 m positives reclassified) ===\n")
dil_pos_s3 <- tibble::tribble(
  ~Date,        ~Depth,
  "2024-05-01", 0,
  "2024-05-10", 0,
  "2024-05-17", 0,
  "2025-05-08", 0,
  "2025-05-15", 0,
  "2025-05-23", 0
) %>%
  mutate(Date = ymd(Date), dil_pos = 1L)

df_sens <- df %>%
  left_join(dil_pos_s3, by = c("Date", "Depth")) %>%
  mutate(
    Detected_orig = Detected,
    Detected = as.integer(Detected == 1L | (!is.na(dil_pos) & dil_pos == 1L))
  )

cat(sprintf(
  "Sensitivity check | Original positives = %d | Reclassified positives = %d (delta = %+d)\n\n",
  sum(df$Detected, na.rm = TRUE),
  sum(df_sens$Detected, na.rm = TRUE),
  sum(df_sens$Detected, na.rm = TRUE) - sum(df$Detected, na.rm = TRUE)
))

q1_sens <- lrt_int(
  df_sens,
  label = "sensitivity: 6 diluted 0 m samples reclassified as positive"
)
print(as.data.frame(q1_sens))

# Repeat Q2 decoupling LRTs on df_sens to verify robustness to inhibition rescue.
mh0_s <- glmer(Detected ~ Depth10 * Week + Year + (1|DateID), data = df_sens, family = binomial, control = ctrl)
mh1_s <- glmer(Detected ~ Depth10 * Week + LogHost + Year + (1|DateID), data = df_sens, family = binomial, control = ctrl)
mh2_s <- glmer(Detected ~ Depth10 + Week + LogHost + Year + (1|DateID), data = df_sens, family = binomial, control = ctrl)

cat("\nSensitivity Q2 - 1. Does adding LogHost improve model fit? (LRT):\n")
print(anova(mh0_s, mh1_s))

cat("\nSensitivity Q2 - 2. Does Depth10:Week remain significant after controlling for LogHost? (LRT):\n")
print(anova(mh2_s, mh1_s))
