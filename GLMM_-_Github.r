###############################################################################
# Miracula nipponica - Vertical Distribution & Decoupling (Q1 & Q2)
# Adapted for Repository.xlsx (sheets: Annual_BIO and Annual_ENV)
###############################################################################

library(readxl)
library(dplyr)
library(tidyr)
library(lubridate)
library(lme4)

# ---- 0. CONFIGURATION & THRESHOLDS ------------------------------------------
# Place Repository.xlsx in the working directory or update the relative path below
REPO_FILE <- "Repository.xlsx"
CQ_MAX    <- 37.7   # Upper Cq threshold for positive qPCR detection
SURF_MAX  <- 20     # Surface layer: 0-20 m
DEEP_MIN  <- 40     # Deep layer: 40-100 m (30 m = transition zone)

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# ---- 1. DATA PREPARATION ----------------------------------------------------
bio <- read_excel(REPO_FILE, sheet = "Annual_BIO")

# Optional: 0 m and 40 m temperature from Annual_ENV for stratification checks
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

# Initial peak date of host abundance in surface waters (0-20 m) per year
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
cat("=== Q1: Vertical shift in qPCR detection across spring ===\n")
q1 <- lrt_int(df, label = "main: qPCR detection ~ depth x week + year + (1|DateID)")
print(as.data.frame(q1))

# ---- Q2. DECOUPLING FROM HOST ABUNDANCE -------------------------------------
cat("\n=== Q2: Does Depth x Week persist after controlling for LogHost? ===\n")
mh0 <- glmer(Detected ~ Depth10 * Week + Year + (1|DateID), data = df, family = binomial, control = ctrl)
mh1 <- glmer(Detected ~ Depth10 * Week + LogHost + Year + (1|DateID), data = df, family = binomial, control = ctrl)
mh2 <- glmer(Detected ~ Depth10 + Week + LogHost + Year + (1|DateID), data = df, family = binomial, control = ctrl)

cat("\n1. Does adding LogHost improve model fit? (LRT):\n")
print(anova(mh0, mh1))

cat("\n2. Does Depth10:Week remain significant after controlling for LogHost? (LRT):\n")
print(anova(mh2, mh1))