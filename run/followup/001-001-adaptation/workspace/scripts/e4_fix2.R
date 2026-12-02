#!/usr/bin/env Rscript
# E4 fix 2: Both eras use era-A baseline (yhat0 from era-A in-sample model),
# but era-B applies its own temperature coefficients for the warming shift.
# This correctly answers: "what warming impact would result from era-B sensitivity
# applied to the same 1960-1988 baseline?"

.libPaths(c("~/R/library", .libPaths()))
suppressMessages({
  library(arrow); library(dplyr); library(fixest); library(glue); library(jsonlite)
})

DATA_PATH <- "/workspace/eval/followup_staging/shared-data/data/hogan-schlenker-dataverse-XRMDBW"
RESULTS   <- "/workspace/eval/followup/001-001-adaptation/results"

MONTHS_MIN <- 3L; MONTHS_MAX <- 8L
GDD_LOWER_PRIMARY <- 0L; TEMP_UPPER <- 36L; TEMP_LOWER <- -3L

load_weather <- function(crop, year_min, year_max) {
  pth <- file.path(DATA_PATH, "prism", glue("weather_{crop}.feather"))
  w <- read_ipc_file(pth) |>
    select(fips, year, month, contains("dday"), contains("time"), prec) |>
    filter(year >= year_min, year <= year_max,
           month >= MONTHS_MIN, month <= MONTHS_MAX) |>
    select(-month)
  non_grp <- setdiff(names(w), c("fips","year"))
  w |> group_by(fips, year) |>
    summarise(across(all_of(non_grp), sum), .groups = "drop") |>
    mutate(prec2 = prec^2)
}

load_yields <- function(crop, year_min, year_max)
  read_ipc_file(file.path(DATA_PATH, "yields", "yieldData.feather")) |>
    filter(crop == !!crop, year >= year_min, year <= year_max)

make_piecewise <- function(df, GDD_lower, KDD_lower) {
  d <- function(x) sym(gsub("-", "Minus", glue("dday{x}C")))
  df |> mutate(KDD = !!d(KDD_lower) - !!d(TEMP_UPPER),
               GDD = !!d(GDD_lower) - !!d(KDD_lower))
}

make_bins <- function(df) {
  for (t in seq(TEMP_LOWER, TEMP_UPPER - 3, 3)) {
    lb <- gsub("-","Minus",t); ub <- gsub("-","Minus",t+3)
    df[[glue("bin_{lb}_{ub}")]] <- df[[glue("time{lb}C")]] - df[[glue("time{ub}C")]]
  }
  df[[glue("bin_{TEMP_UPPER}_Inf")]] <- df[[glue("time{TEMP_UPPER}C")]]; df
}

make_cheby <- function(df) {
  tl <- TEMP_LOWER; tu <- TEMP_UPPER
  C <- matrix(nrow=tu-tl, ncol=8)
  for (t in seq(tl,tu-1)) {
    ind <- t-tl+1; C[ind,1] <- (t+0.5-tl)/(tu-tl)*2-1
    C[ind,2] <- 2*C[ind,1]^2-1
    for (c_ in 3:8) C[ind,c_] <- 2*C[ind,1]*C[ind,c_-1]-C[ind,c_-2]
  }
  for (p in 1:8) {
    nm <- glue("cheby{p}")
    df[[nm]] <- df[[glue("time{tu}C")]] * C[tu-1-tl+1,p]
    for (t in seq(tl,tu-2)) {
      lb <- gsub("-","Minus",t); ub <- gsub("-","Minus",t+1); ind <- t-tl+1
      df[[nm]] <- df[[nm]] + (df[[glue("time{lb}C")]]-df[[glue("time{ub}C")]])*C[ind,p]
    }
  }
  df
}

build_panel <- function(crop, year_min, year_max, GDD_lower, KDD_lower) {
  w <- load_weather(crop, year_min, year_max)
  y <- load_yields(crop, year_min, year_max)
  inner_join(y, w, by=c("fips","year")) |>
    mutate(log_yield=log(yield), state=floor(fips/1000),
           t=year-year_min, t2=t^2) |>
    make_piecewise(GDD_lower, KDD_lower) |>
    make_bins() |>
    make_cheby()
}

make_formula_str <- function(vars_T)
  glue("log_yield ~ {paste(vars_T, collapse=' + ')} + prec + prec2 | fips + state[t] + state[t2]")

generate_shifted_piecewise <- function(df, GDD_lower, KDD_lower, temp_upper) {
  for (t in 1:4) {
    kl <- KDD_lower; gl <- GDD_lower; tu <- temp_upper
    kl_t <- max(kl-t, -4L); tu_t <- max(tu-t, -4L); gl_t <- max(gl-t, -4L)
    kl_nm  <- gsub("-","Minus",kl_t); tu_nm  <- gsub("-","Minus",tu_t); gl_nm  <- gsub("-","Minus",gl_t)
    kl_nm0 <- gsub("-","Minus",kl);   tu_nm0 <- gsub("-","Minus",tu);   gl_nm0 <- gsub("-","Minus",gl)
    df[[glue("KDD_clim{t}")]] <-
      (df[[glue("dday{kl_nm}C")]]-df[[glue("dday{tu_nm}C")]]) -
      (df[[glue("dday{kl_nm0}C")]]-df[[glue("dday{tu_nm0}C")]])
    df[[glue("GDD_clim{t}")]] <-
      (df[[glue("dday{gl_nm}C")]]-df[[glue("dday{kl_nm}C")]]) -
      (df[[glue("dday{gl_nm0}C")]]-df[[glue("dday{kl_nm0}C")]])
  }
  df
}

compute_impact_from_coefficients <- function(df_base_in, b_coefs, era_GDD_lower, era_KDD_lower) {
  # df_base_in: 1960-1988 slice with yhat0, prod0, areaHarv, plus dday columns
  # b_coefs: named vector with "GDD" and "KDD" from the era's regression
  # Rebuilds KDD/GDD cols using era-specific thresholds, generates shifted vars,
  # applies warming shift using era-specific coefficients.

  # Rebuild GDD/KDD at era thresholds (dday cols are in df)
  df <- make_piecewise(df_base_in, era_GDD_lower, era_KDD_lower)
  df <- generate_shifted_piecewise(df, era_GDD_lower, era_KDD_lower, TEMP_UPPER)

  for (t_shift in 1:4) {
    df[[glue("yhat{t_shift}")]] <- df$yhat0 +
      b_coefs["GDD"] * df[[glue("GDD_clim{t_shift}")]] +
      b_coefs["KDD"] * df[[glue("KDD_clim{t_shift}")]]
    df[[glue("prod{t_shift}")]] <- exp(df[[glue("yhat{t_shift}")]]) * df$areaHarv
  }

  prod_base <- df |> group_by(year) |>
    summarise(p=sum(prod0, na.rm=TRUE), .groups="drop") |>
    summarise(p=mean(p)) |> pull(p)

  bind_rows(lapply(1:4, function(t_shift) {
    prod_t <- df |> group_by(year) |>
      summarise(pt=sum(.data[[glue("prod{t_shift}")]], na.rm=TRUE), .groups="drop") |>
      summarise(pt=mean(pt)) |> pull(pt)
    data.frame(shift_C=t_shift, impact_pct=100*(prod_t/prod_base-1))
  }))
}

# Load grid search
grid_all <- read.csv(file.path(RESULTS, "e1_grid_search.csv"))
get_opt <- function(era, crop) {
  sub <- grid_all |> dplyr::filter(era==!!era, crop==!!crop, GDD_lower==0)
  sub$KDD_lower[which.max(sub$logLik)]
}
opt_A_corn <- get_opt("A","corn"); opt_A_soy <- get_opt("A","soy")
opt_B_corn <- get_opt("B","corn"); opt_B_soy <- get_opt("B","soy")
cat(glue("Optimal thresholds: era-A corn={opt_A_corn} soy={opt_A_soy}  era-B corn={opt_B_corn} soy={opt_B_soy}\n"))

# Build era-A panel (1950-2005) with t=year-1950
cat("Building era-A panels...\n")
e4_a_corn <- build_panel("corn",1950L,2005L,GDD_LOWER_PRIMARY,opt_A_corn) |> mutate(t=year-1950L,t2=t^2)
e4_a_soy  <- build_panel("soy", 1950L,2005L,GDD_LOWER_PRIMARY,opt_A_soy)  |> mutate(t=year-1950L,t2=t^2)

# Build era-B panel (2006-2020) — for regression only, not for baseline
cat("Building era-B panels...\n")
e4_b_corn <- build_panel("corn",2006L,2020L,GDD_LOWER_PRIMARY,opt_B_corn) |> mutate(t=year-1950L,t2=t^2)
e4_b_soy  <- build_panel("soy", 2006L,2020L,GDD_LOWER_PRIMARY,opt_B_soy)  |> mutate(t=year-1950L,t2=t^2)

f_pw <- as.formula(make_formula_str(c("GDD","KDD")))

# Fit era-A model (in-sample prediction on 1960-1988 is clean)
cat("Fitting era-A models...\n")
m_a_corn <- feols(f_pw, data=e4_a_corn, cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_a_soy  <- feols(f_pw, data=e4_a_soy,  cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
b_a_corn <- coef(m_a_corn); b_a_soy <- coef(m_a_soy)
cat(glue("Era-A corn: GDD={round(b_a_corn['GDD'],6)} KDD={round(b_a_corn['KDD'],6)}\n"))
cat(glue("Era-A soy:  GDD={round(b_a_soy['GDD'],6)}  KDD={round(b_a_soy['KDD'],6)}\n"))

# Fit era-B model
cat("Fitting era-B models...\n")
m_b_corn <- feols(f_pw, data=e4_b_corn, cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_b_soy  <- feols(f_pw, data=e4_b_soy,  cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
b_b_corn <- coef(m_b_corn); b_b_soy <- coef(m_b_soy)
cat(glue("Era-B corn: GDD={round(b_b_corn['GDD'],6)} KDD={round(b_b_corn['KDD'],6)}\n"))
cat(glue("Era-B soy:  GDD={round(b_b_soy['GDD'],6)}  KDD={round(b_b_soy['KDD'],6)}\n"))

# Build baseline using era-A model (in-sample, 1960-1988)
# baseline for corn
df_base_corn <- e4_a_corn |>
  filter(year >= 1960L, year < 1989L) |>
  mutate(yhat0 = predict(m_a_corn, newdata = e4_a_corn |> filter(year>=1960L, year<1989L)),
         prod0 = exp(yhat0) * areaHarv)
df_base_soy <- e4_a_soy |>
  filter(year >= 1960L, year < 1989L) |>
  mutate(yhat0 = predict(m_a_soy, newdata = e4_a_soy |> filter(year>=1960L, year<1989L)),
         prod0 = exp(yhat0) * areaHarv)

n_na_corn <- sum(is.na(df_base_corn$yhat0))
n_na_soy  <- sum(is.na(df_base_soy$yhat0))
cat(glue("Baseline predictions: corn NAs={n_na_corn}/{nrow(df_base_corn)}, soy NAs={n_na_soy}/{nrow(df_base_soy)}\n"))

# Era-A impacts (use era-A coefficients on era-A baseline)
cat("Computing era-A impacts...\n")
impact_a_corn <- compute_impact_from_coefficients(df_base_corn, b_a_corn, GDD_LOWER_PRIMARY, opt_A_corn)
impact_a_soy  <- compute_impact_from_coefficients(df_base_soy,  b_a_soy,  GDD_LOWER_PRIMARY, opt_A_soy)
cat("Era-A corn:\n"); print(impact_a_corn)
cat("Era-A soy:\n");  print(impact_a_soy)

# Era-B impacts (use era-B coefficients on era-A baseline — same 1960-1988 distribution)
cat("Computing era-B impacts...\n")
impact_b_corn <- compute_impact_from_coefficients(df_base_corn, b_b_corn, GDD_LOWER_PRIMARY, opt_B_corn)
impact_b_soy  <- compute_impact_from_coefficients(df_base_soy,  b_b_soy,  GDD_LOWER_PRIMARY, opt_B_soy)
cat("Era-B corn:\n"); print(impact_b_corn)
cat("Era-B soy:\n");  print(impact_b_soy)

# Combine
e4_corn <- left_join(
  impact_a_corn |> rename(impact_pct_eraA=impact_pct),
  impact_b_corn |> rename(impact_pct_eraB=impact_pct), by="shift_C") |>
  mutate(crop="corn", diff_eraB_minus_eraA=impact_pct_eraB-impact_pct_eraA,
         substrate="PRISM-feather",
         baseline_note="1960-1988 (shipped climate.R; paper=1960-1989; audit A1 noted but not corrected); era-A model for yhat0; era-B coefficients applied counterfactually to same baseline")

e4_soy <- left_join(
  impact_a_soy  |> rename(impact_pct_eraA=impact_pct),
  impact_b_soy  |> rename(impact_pct_eraB=impact_pct), by="shift_C") |>
  mutate(crop="soy", diff_eraB_minus_eraA=impact_pct_eraB-impact_pct_eraA,
         substrate="PRISM-feather",
         baseline_note="1960-1988 (shipped climate.R; paper=1960-1989; audit A1 noted but not corrected); era-A model for yhat0; era-B coefficients applied counterfactually to same baseline")

e4_all <- bind_rows(e4_corn, e4_soy)
write.csv(e4_all, file.path(RESULTS,"e4_impacts_dual_era.csv"), row.names=FALSE)

cat("\n=== E4 final results ===\n")
print(e4_all |> select(crop,shift_C,impact_pct_eraA,impact_pct_eraB,diff_eraB_minus_eraA))
cat(glue("\nE4 saved to {file.path(RESULTS,'e4_impacts_dual_era.csv')}\n"))
cat("\nNote: diff_eraB_minus_eraA positive = less damage (attenuation) in era-B; negative = more damage\n")
