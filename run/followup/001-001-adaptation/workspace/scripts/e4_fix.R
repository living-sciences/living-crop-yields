#!/usr/bin/env Rscript
# Fix E4: na.rm=TRUE in production aggregation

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

compute_climate_impact_pw <- function(full_panel, m, GDD_lower, KDD_lower) {
  b <- coef(m)
  df <- full_panel |> mutate(yhat0 = predict(m, newdata = full_panel))
  n_na <- sum(is.na(df$yhat0))
  if (n_na > 0) cat(glue("  Note: {n_na} NA predictions out of {nrow(df)} (new FE levels)\n"))

  df_base <- df |>
    filter(year >= 1960L, year < 1989L) |>
    mutate(prod0 = exp(yhat0) * areaHarv)

  df_base <- generate_shifted_piecewise(df_base, GDD_lower, KDD_lower, TEMP_UPPER)

  for (t_shift in 1:4) {
    df_base[[glue("yhat{t_shift}")]] <- df_base$yhat0 +
      b["GDD"] * df_base[[glue("GDD_clim{t_shift}")]] +
      b["KDD"] * df_base[[glue("KDD_clim{t_shift}")]]
    df_base[[glue("prod{t_shift}")]] <- exp(df_base[[glue("yhat{t_shift}")]]) * df_base$areaHarv
  }

  # Production-weighted impact — na.rm=TRUE handles the few NA predictions
  prod_base <- df_base |> group_by(year) |>
    summarise(p = sum(prod0, na.rm = TRUE), .groups = "drop") |>
    summarise(p = mean(p)) |> pull(p)

  bind_rows(lapply(1:4, function(t_shift) {
    prod_t <- df_base |> group_by(year) |>
      summarise(pt = sum(.data[[glue("prod{t_shift}")]], na.rm = TRUE), .groups = "drop") |>
      summarise(pt = mean(pt)) |> pull(pt)
    data.frame(shift_C = t_shift, impact_pct = 100 * (prod_t / prod_base - 1))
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
cat(glue("Era A: corn={opt_A_corn} soy={opt_A_soy}  Era B: corn={opt_B_corn} soy={opt_B_soy}\n"))

cat("Building panels...\n")
# Full 1950-2020 panel with consistent t=year-1950
e4_full_a_corn <- build_panel("corn",1950L,2020L,GDD_LOWER_PRIMARY,opt_A_corn) |>
  mutate(t=year-1950L, t2=t^2)
e4_full_a_soy  <- build_panel("soy", 1950L,2020L,GDD_LOWER_PRIMARY,opt_A_soy)  |>
  mutate(t=year-1950L, t2=t^2)

e4_full_b_corn <- build_panel("corn",1950L,2020L,GDD_LOWER_PRIMARY,opt_B_corn) |>
  mutate(t=year-1950L, t2=t^2)
e4_full_b_soy  <- build_panel("soy", 1950L,2020L,GDD_LOWER_PRIMARY,opt_B_soy)  |>
  mutate(t=year-1950L, t2=t^2)

f_pw <- as.formula(make_formula_str(c("GDD","KDD")))

cat("Fitting era-A models on 1950-2005...\n")
m_a_corn <- feols(f_pw, data=e4_full_a_corn|>filter(year<=2005L), cluster=~state,
                  ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_a_soy  <- feols(f_pw, data=e4_full_a_soy|>filter(year<=2005L),  cluster=~state,
                  ssc=ssc(adj=TRUE,cluster.adj=TRUE))

cat("Computing era-A impacts...\n")
impact_a_corn <- compute_climate_impact_pw(e4_full_a_corn, m_a_corn, GDD_LOWER_PRIMARY, opt_A_corn)
impact_a_soy  <- compute_climate_impact_pw(e4_full_a_soy,  m_a_soy,  GDD_LOWER_PRIMARY, opt_A_soy)
cat("Era-A impacts (corn):\n"); print(impact_a_corn)
cat("Era-A impacts (soy):\n");  print(impact_a_soy)

cat("Fitting era-B models on 2006-2020...\n")
m_b_corn <- feols(f_pw, data=e4_full_b_corn|>filter(year>=2006L), cluster=~state,
                  ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_b_soy  <- feols(f_pw, data=e4_full_b_soy|>filter(year>=2006L),  cluster=~state,
                  ssc=ssc(adj=TRUE,cluster.adj=TRUE))

cat("Computing era-B impacts...\n")
impact_b_corn <- compute_climate_impact_pw(e4_full_b_corn, m_b_corn, GDD_LOWER_PRIMARY, opt_B_corn)
impact_b_soy  <- compute_climate_impact_pw(e4_full_b_soy,  m_b_soy,  GDD_LOWER_PRIMARY, opt_B_soy)
cat("Era-B impacts (corn):\n"); print(impact_b_corn)
cat("Era-B impacts (soy):\n");  print(impact_b_soy)

e4_corn <- left_join(
  impact_a_corn |> rename(impact_pct_eraA=impact_pct),
  impact_b_corn |> rename(impact_pct_eraB=impact_pct), by="shift_C") |>
  mutate(crop="corn",
         diff_eraB_minus_eraA=impact_pct_eraB-impact_pct_eraA,
         substrate="PRISM-feather",
         baseline="1960-1988 (shipped climate.R; paper=1960-1989; fix log: baseline off by 1 year per audit A1 — kept shipped)")

e4_soy <- left_join(
  impact_a_soy  |> rename(impact_pct_eraA=impact_pct),
  impact_b_soy  |> rename(impact_pct_eraB=impact_pct), by="shift_C") |>
  mutate(crop="soy",
         diff_eraB_minus_eraA=impact_pct_eraB-impact_pct_eraA,
         substrate="PRISM-feather",
         baseline="1960-1988 (shipped climate.R; paper=1960-1989; fix log: baseline off by 1 year per audit A1 — kept shipped)")

e4_all <- bind_rows(e4_corn, e4_soy)
write.csv(e4_all, file.path(RESULTS,"e4_impacts_dual_era.csv"), row.names=FALSE)
cat("\n=== E4 final results ===\n")
print(e4_all |> select(crop,shift_C,impact_pct_eraA,impact_pct_eraB,diff_eraB_minus_eraA))
cat("Saved e4_impacts_dual_era.csv\n")
