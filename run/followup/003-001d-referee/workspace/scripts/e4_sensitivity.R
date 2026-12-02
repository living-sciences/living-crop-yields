#!/usr/bin/env Rscript
# E4 sensitivity analysis — referee corrective study 003-001d-referee
# Computes published cells + sensitivity variants (a), (b), (c) per instruction.
# Uses study production weights: exp(yhat0)*areaHarv from era-A model.

.libPaths(c("~/R/library", .libPaths()))
suppressMessages({
  library(arrow); library(dplyr); library(fixest); library(glue)
})

DATA_PATH <- "/workspace/eval/followup_staging/shared-data/data/hogan-schlenker-dataverse-XRMDBW"
RESULTS   <- "/workspace/eval/followup/003-001d-referee/results"
dir.create(RESULTS, showWarnings=FALSE, recursive=TRUE)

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
    summarise(across(all_of(non_grp), sum), .groups="drop") |>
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

compute_impact <- function(df_base, bG, bK, kl_proj, gl_proj=0) {
  df <- generate_shifted_piecewise(df_base, gl_proj, kl_proj, TEMP_UPPER)
  base_prod <- df |> group_by(year) |> summarise(p=sum(prod0, na.rm=TRUE), .groups="drop") |>
    summarise(p=mean(p)) |> pull(p)
  lapply(1:4, function(t_shift) {
    gdd_col <- glue("GDD_clim{t_shift}"); kdd_col <- glue("KDD_clim{t_shift}")
    df_t <- df |> mutate(shift_val = bG * .data[[gdd_col]] + bK * .data[[kdd_col]],
                          prod_t = prod0 * exp(shift_val))
    prod_t <- df_t |> group_by(year) |> summarise(pt=sum(prod_t, na.rm=TRUE), .groups="drop") |>
      summarise(pt=mean(pt)) |> pull(pt)
    data.frame(shift_C=t_shift, impact_pct=100*(prod_t/base_prod - 1))
  }) |> bind_rows()
}

make_formula_str <- function(vars_T)
  glue("log_yield ~ {paste(vars_T, collapse=' + ')} + prec + prec2 | fips + state[t] + state[t2]")

build_panel <- function(crop, year_min, year_max, GDD_lower, KDD_lower) {
  w <- load_weather(crop, year_min, year_max)
  y <- load_yields(crop, year_min, year_max)
  inner_join(y, w, by=c("fips","year")) |>
    mutate(log_yield=log(yield), state=floor(fips/1000),
           t=year-year_min, t2=t^2) |>
    make_piecewise(GDD_lower, KDD_lower)
}

# Thresholds from e1_coefficients.csv (era-A: 29 corn/30 soy, era-B: 30 corn/30 soy)
opt_A_corn <- 29L; opt_A_soy <- 30L
opt_B_corn <- 30L; opt_B_soy <- 30L

cat("Building panels...\n")
e4_a_corn <- build_panel("corn",1950L,2005L,GDD_LOWER_PRIMARY,opt_A_corn) |> mutate(t=year-1950L,t2=t^2)
e4_a_soy  <- build_panel("soy", 1950L,2005L,GDD_LOWER_PRIMARY,opt_A_soy)  |> mutate(t=year-1950L,t2=t^2)

cat("Fitting era-A models...\n")
f_pw <- as.formula(make_formula_str(c("GDD","KDD")))
m_a_corn <- feols(f_pw, data=e4_a_corn, cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_a_soy  <- feols(f_pw, data=e4_a_soy,  cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
b_a_corn <- coef(m_a_corn); b_a_soy <- coef(m_a_soy)
cat(glue("era-A corn: GDD={signif(b_a_corn['GDD'],6)} KDD={signif(b_a_corn['KDD'],6)}\n"))
cat(glue("era-A soy:  GDD={signif(b_a_soy['GDD'],6)}  KDD={signif(b_a_soy['KDD'],6)}\n"))

# Build era-B models for per-era coefficients
cat("Building era-B panels...\n")
e4_b_corn <- build_panel("corn",2006L,2020L,GDD_LOWER_PRIMARY,opt_B_corn) |> mutate(t=year-1950L,t2=t^2)
e4_b_soy  <- build_panel("soy", 2006L,2020L,GDD_LOWER_PRIMARY,opt_B_soy)  |> mutate(t=year-1950L,t2=t^2)
cat("Fitting era-B models...\n")
m_b_corn <- feols(f_pw, data=e4_b_corn, cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_b_soy  <- feols(f_pw, data=e4_b_soy,  cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
b_b_corn <- coef(m_b_corn); b_b_soy <- coef(m_b_soy)
cat(glue("era-B corn: GDD={signif(b_b_corn['GDD'],6)} KDD={signif(b_b_corn['KDD'],6)}\n"))
cat(glue("era-B soy:  GDD={signif(b_b_soy['GDD'],6)}  KDD={signif(b_b_soy['KDD'],6)}\n"))

# 1960-1988 baseline with era-A production weights (exp(yhat0)*areaHarv)
cat("Building 1960-1988 baseline with production weights...\n")
df_base_corn <- e4_a_corn |> filter(year >= 1960L, year <= 1988L) |>
  mutate(yhat0 = predict(m_a_corn, newdata = e4_a_corn |> filter(year>=1960L, year<=1988L)),
         prod0 = exp(yhat0) * areaHarv)
df_base_soy <- e4_a_soy |> filter(year >= 1960L, year <= 1988L) |>
  mutate(yhat0 = predict(m_a_soy, newdata = e4_a_soy |> filter(year>=1960L, year<=1988L)),
         prod0 = exp(yhat0) * areaHarv)
cat(glue("Baseline rows: corn={nrow(df_base_corn)} (NAs={sum(is.na(df_base_corn$yhat0))}), soy={nrow(df_base_soy)} (NAs={sum(is.na(df_base_soy$yhat0))})\n"))

# --- Pooled interaction model coefficients from e1_coefficients.csv ---
# (These are the "preferred inference object" per the page)
# Corn: at era-A threshold 29
bPool_corn_A <- c(GDD=0.000206926335514043, KDD=-0.00670415581328102)   # era-A from pooled
bPool_corn_B <- c(GDD=0.000206926335514043 + 1.61079170249656e-05,
                  KDD=-0.00670415581328102 + 0.000180480040566906)       # era-B from pooled
# Soy: at era-A threshold 30
bPool_soy_A  <- c(GDD=0.000275000776658458, KDD=-0.00618192603901276)   # era-A from pooled
bPool_soy_B  <- c(GDD=0.000275000776658458 + 1.08630814336983e-05,
                  KDD=-0.00618192603901276 + 0.000132336345027263)       # era-B from pooled
cat(glue("Pooled era-B corn: GDD={signif(bPool_corn_B['GDD'],6)} KDD={signif(bPool_corn_B['KDD'],6)}\n"))
cat(glue("Pooled era-B soy:  GDD={signif(bPool_soy_B['GDD'],6)}  KDD={signif(bPool_soy_B['KDD'],6)}\n"))

# --- Compute all scenarios ---
cat("\n=== Computing impacts ===\n")

# Published: era-A per-era coefs at era-A threshold (29 corn, 30 soy) — validation
pub_A_corn <- compute_impact(df_base_corn, b_a_corn["GDD"], b_a_corn["KDD"], opt_A_corn) |>
  mutate(scenario="published_eraA", crop="corn", source="per-era coefs, era-A threshold 29")
pub_A_soy  <- compute_impact(df_base_soy,  b_a_soy["GDD"],  b_a_soy["KDD"],  opt_A_soy) |>
  mutate(scenario="published_eraA", crop="soy",  source="per-era coefs, era-A threshold 30")

# Published: era-B per-era coefs at era-B threshold (30 corn, 30 soy) — validation
pub_B_corn <- compute_impact(df_base_corn, b_b_corn["GDD"], b_b_corn["KDD"], opt_B_corn) |>
  mutate(scenario="published_eraB", crop="corn", source="per-era coefs, era-B threshold 30")
pub_B_soy  <- compute_impact(df_base_soy,  b_b_soy["GDD"],  b_b_soy["KDD"],  opt_B_soy) |>
  mutate(scenario="published_eraB", crop="soy",  source="per-era coefs, era-B threshold 30")

# (a) Both eras from pooled interaction model at era-A thresholds
sens_a_corn_A <- compute_impact(df_base_corn, bPool_corn_A["GDD"], bPool_corn_A["KDD"], opt_A_corn) |>
  mutate(scenario="(a)_pooled_eraA", crop="corn", source="pooled model main effects, threshold 29")
sens_a_corn_B <- compute_impact(df_base_corn, bPool_corn_B["GDD"], bPool_corn_B["KDD"], opt_A_corn) |>
  mutate(scenario="(a)_pooled_eraB", crop="corn", source="pooled model era-B total, threshold 29")
sens_a_soy_A  <- compute_impact(df_base_soy,  bPool_soy_A["GDD"],  bPool_soy_A["KDD"],  opt_A_soy) |>
  mutate(scenario="(a)_pooled_eraA", crop="soy",  source="pooled model main effects, threshold 30")
sens_a_soy_B  <- compute_impact(df_base_soy,  bPool_soy_B["GDD"],  bPool_soy_B["KDD"],  opt_A_soy) |>
  mutate(scenario="(a)_pooled_eraB", crop="soy",  source="pooled model era-B total, threshold 30")

# (b) Era-B per-era coefficients with era-A's GDD (cancellation probe)
bB_gA_corn <- c(GDD=unname(b_a_corn["GDD"]), KDD=unname(b_b_corn["KDD"]))
bB_gA_soy  <- c(GDD=unname(b_a_soy["GDD"]),  KDD=unname(b_b_soy["KDD"]))
sens_b_corn <- compute_impact(df_base_corn, bB_gA_corn["GDD"], bB_gA_corn["KDD"], opt_B_corn) |>
  mutate(scenario="(b)_eraB_KDD_eraA_GDD", crop="corn",
         source="era-B KDD (-0.006326) + era-A GDD (0.000265), threshold 30")
sens_b_soy  <- compute_impact(df_base_soy,  bB_gA_soy["GDD"],  bB_gA_soy["KDD"],  opt_B_soy) |>
  mutate(scenario="(b)_eraB_KDD_eraA_GDD", crop="soy",
         source="era-B KDD (-0.006341) + era-A GDD (0.000277), threshold 30")

# (c) Era-B at threshold 29 vs 30 (threshold lever)
sens_c_corn_29 <- compute_impact(df_base_corn, b_b_corn["GDD"], b_b_corn["KDD"], 29L) |>
  mutate(scenario="(c)_eraB_thr29", crop="corn",
         source="era-B coefs applied at threshold 29 (vs era-B native threshold 30)")
# Soy era-A and era-B both at threshold 30, so threshold lever = threshold 29 (counterfactual)
sens_c_soy_29  <- compute_impact(df_base_soy,  b_b_soy["GDD"],  b_b_soy["KDD"],  29L) |>
  mutate(scenario="(c)_eraB_thr29", crop="soy",
         source="era-B coefs applied at threshold 29 (vs era-B native threshold 30)")

# --- Compile full sensitivity table ---
all_scenarios <- bind_rows(
  pub_A_corn, pub_A_soy,
  pub_B_corn, pub_B_soy,
  sens_a_corn_A, sens_a_corn_B,
  sens_a_soy_A,  sens_a_soy_B,
  sens_b_corn,   sens_b_soy,
  sens_c_corn_29, sens_c_soy_29
)

# Print results
cat("\n=== E4 SENSITIVITY RESULTS ===\n")
cat("\nPublished validation:\n")
pub_df <- all_scenarios |> filter(grepl("^published",scenario)) |>
  select(crop,scenario,shift_C,impact_pct) |> arrange(crop,scenario,shift_C)
print(as.data.frame(pub_df))
cat("\nComparison vs prior CSVs:\n")
prior_pct <- c(-6.47,-15.15,-25.44,-36.53,-7.25,-15.99,-25.83,-36.20,
               -5.00,-12.00,-20.53,-29.96,-4.10,-10.38,-18.42,-27.59)
pa <- all_scenarios[all_scenarios$scenario=="published_eraA",]
pb <- all_scenarios[all_scenarios$scenario=="published_eraB",]
pa$era <- "A"; pb$era <- "B"
val <- rbind(pa[,c("crop","era","shift_C","impact_pct")],
             pb[,c("crop","era","shift_C","impact_pct")])
val <- val[order(val$crop, val$era, val$shift_C),]
val$prior_pct <- prior_pct
val$diff <- round(val$impact_pct - val$prior_pct, 3)
write.csv(val, file.path(RESULTS,"_validation_check.csv"), row.names=FALSE)
message("Validation diff (new - prior CSV) max abs: ", max(abs(val$diff)))

cat("\nSensitivity variants:\n")
sens_df <- all_scenarios |> filter(!grepl("^published",scenario)) |>
  select(crop,scenario,shift_C,impact_pct) |> arrange(crop,scenario,shift_C)
print(as.data.frame(sens_df))

# --- Save ---
write.csv(all_scenarios |> select(scenario,source,crop,shift_C,impact_pct),
          file.path(RESULTS,"e4_impacts_sensitivity.csv"), row.names=FALSE)
cat(glue("\nSaved to {file.path(RESULTS,'e4_impacts_sensitivity.csv')}\n"))
cat("Weight type: exp(yhat0)*areaHarv where yhat0 from era-A fixest FE model (1950-2005)\n")
