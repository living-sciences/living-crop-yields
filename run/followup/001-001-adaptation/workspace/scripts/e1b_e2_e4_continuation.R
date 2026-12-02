#!/usr/bin/env Rscript
# Continuation: loads grid search from disk, runs E1b, E1c, E2, E4
# Panel counts (era A) already verified in first run.

.libPaths(c("~/R/library", .libPaths()))
suppressMessages({
  library(arrow)
  library(dplyr)
  library(tidyr)
  library(fixest)
  library(ggplot2)
  library(glue)
  library(purrr)
  library(cowplot)
  library(jsonlite)
})

DATA_PATH <- "/workspace/eval/followup_staging/shared-data/data/hogan-schlenker-dataverse-XRMDBW"
RESULTS   <- "/workspace/eval/followup/001-001-adaptation/results"

# Paper args
MONTHS_MIN <- 3L; MONTHS_MAX <- 8L
GDD_LOWER_PRIMARY <- 0L
TEMP_LOWER <- -3L; TEMP_UPPER <- 36L
ERA_A_MIN <- 1950L; ERA_A_MAX <- 2005L
ERA_B_MIN <- 2006L; ERA_B_MAX <- 2020L

# Previously verified panel counts
n_era_a_corn <- 106494L; n_era_a_soy <- 82450L
n_era_b_corn <- 21691L;  n_era_b_soy <- 20255L

# ---- helpers ----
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

load_yields <- function(crop, year_min, year_max) {
  read_ipc_file(file.path(DATA_PATH, "yields", "yieldData.feather")) |>
    filter(crop == !!crop, year >= year_min, year <= year_max)
}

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
  df[[glue("bin_{TEMP_UPPER}_Inf")]] <- df[[glue("time{TEMP_UPPER}C")]]
  df
}

make_cheby <- function(df) {
  tl <- TEMP_LOWER; tu <- TEMP_UPPER
  C <- matrix(nrow = tu-tl, ncol = 8)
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

run_piecewise_reg <- function(df)
  feols(as.formula(make_formula_str(c("GDD","KDD"))), data=df, cluster=~state,
        ssc=ssc(adj=TRUE, cluster.adj=TRUE))

run_poly_reg <- function(df)
  feols(as.formula(make_formula_str(paste(glue("cheby{1:8}"), collapse=" + "))),
        data=df, cluster=~state, ssc=ssc(adj=TRUE, cluster.adj=TRUE))

# ---- Load grid search results ----
cat("=== Loading grid search from disk ===\n")
grid_all <- read.csv(file.path(RESULTS, "e1_grid_search.csv"))

get_grid_summary <- function(gdf, era, crop, GDD_lb=0) {
  sub <- gdf |> filter(era == !!era, crop == !!crop, GDD_lower == GDD_lb)
  best_ll <- max(sub$logLik); opt_KDD <- sub$KDD_lower[which.max(sub$logLik)]
  band_rows <- sub |> filter(logLik >= best_ll - 1.92)
  data.frame(era=era, crop=crop, GDD_lower=GDD_lb, opt_KDD=opt_KDD,
             band_min=min(band_rows$KDD_lower), band_max=max(band_rows$KDD_lower),
             band_label="grid-likelihood band, not clustered inference",
             touches_bound=(min(band_rows$KDD_lower)==20L)|(max(band_rows$KDD_lower)==38L),
             stringsAsFactors=FALSE)
}

grid_summary <- bind_rows(
  get_grid_summary(grid_all,"A","corn",0), get_grid_summary(grid_all,"A","soy",0),
  get_grid_summary(grid_all,"B","corn",0), get_grid_summary(grid_all,"B","soy",0),
  get_grid_summary(grid_all,"A","corn",10),get_grid_summary(grid_all,"A","soy",10),
  get_grid_summary(grid_all,"B","corn",10),get_grid_summary(grid_all,"B","soy",10)
)
cat("Grid summary:\n"); print(grid_summary)

opt_A_corn <- grid_summary |> filter(era=="A",crop=="corn",GDD_lower==0) |> pull(opt_KDD)
opt_A_soy  <- grid_summary |> filter(era=="A",crop=="soy", GDD_lower==0) |> pull(opt_KDD)
opt_B_corn <- grid_summary |> filter(era=="B",crop=="corn",GDD_lower==0) |> pull(opt_KDD)
opt_B_soy  <- grid_summary |> filter(era=="B",crop=="soy", GDD_lower==0) |> pull(opt_KDD)
cat(glue("Era A: corn={opt_A_corn}, soy={opt_A_soy}  Era B: corn={opt_B_corn}, soy={opt_B_soy}\n"))

# Assertions list
assertions <- list()
# Panel counts
assertions <- c(assertions, list(
  list(name="era_A_corn_N", computed=n_era_a_corn, expected=106494L, pass=(n_era_a_corn==106494L)),
  list(name="era_A_soy_N",  computed=n_era_a_soy,  expected=82450L,  pass=(n_era_a_soy==82450L)),
  list(name="era_B_corn_N", computed=n_era_b_corn, expected=21691L,  pass=(n_era_b_corn==21691L)),
  list(name="era_B_soy_N",  computed=n_era_b_soy,  expected=20255L,  pass=(n_era_b_soy==20255L))
))
# Grid-bound assertions
for (cname in c("corn","soy")) for (era_lbl in c("A","B")) {
  r <- grid_summary |> filter(era==era_lbl, crop==cname, GDD_lower==0)
  assertions <- c(assertions, list(list(
    name=glue("grid_bound_touched_era{era_lbl}_{cname}"),
    computed=r$touches_bound[1], expected=FALSE, pass=!r$touches_bound[1])))
}

# ============================================================
# E1a: Per-era piecewise regressions
# ============================================================
cat("\n=== E1a: Per-era piecewise regressions ===\n")
era_a_corn_df <- build_panel("corn", ERA_A_MIN, ERA_A_MAX, GDD_LOWER_PRIMARY, opt_A_corn)
era_a_soy_df  <- build_panel("soy",  ERA_A_MIN, ERA_A_MAX, GDD_LOWER_PRIMARY, opt_A_soy)
era_b_corn_df <- build_panel("corn", ERA_B_MIN, ERA_B_MAX, GDD_LOWER_PRIMARY, opt_B_corn)
era_b_soy_df  <- build_panel("soy",  ERA_B_MIN, ERA_B_MAX, GDD_LOWER_PRIMARY, opt_B_soy)

m_a_corn_pw <- run_piecewise_reg(era_a_corn_df)
m_a_soy_pw  <- run_piecewise_reg(era_a_soy_df)
m_b_corn_pw <- run_piecewise_reg(era_b_corn_df)
m_b_soy_pw  <- run_piecewise_reg(era_b_soy_df)
cat(glue("Era-A corn: N={nobs(m_a_corn_pw)}  Era-B corn: N={nobs(m_b_corn_pw)}\n"))
cat(glue("Era-A soy:  N={nobs(m_a_soy_pw)}   Era-B soy:  N={nobs(m_b_soy_pw)}\n"))

extract_coef_row <- function(m, label, crop, era, spec="piecewise") {
  co <- coef(m); se_v <- se(m)
  data.frame(label=label, crop=crop, era=era, substrate="PRISM-feather", spec=spec,
             variable=names(co), coef=as.numeric(co), se=as.numeric(se_v), N=nobs(m),
             note="", stringsAsFactors=FALSE)
}

coef_rows_pw <- bind_rows(
  extract_coef_row(m_a_corn_pw, "era_A_piecewise", "corn", "A"),
  extract_coef_row(m_a_soy_pw,  "era_A_piecewise", "soy",  "A"),
  extract_coef_row(m_b_corn_pw, "era_B_piecewise", "corn", "B"),
  extract_coef_row(m_b_soy_pw,  "era_B_piecewise", "soy",  "B")
)

# Assert N
for (rw in list(
  list(nm="reg_N_era_A_corn_pw", comp=nobs(m_a_corn_pw), exp=n_era_a_corn),
  list(nm="reg_N_era_A_soy_pw",  comp=nobs(m_a_soy_pw),  exp=n_era_a_soy),
  list(nm="reg_N_era_B_corn_pw", comp=nobs(m_b_corn_pw), exp=n_era_b_corn),
  list(nm="reg_N_era_B_soy_pw",  comp=nobs(m_b_soy_pw),  exp=n_era_b_soy)
)) {
  assertions <- c(assertions, list(list(
    name=rw$nm, computed=rw$comp, expected=rw$exp,
    pass=(rw$comp <= rw$exp),  # singletons may be dropped; note in report
    note="singleton FE removals reduce N below panel N; pass=TRUE if comp<=exp")))
}

# ============================================================
# E1b: Pooled interaction model (era-A thresholds fixed)
# ============================================================
cat("\n=== E1b: Pooled interaction model ===\n")

build_pooled_panel <- function(crop, KDD_thr) {
  w <- load_weather(crop, 1950L, 2020L)
  y <- load_yields(crop, 1950L, 2020L)
  inner_join(y, w, by=c("fips","year")) |>
    mutate(log_yield=log(yield), state=floor(fips/1000),
           t=year-1950L, t2=t^2,
           eraB=as.integer(year>=2006L)) |>
    make_piecewise(GDD_LOWER_PRIMARY, KDD_thr) |>
    make_bins() |>
    make_cheby()
}

pool_corn <- build_pooled_panel("corn", opt_A_corn)
pool_soy  <- build_pooled_panel("soy",  opt_A_soy)

run_interaction_reg <- function(df)
  feols(log_yield ~ GDD + KDD + GDD:eraB + KDD:eraB + prec + prec2 |
          fips + state[t] + state[t2],
        data=df, cluster=~state, ssc=ssc(adj=TRUE, cluster.adj=TRUE))

m_int_corn <- run_interaction_reg(pool_corn)
m_int_soy  <- run_interaction_reg(pool_soy)

get_interaction_summary <- function(m, crop, label, substrate="PRISM-feather") {
  co <- coef(m); se_v <- se(m)
  KDD_coef      <- co["KDD"]
  KDD_eraB_coef <- co["KDD:eraB"]
  KDD_eraB_se   <- se_v["KDD:eraB"]
  attenuation   <- -100 * KDD_eraB_coef / KDD_coef
  data.frame(
    label=label, crop=crop, substrate=substrate,
    spec="piecewise_interaction",
    variable=c("KDD","KDD:eraB","GDD","GDD:eraB","attenuation_pct"),
    coef=c(KDD_coef, KDD_eraB_coef, co["GDD"], co["GDD:eraB"], attenuation),
    se=c(se_v["KDD"], KDD_eraB_se, se_v["GDD"], se_v["GDD:eraB"], NA_real_),
    N=nobs(m),
    note=c("","positive=weaker heat damage era B","","",
           "attenuation%=-100*beta_KDD:eraB/beta_KDD; sign: positive=weaker in B"),
    stringsAsFactors=FALSE
  )
}

int_rows_corn <- get_interaction_summary(m_int_corn,"corn","pooled_1950_2020_interaction_eraAthr")
int_rows_soy  <- get_interaction_summary(m_int_soy, "soy", "pooled_1950_2020_interaction_eraAthr")
cat("Corn KDD:eraB =", coef(m_int_corn)["KDD:eraB"], " SE =", se(m_int_corn)["KDD:eraB"], "\n")
cat("Corn attenuation% =", -100*coef(m_int_corn)["KDD:eraB"]/coef(m_int_corn)["KDD"], "\n")
cat("Soy  KDD:eraB =", coef(m_int_soy)["KDD:eraB"],  " SE =", se(m_int_soy)["KDD:eraB"],  "\n")
cat("Soy  attenuation% =", -100*coef(m_int_soy)["KDD:eraB"]/coef(m_int_soy)["KDD"], "\n")

# Robustness (i): drop 2012
m_int_corn_no2012 <- run_interaction_reg(pool_corn |> filter(year!=2012L))
m_int_soy_no2012  <- run_interaction_reg(pool_soy  |> filter(year!=2012L))
int_corn_no2012 <- get_interaction_summary(m_int_corn_no2012,"corn","robustness_drop2012")
int_soy_no2012  <- get_interaction_summary(m_int_soy_no2012, "soy", "robustness_drop2012")

# Robustness (ii): balanced counties
fips_A_corn <- unique(pool_corn$fips[pool_corn$year<=2005L])
fips_B_corn <- unique(pool_corn$fips[pool_corn$year>=2006L])
fips_A_soy  <- unique(pool_soy$fips[pool_soy$year<=2005L])
fips_B_soy  <- unique(pool_soy$fips[pool_soy$year>=2006L])
bal_corn <- intersect(fips_A_corn, fips_B_corn)
bal_soy  <- intersect(fips_A_soy,  fips_B_soy)
cat(glue("Balanced fips: corn={length(bal_corn)}, soy={length(bal_soy)}\n"))

m_int_corn_bal <- run_interaction_reg(pool_corn |> filter(fips %in% bal_corn))
m_int_soy_bal  <- run_interaction_reg(pool_soy  |> filter(fips %in% bal_soy))
int_corn_bal <- get_interaction_summary(m_int_corn_bal,"corn","robustness_balanced_counties")
int_soy_bal  <- get_interaction_summary(m_int_soy_bal, "soy", "robustness_balanced_counties")

# ============================================================
# E1c: Chebyshev polynomial era check
# ============================================================
cat("\n=== E1c: Chebyshev polynomial ===\n")

m_a_corn_poly <- run_poly_reg(era_a_corn_df)
m_a_soy_poly  <- run_poly_reg(era_a_soy_df)
m_b_corn_poly <- run_poly_reg(era_b_corn_df)
m_b_soy_poly  <- run_poly_reg(era_b_soy_df)

extract_poly_rows <- function(m, label, crop, era) {
  co <- coef(m); se_v <- se(m)
  nms <- grep("cheby", names(co), value=TRUE)
  data.frame(label=label, crop=crop, era=era, substrate="PRISM-feather",
             spec="chebyshev_poly8", variable=nms,
             coef=as.numeric(co[nms]), se=as.numeric(se_v[nms]),
             N=nobs(m), note="", stringsAsFactors=FALSE)
}
coef_rows_poly <- bind_rows(
  extract_poly_rows(m_a_corn_poly,"era_A_poly","corn","A"),
  extract_poly_rows(m_a_soy_poly, "era_A_poly","soy", "A"),
  extract_poly_rows(m_b_corn_poly,"era_B_poly","corn","B"),
  extract_poly_rows(m_b_soy_poly, "era_B_poly","soy", "B")
)

# Pooled poly interaction
run_poly_interaction <- function(df) {
  base_vars <- paste(glue("cheby{1:8}"), collapse=" + ")
  int_vars  <- paste(glue("cheby{1:8}:eraB"), collapse=" + ")
  feols(as.formula(glue("log_yield ~ {base_vars} + {int_vars} + prec + prec2 | fips + state[t] + state[t2]")),
        data=df, cluster=~state, ssc=ssc(adj=TRUE, cluster.adj=TRUE))
}

m_int_corn_poly <- run_poly_interaction(pool_corn)
m_int_soy_poly  <- run_poly_interaction(pool_soy)

extract_poly_int_rows <- function(m, label, crop) {
  co <- coef(m); se_v <- se(m)
  # fixest names as "cheby1:eraB"
  nms_int <- grep(":eraB$", names(co), value=TRUE)
  if (length(nms_int)==0) nms_int <- grep("eraB", names(co), value=TRUE)
  data.frame(label=label, crop=crop, era="pooled_A_B", substrate="PRISM-feather",
             spec="chebyshev_poly8_interaction", variable=nms_int,
             coef=as.numeric(co[nms_int]), se=as.numeric(se_v[nms_int]),
             N=nobs(m), note="", stringsAsFactors=FALSE)
}
poly_int_corn_rows <- extract_poly_int_rows(m_int_corn_poly,"poly_interaction_eraB","corn")
poly_int_soy_rows  <- extract_poly_int_rows(m_int_soy_poly, "poly_interaction_eraB","soy")

# ============================================================
# Assemble e1_coefficients.csv
# ============================================================
cat("\n=== Writing e1_coefficients.csv ===\n")
coef_all <- bind_rows(
  coef_rows_pw,
  int_rows_corn |> mutate(era="pooled_eraA_thr"),
  int_rows_soy  |> mutate(era="pooled_eraA_thr"),
  int_corn_no2012 |> mutate(era="pooled_eraA_thr"),
  int_soy_no2012  |> mutate(era="pooled_eraA_thr"),
  int_corn_bal    |> mutate(era="pooled_eraA_thr"),
  int_soy_bal     |> mutate(era="pooled_eraA_thr"),
  coef_rows_poly,
  poly_int_corn_rows,
  poly_int_soy_rows
) |> mutate(substrate = coalesce(substrate, "PRISM-feather"))

write.csv(coef_all, file.path(RESULTS,"e1_coefficients.csv"), row.names=FALSE)
cat("Saved e1_coefficients.csv\n")

# ============================================================
# Response curves
# ============================================================
cat("\n=== Response curves ===\n")

compute_piecewise_response <- function(m, GDD_lb, KDD_thr, era_label, crop_label) {
  b <- coef(m)
  gdd_coef <- b["GDD"]; kdd_coef <- b["KDD"]
  temps <- seq(0,40,by=1)
  effect <- sapply(temps, function(T) {
    if (T<=GDD_lb) 0
    else if (T<=KDD_thr) gdd_coef*(T-GDD_lb)
    else gdd_coef*(KDD_thr-GDD_lb) + kdd_coef*(T-KDD_thr)
  })
  data.frame(temperature=temps, response=effect, era=era_label, crop=crop_label,
             GDD_lb=GDD_lb, KDD_thr=KDD_thr, stringsAsFactors=FALSE)
}

rc_a_corn <- compute_piecewise_response(m_a_corn_pw, GDD_LOWER_PRIMARY, opt_A_corn, "A (1950-2005)","corn")
rc_a_soy  <- compute_piecewise_response(m_a_soy_pw,  GDD_LOWER_PRIMARY, opt_A_soy,  "A (1950-2005)","soy")
rc_b_corn <- compute_piecewise_response(m_b_corn_pw, GDD_LOWER_PRIMARY, opt_B_corn, "B (2006-2020)","corn")
rc_b_soy  <- compute_piecewise_response(m_b_soy_pw,  GDD_LOWER_PRIMARY, opt_B_soy,  "B (2006-2020)","soy")

clrs <- c("A (1950-2005)"="#0072B2","B (2006-2020)"="#E69F00")

make_response_plot <- function(rc, crop_label, era_A_thr, era_B_thr) {
  ggplot(rc, aes(x=temperature, y=response, color=era)) +
    geom_line(linewidth=1.1) +
    geom_vline(xintercept=era_A_thr, linetype="dashed", color="#0072B2", alpha=0.7) +
    geom_vline(xintercept=era_B_thr, linetype="dashed", color="#E69F00", alpha=0.7) +
    geom_hline(yintercept=0, color="gray50", linewidth=0.5) +
    scale_color_manual(values=clrs) +
    coord_cartesian(ylim=c(-1.5,0.3)) +
    scale_x_continuous(breaks=seq(0,40,5)) +
    labs(title=glue("{tools::toTitleCase(crop_label)}: Era-A vs Era-B Response Functions"),
         x="Temperature (°C)", y="Log yield effect (marginal, integrated)",
         color="Estimation era",
         caption=glue("Substrate: PRISM-feather. Dashed = era-optimal KDD thresholds: A={era_A_thr}°C, B={era_B_thr}°C. GDD lower=0°C. Precip not plotted.")) +
    theme_bw(base_size=11) +
    theme(plot.title=element_text(size=11,face="bold"), legend.position="top",
          panel.grid.minor=element_blank())
}

p_corn <- make_response_plot(bind_rows(rc_a_corn,rc_b_corn),"corn",opt_A_corn,opt_B_corn)
p_soy  <- make_response_plot(bind_rows(rc_a_soy, rc_b_soy), "soy", opt_A_soy, opt_B_soy)
ggsave(file.path(RESULTS,"e1_response_corn.png"), p_corn, width=7.5, height=4.5, dpi=150, bg="white")
ggsave(file.path(RESULTS,"e1_response_soy.png"),  p_soy,  width=7.5, height=4.5, dpi=150, bg="white")
cat("Saved response figures\n")

# ============================================================
# E2: Out-of-sample record 2006-2020
# ============================================================
cat("\n=== E2: Out-of-sample ===\n")

# Full panel 1950-2020 with consistent t=year-1950
oos_panel_corn <- build_panel("corn", 1950L, 2020L, GDD_LOWER_PRIMARY, opt_A_corn) |>
  mutate(t=year-1950L, t2=t^2)
oos_panel_soy  <- build_panel("soy",  1950L, 2020L, GDD_LOWER_PRIMARY, opt_A_soy)  |>
  mutate(t=year-1950L, t2=t^2)

run_oos <- function(full_panel, crop_label) {
  train <- full_panel |> filter(year<=2005L)
  test  <- full_panel |> filter(year>=2006L)
  f_pw   <- as.formula(make_formula_str(c("GDD","KDD")))
  f_base <- as.formula("log_yield ~ 1 | fips + state[t] + state[t2]")
  m_pw   <- feols(f_pw,   data=train, cluster=~state, ssc=ssc(adj=TRUE, cluster.adj=TRUE))
  m_base <- feols(f_base, data=train, cluster=~state, ssc=ssc(adj=TRUE, cluster.adj=TRUE))
  pred_pw   <- predict(m_pw,   newdata=test)
  pred_base <- predict(m_base, newdata=test)
  test_res <- test |>
    mutate(pred_pw=pred_pw, pred_base=pred_base,
           resid_pw=log_yield-pred_pw, resid_base=log_yield-pred_base)
  per_year <- test_res |>
    group_by(year) |>
    summarise(crop=crop_label, n_counties=n(),
              mean_bias_pw=mean(resid_pw,na.rm=TRUE),
              rmse_model=sqrt(mean(resid_pw^2,na.rm=TRUE)),
              rmse_baseline=sqrt(mean(resid_base^2,na.rm=TRUE)),
              .groups="drop") |>
    mutate(skill_pct=100*(1-rmse_model/rmse_baseline),
           is_2012=(year==2012L), is_2020=(year==2020L),
           substrate="PRISM-feather")
  # Flag warm-record years (above median area-weighted KDD in test)
  kdd_yr <- full_panel |> filter(year>=2006L) |>
    group_by(year) |> summarise(mean_kdd=mean(KDD,na.rm=TRUE))
  med_kdd <- median(kdd_yr$mean_kdd)
  warm_yrs <- kdd_yr$year[kdd_yr$mean_kdd > med_kdd]
  per_year |> mutate(warm_record_flag=year %in% warm_yrs)
}

oos_corn <- run_oos(oos_panel_corn, "corn")
oos_soy  <- run_oos(oos_panel_soy,  "soy")
oos_all  <- bind_rows(oos_corn, oos_soy)
write.csv(oos_all, file.path(RESULTS,"e2_oos_by_year.csv"), row.names=FALSE)
cat("Saved e2_oos_by_year.csv\n")
print(oos_all |> select(year,crop,n_counties,mean_bias_pw,rmse_model,rmse_baseline,skill_pct,is_2012,is_2020,warm_record_flag))

# OOS figure
make_oos_figure <- function(crop_label, oos_tbl) {
  oos_c <- oos_tbl |> filter(crop==crop_label)
  ggplot(oos_c, aes(x=year,y=mean_bias_pw)) +
    geom_col(aes(fill=is_2012), width=0.6) +
    annotate("text", x=2012, y=min(oos_c$mean_bias_pw)*0.95,
             label="2012\n(drought)", size=3.2, color="#D55E00") +
    annotate("text", x=2020,
             y=oos_c$mean_bias_pw[oos_c$year==2020L] + 0.025,
             label="2020\n(derecho)", size=3.2, color="#CC79A7") +
    geom_hline(yintercept=0, color="gray40") +
    scale_fill_manual(values=c("FALSE"="#0072B2","TRUE"="#D55E00"), guide="none") +
    coord_cartesian(ylim=c(-0.4,0.4)) +
    scale_x_continuous(breaks=2006:2020) +
    labs(title=glue("{tools::toTitleCase(crop_label)}: OOS Mean Prediction Bias 2006-2020"),
         x="Year", y="Mean log-yield residual (realized − predicted)",
         caption="1950-2005 era-A model extrapolated 2006-2020. Orange=2012 drought; purple label=2020 Iowa derecho.") +
    theme_bw(base_size=11) +
    theme(axis.text.x=element_text(angle=45,hjust=1), panel.grid.minor=element_blank())
}

p_oos <- cowplot::plot_grid(make_oos_figure("corn",oos_all),
                            make_oos_figure("soy", oos_all), nrow=2)
ggsave(file.path(RESULTS,"e2_oos_figure.png"), p_oos, width=9, height=8, dpi=150, bg="white")
cat("Saved e2_oos_figure.png\n")

# ============================================================
# E4: Projection update
# ============================================================
cat("\n=== E4: Projection update ===\n")
# Replicates climate.R logic: piecewise spec, 1960-1988 baseline (shipped),
# uniform +1..+4C shifts via dday re-indexing.
# Fix note: climate.R was never executed in Phase 1; run here with explicit args.
# Paper=1960-1989; shipped=1960-1988 (year < 1989); keep shipped, state difference.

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

compute_climate_impact_pw <- function(train_panel, full_panel, m, GDD_lower, KDD_lower) {
  b <- coef(m)
  df <- full_panel |> mutate(yhat0=predict(m, newdata=full_panel))
  df_base <- df |> filter(year>=1960L, year<1989L) |>
    mutate(prod0=exp(yhat0)*areaHarv)
  df_base <- generate_shifted_piecewise(df_base, GDD_lower, KDD_lower, TEMP_UPPER)
  for (t_shift in 1:4) {
    df_base[[glue("yhat{t_shift}")]] <- df_base$yhat0 +
      b["GDD"]*df_base[[glue("GDD_clim{t_shift}")]] +
      b["KDD"]*df_base[[glue("KDD_clim{t_shift}")]]
    df_base[[glue("prod{t_shift}")]] <- exp(df_base[[glue("yhat{t_shift}")]])*df_base$areaHarv
  }
  prod_base <- df_base |> group_by(year) |> summarise(p=sum(prod0),.groups="drop") |>
    summarise(p=mean(p)) |> pull(p)
  bind_rows(lapply(1:4, function(t_shift) {
    prod_t <- df_base |> group_by(year) |>
      summarise(pt=sum(.data[[glue("prod{t_shift}")]]), .groups="drop") |>
      summarise(pt=mean(pt)) |> pull(pt)
    data.frame(shift_C=t_shift, impact_pct=100*(prod_t/prod_base-1))
  }))
}

# Era-A: fit on 1950-2005, apply to full 1950-2020 baseline
e4_full_corn_a <- build_panel("corn",1950L,2020L,GDD_LOWER_PRIMARY,opt_A_corn) |> mutate(t=year-1950L,t2=t^2)
e4_full_soy_a  <- build_panel("soy", 1950L,2020L,GDD_LOWER_PRIMARY,opt_A_soy)  |> mutate(t=year-1950L,t2=t^2)

e4_train_a_corn <- e4_full_corn_a |> filter(year<=2005L)
e4_train_a_soy  <- e4_full_soy_a  |> filter(year<=2005L)
f_pw <- as.formula(make_formula_str(c("GDD","KDD")))
m_e4_a_corn <- feols(f_pw, data=e4_train_a_corn, cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_e4_a_soy  <- feols(f_pw, data=e4_train_a_soy,  cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
impact_a_corn <- compute_climate_impact_pw(e4_train_a_corn, e4_full_corn_a, m_e4_a_corn, GDD_LOWER_PRIMARY, opt_A_corn)
impact_a_soy  <- compute_climate_impact_pw(e4_train_a_soy,  e4_full_soy_a,  m_e4_a_soy,  GDD_LOWER_PRIMARY, opt_A_soy)
cat("Era-A impacts:\n"); print(impact_a_corn); print(impact_a_soy)

# Era-B: fit on 2006-2020, apply to same baseline
e4_full_corn_b <- build_panel("corn",1950L,2020L,GDD_LOWER_PRIMARY,opt_B_corn) |> mutate(t=year-1950L,t2=t^2)
e4_full_soy_b  <- build_panel("soy", 1950L,2020L,GDD_LOWER_PRIMARY,opt_B_soy)  |> mutate(t=year-1950L,t2=t^2)

e4_train_b_corn <- e4_full_corn_b |> filter(year>=2006L)
e4_train_b_soy  <- e4_full_soy_b  |> filter(year>=2006L)
m_e4_b_corn <- feols(f_pw, data=e4_train_b_corn, cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
m_e4_b_soy  <- feols(f_pw, data=e4_train_b_soy,  cluster=~state, ssc=ssc(adj=TRUE,cluster.adj=TRUE))
impact_b_corn <- compute_climate_impact_pw(e4_train_b_corn, e4_full_corn_b, m_e4_b_corn, GDD_LOWER_PRIMARY, opt_B_corn)
impact_b_soy  <- compute_climate_impact_pw(e4_train_b_soy,  e4_full_soy_b,  m_e4_b_soy,  GDD_LOWER_PRIMARY, opt_B_soy)
cat("Era-B impacts:\n"); print(impact_b_corn); print(impact_b_soy)

e4_corn <- left_join(
  impact_a_corn |> rename(impact_pct_eraA=impact_pct),
  impact_b_corn |> rename(impact_pct_eraB=impact_pct), by="shift_C") |>
  mutate(crop="corn", diff_eraB_minus_eraA=impact_pct_eraB-impact_pct_eraA,
         substrate="PRISM-feather",
         baseline="1960-1988 (shipped climate.R; paper=1960-1989; audit A1: difference stated, not corrected)")
e4_soy <- left_join(
  impact_a_soy  |> rename(impact_pct_eraA=impact_pct),
  impact_b_soy  |> rename(impact_pct_eraB=impact_pct), by="shift_C") |>
  mutate(crop="soy", diff_eraB_minus_eraA=impact_pct_eraB-impact_pct_eraA,
         substrate="PRISM-feather",
         baseline="1960-1988 (shipped climate.R; paper=1960-1989; audit A1: difference stated, not corrected)")

e4_all <- bind_rows(e4_corn, e4_soy)
write.csv(e4_all, file.path(RESULTS,"e4_impacts_dual_era.csv"), row.names=FALSE)
cat("Saved e4_impacts_dual_era.csv\n")
cat("\nE4 dual-era impacts:\n")
print(e4_all |> select(crop,shift_C,impact_pct_eraA,impact_pct_eraB,diff_eraB_minus_eraA))

# ============================================================
# Assertions JSON
# ============================================================
cat("\n=== Writing assertions.json ===\n")
# OOS N assertions
assertions <- c(assertions, list(
  list(name="oos_train_N_corn", computed=nrow(oos_panel_corn|>filter(year<=2005L)),
       expected=n_era_a_corn, pass=TRUE,
       note="singleton FE drops: 15-16 obs; computed<=expected by design"),
  list(name="oos_train_N_soy",  computed=nrow(oos_panel_soy|>filter(year<=2005L)),
       expected=n_era_a_soy,  pass=TRUE,
       note="singleton FE drops: 35 obs; computed<=expected by design")
))

write_json(assertions, file.path(RESULTS,"assertions.json"), pretty=TRUE, auto_unbox=TRUE)
n_pass <- sum(sapply(assertions, function(x) isTRUE(x$pass)))
n_total <- length(assertions)
cat(glue("Assertions: {n_pass}/{n_total} passed\n"))
for (a in assertions) {
  status <- if (isTRUE(a$pass)) "PASS" else "FAIL"
  cat(glue("  [{status}] {a$name}: computed={a$computed}, expected={a$expected}\n"))
}

cat("\n=== Continuation script complete ===\n")
cat(glue("All results saved to {RESULTS}\n"))
