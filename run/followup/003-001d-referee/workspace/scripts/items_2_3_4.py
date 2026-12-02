#!/usr/bin/env python3
# Items 2, 3, 4: derive from existing CSVs
import pandas as pd, numpy as np, json, os

RESULTS = "/workspace/eval/followup/003-001d-referee/results"
os.makedirs(RESULTS, exist_ok=True)

E1_COEF   = "/workspace/eval/followup/001-001-adaptation/results/e1_coefficients.csv"
PRECIP    = "/workspace/eval/replication/codebase/results/precip_quartile_coef.csv"
PAPER_SAM = "/workspace/eval/replication/codebase/results/coef_table_paper_sample.csv"
E4_SENS   = f"{RESULTS}/e4_impacts_sensitivity.csv"

e1 = pd.read_csv(E1_COEF)
precip = pd.read_csv(PRECIP)
ps = pd.read_csv(PAPER_SAM)
e4 = pd.read_csv(E4_SENS)

# ----------------------------------------------------------------
# ITEM 2: GDD:eraB and threshold margins
# ----------------------------------------------------------------
print("=== ITEM 2: GDD:eraB and threshold margins ===")

pooled = e1[e1["label"] == "pooled_1950_2020_interaction_eraAthr"]

rows2 = []
for _, row in pooled.iterrows():
    if "eraB" in str(row["variable"]) or "GDD" in str(row["variable"]) or "KDD" in str(row["variable"]):
        t_val = abs(row["coef"] / row["se"]) if pd.notna(row["se"]) and row["se"] != 0 else np.nan
        rows2.append({
            "crop": row["crop"],
            "variable": row["variable"],
            "coef": row["coef"],
            "se": row["se"],
            "t": round(t_val, 2) if pd.notna(t_val) else None,
            "note": str(row["note"]) if pd.notna(row["note"]) else ""
        })
        print(f"  {row['crop']:4s} {row['variable']:20s}: coef={row['coef']:.4e}, SE={row['se']:.2e}, t={t_val:.2f}")

# Threshold swing from e4 sensitivity
pub_B  = e4[e4["scenario"] == "published_eraB"][["crop","shift_C","impact_pct"]].rename(columns={"impact_pct":"pub_eraB"})
thr29  = e4[e4["scenario"] == "(c)_eraB_thr29"][["crop","shift_C","impact_pct"]].rename(columns={"impact_pct":"eraB_thr29"})
swing  = pub_B.merge(thr29, on=["crop","shift_C"])
swing["swing_pp"] = swing["eraB_thr29"] - swing["pub_eraB"]  # negative = more damage at thr29
print("\nThreshold 29 vs 30 swing for era-B:")
print(swing.to_string(index=False))

# Compile CSV for item 2
below_thr_rows = []
for _, row in pooled.iterrows():
    if "GDD" in str(row["variable"]):
        t_val = abs(row["coef"] / row["se"]) if pd.notna(row["se"]) and row["se"] != 0 else np.nan
        below_thr_rows.append({
            "item": "GDD_eraB_interaction",
            "crop": row["crop"],
            "variable": row["variable"],
            "coef": row["coef"],
            "se": row["se"],
            "t_stat": round(t_val, 3) if pd.notna(t_val) else None,
            "source": "e1_coefficients.csv, label=pooled_1950_2020_interaction_eraAthr"
        })

for _, row in swing.iterrows():
    below_thr_rows.append({
        "item": f"threshold_lever_corn_{int(row['shift_C'])}C",
        "crop": row["crop"],
        "variable": f"era-B thr30 vs thr29 at +{int(row['shift_C'])}C",
        "coef": row["pub_eraB"],
        "se": None,
        "t_stat": None,
        "source": f"e4_impacts_sensitivity.csv: published_eraB={row['pub_eraB']:.2f}%, (c)_eraB_thr29={row['eraB_thr29']:.2f}%, swing={row['swing_pp']:.2f}pp"
    })

margins_df = pd.DataFrame(below_thr_rows)
margins_df.to_csv(f"{RESULTS}/margins.csv", index=False)
print(f"\nSaved margins.csv ({len(margins_df)} rows)")

# ----------------------------------------------------------------
# ITEM 3: C14 precipitation row
# ----------------------------------------------------------------
print("\n=== ITEM 3: C14 precipitation ===")

bins_of_interest = ["bin_30_33", "bin_36_Inf"]
c14_rows = []
for b in bins_of_interest:
    low = precip[(precip["term"] == b) & (precip["precip_quartile"] == "low")]
    high = precip[(precip["term"] == b) & (precip["precip_quartile"] == "high")]
    if len(low) == 0 or len(high) == 0:
        print(f"  WARNING: missing rows for bin {b}")
        continue
    low_coef  = float(low["Estimate"].iloc[0])
    high_coef = float(high["Estimate"].iloc[0])
    low_se    = float(low["Std. Error"].iloc[0])
    high_se   = float(high["Std. Error"].iloc[0])
    direction = "less negative (supports mitigation)" if high_coef > low_coef else "more negative (reversal)"
    ratio = high_coef / low_coef if low_coef != 0 else None
    print(f"  {b}: low={low_coef:.4f} high={high_coef:.4f} → {direction} (ratio={ratio:.2f}x)")
    c14_rows.append({
        "claim": "C14_precip_mitigates_heat",
        "temperature_bin": b,
        "low_precip_coef": low_coef,
        "low_precip_se": low_se,
        "high_precip_coef": high_coef,
        "high_precip_se": high_se,
        "direction": direction,
        "source": "replication/codebase/results/precip_quartile_coef.csv"
    })

c14_df = pd.DataFrame(c14_rows)
c14_df.to_csv(f"{RESULTS}/c14_precip.csv", index=False)
print(f"Saved c14_precip.csv")

# ----------------------------------------------------------------
# ITEM 4: 5.1 vs 7 mechanism
# ----------------------------------------------------------------
print("\n=== ITEM 4: 5.1% vs 7% mechanism ===")

# Bins regression, corn, paper sample
bins_corn = ps[(ps["crop"] == "corn") & (ps["spec"] == "bins") & (ps["GDD_lower"] == 0)]
b27_30 = float(bins_corn[bins_corn["term"] == "bin_27_30"]["Estimate"].iloc[0])
b36_inf = float(bins_corn[bins_corn["term"] == "bin_36_Inf"]["Estimate"].iloc[0])
computed_51 = b36_inf - b27_30  # moving 1 day from 27-30 zone to 36+ zone
print(f"  bins: bin_27_30={b27_30:.5f}, bin_36_Inf={b36_inf:.5f}")
print(f"  Moving 1 day from 29°C to 40°C (bins): {computed_51*100:.2f}% = {b36_inf:.5f} + (-{b27_30:.5f})")
print(f"  Source: coef_table_paper_sample.csv, spec=bins, crop=corn, GDD_lower=0")

# Piecewise, corn
pw_corn = ps[(ps["crop"] == "corn") & (ps["spec"] == "piecewise") & (ps["GDD_lower"] == 0)]
kdd_coef = float(pw_corn[pw_corn["term"] == "KDD"]["Estimate"].iloc[0])
gdd_coef = float(pw_corn[pw_corn["term"] == "GDD"]["Estimate"].iloc[0])
kdd_per_dd = abs(kdd_coef) * 100  # percent per degree-day
kdd_11dd = abs(kdd_coef) * 11 * 100  # 11 degree-days above threshold
print(f"  piecewise: KDD={kdd_coef:.6f} → {kdd_per_dd:.4f}%/dd → 11dd = {kdd_11dd:.2f}%")
print(f"  Source: coef_table_paper_sample.csv, spec=piecewise, crop=corn, GDD_lower=0")
print(f"  The 5.1% is from BINS form, not polynomial; cold reader's 7.6% is from KDD×11dd")
print(f"  Reconciliation: bins includes loss of productive warm day (bin_27_30={b27_30:.4f}),")
print(f"    KDD-only: 11×{kdd_coef:.5f} = {kdd_11dd:.2f}%; bins: {b36_inf:.4f} - {b27_30:.4f} = {computed_51*100:.2f}%")

# Check if any prior explanation was "data through 2020"
print(f"\n  Prior (002-001c) explanation: 'data through 2020' — this is incorrect (paper-sample regression, 1950-2005)")
print(f"  Correct: bins spec on paper-sample data gives 5.1%; piecewise gives 7.6% via different calculation")

mechanism_note = {
    "bins_corn_bin27_30": b27_30,
    "bins_corn_bin36_Inf": b36_inf,
    "bins_derived_51pct": round(computed_51 * 100, 2),
    "piecewise_KDD_per_dd_pct": round(kdd_per_dd, 4),
    "piecewise_KDD_11dd_pct": round(kdd_11dd, 2),
    "source_bins": "coef_table_paper_sample.csv spec=bins crop=corn GDD_lower=0",
    "source_piecewise": "coef_table_paper_sample.csv spec=piecewise crop=corn GDD_lower=0",
    "conclusion": "5.1% is from bins form: bin_36_Inf (-0.0344) minus benefit of bin_27_30 (+0.0164); 7.6% is from piecewise KDD coefficient (-0.00692/dd × 11 dd); different model forms, not data vintage"
}
with open(f"{RESULTS}/mechanism_51_note.json", "w") as f:
    json.dump(mechanism_note, f, indent=2)
print(f"\nSaved mechanism_51_note.json")

print("\n=== ALL ITEMS COMPUTED ===")
