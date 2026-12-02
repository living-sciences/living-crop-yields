#!/usr/bin/env python3
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd, numpy as np

OKABE_ITO = ["#0072B2","#E69F00","#009E73","#D55E00","#CC79A7","#56B4E9","#F0E442","#000000"]
plt.rcParams.update({
    "figure.figsize": (10, 5.5), "figure.dpi": 150,
    "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25,
    "axes.prop_cycle": plt.cycler(color=OKABE_ITO),
})

e4 = pd.read_csv("/workspace/eval/followup/003-001d-referee/results/e4_impacts_sensitivity.csv")
shifts = [1, 2, 3, 4]

# Scenario labels for display
SCENARIOS = {
    "published_eraA":      "Published era-A (1950–2005)",
    "published_eraB":      "Published era-B (2006–2020)",
    "(a)_pooled_eraA":     "(a) Pooled model era-A",
    "(a)_pooled_eraB":     "(a) Pooled model era-B",
    "(b)_eraB_KDD_eraA_GDD": "(b) Era-B KDD + era-A GDD",
    "(c)_eraB_thr29":      "(c) Era-B at threshold 29°C",
}
STYLES = {
    "published_eraA":          {"ls": "-",  "lw": 2.5, "marker": "o", "color": OKABE_ITO[0]},
    "published_eraB":          {"ls": "-",  "lw": 2.5, "marker": "s", "color": OKABE_ITO[1]},
    "(a)_pooled_eraA":         {"ls": "--", "lw": 1.8, "marker": "o", "color": OKABE_ITO[0]},
    "(a)_pooled_eraB":         {"ls": "--", "lw": 1.8, "marker": "s", "color": OKABE_ITO[1]},
    "(b)_eraB_KDD_eraA_GDD":   {"ls": ":", "lw": 2.0, "marker": "^", "color": OKABE_ITO[2]},
    "(c)_eraB_thr29":          {"ls": "-.", "lw": 2.0, "marker": "v", "color": OKABE_ITO[3]},
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.5))

for crop, ax, title in [("corn", ax1, "Corn"), ("soy", ax2, "Soybean")]:
    sub = e4[e4["crop"] == crop]
    for scen, label in SCENARIOS.items():
        d = sub[sub["scenario"] == scen].sort_values("shift_C")
        if len(d) == 0:
            continue
        s = STYLES[scen]
        ax.plot(d["shift_C"], d["impact_pct"],
                linestyle=s["ls"], linewidth=s["lw"], marker=s["marker"],
                color=s["color"], label=label, markersize=6)
    ax.axhline(0, color="black", lw=0.8, alpha=0.4)
    ax.set_title(title, fontweight="bold")
    ax.set_xlabel("Uniform warming (°C)")
    ax.set_ylabel("Projected yield impact (%)")
    ax.set_xticks(shifts)
    ax.set_xticklabels([f"+{c}" for c in shifts])

# Single legend below both panels
handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3,
           bbox_to_anchor=(0.5, -0.08), fontsize=9.5)
fig.suptitle("E4 projection sensitivity: published vs. defensible alternatives",
             fontsize=12, fontweight="bold", y=1.01)

out = "/workspace/eval/followup/003-001d-referee/results/fig_e4_sensitivity.png"
fig.savefig(out, facecolor="white", bbox_inches="tight")
print(f"Saved {out}")
