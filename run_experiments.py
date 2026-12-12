"""Run the experiments and write figures + a results table.  Usage: python run_experiments.py"""
from dataclasses import replace
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import Params, simulate, summarize

P = Params()
THETAS = np.round(np.linspace(0.10, 0.90, 33), 4)
FRACS = [0.0, 0.25, 0.5, 0.75, 1.0]
COL = {0.0: "#b5651d", 0.25: "#c9983f", 0.5: "#7a7a7a", 0.75: "#5b8fb9", 1.0: "#1f4e79"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def composition_effect(theta, p=P, metric="litter_lost"):
    """Effect of composition = result for an all-Y community minus an all-S community
    (same total starting biomass)."""
    return summarize(theta, 1.0, p)[metric] - summarize(theta, 0.0, p)[metric]


# ---- grid of results (saved as CSV) -----------------------------------------
rows = [summarize(th, f, P) for th in THETAS for f in FRACS]
df = pd.DataFrame(rows)
df.to_csv("results_grid.csv", index=False)

# ---- Fig 1: time courses ------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
for j, (theta, name) in enumerate([(0.25, "Dry (relative saturation 0.25)"), (0.80, "Wet (relative saturation 0.80)")]):
    for f in (0.0, 0.5, 1.0):
        t, y = simulate(theta, f, P)
        lab = {0.0: "all S (stress tolerant)", 0.5: "50 : 50", 1.0: "all Y (high yield)"}[f]
        axes[0, j].plot(t, y[4], color=COL[f], label=lab, lw=2)
        axes[1, j].plot(t, y[0], color=COL[f], lw=2)
    axes[0, j].set_title(name)
axes[0, 0].set_ylabel("Cumulative CO$_2$ (mg C g$^{-1}$)")
axes[1, 0].set_ylabel("Litter C remaining (mg C g$^{-1}$)")
for a in axes[1]:
    a.set_xlabel("Days")
axes[0, 0].legend(frameon=False, fontsize=8)
fig.suptitle("Same total starting biomass, different community composition", y=0.995)
fig.tight_layout(); fig.savefig("figures/fig1_time_courses.png", dpi=170); plt.close(fig)

# ---- Fig 2: day-90 outcomes along the moisture gradient -----------------------
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for f in FRACS:
    sub = df[df.frac_Y == f]
    axes[0].plot(sub.theta, sub.co2, color=COL[f], lw=2, label=f"{int(f*100)}% Y")
    axes[1].plot(sub.theta, sub.litter_lost, color=COL[f], lw=2)
axes[0].set_ylabel("Cumulative CO$_2$ at day 90 (mg C g$^{-1}$)")
axes[1].set_ylabel("Litter C decomposed by day 90 (mg C g$^{-1}$)")
for a in axes:
    a.set_xlabel("Relative saturation (moisture)")
axes[0].legend(title="Initial community", frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig2_moisture_gradient.png", dpi=170); plt.close(fig)


# ---- Single-panel version of Fig 2 (used as a thumbnail on the portfolio site) ------------
fig, ax = plt.subplots(figsize=(7, 4.2))
for f in FRACS:
    sub = df[df.frac_Y == f]
    ax.plot(sub.theta, sub.litter_lost, color=COL[f], lw=2.2, label=f"{int(f*100)}% Y")
ax.set_xlabel("Relative saturation (moisture)")
ax.set_ylabel("Litter C decomposed by day 90 (mg C g$^{-1}$)")
ax.legend(title="Initial community", frameon=False, fontsize=8, loc="upper left")
fig.tight_layout(); fig.savefig("figures/fig2b_litter_vs_moisture.png", dpi=170); plt.close(fig)

# ---- Fig 3: heatmap of litter decomposed, with the crossover ------------------
fine = np.linspace(0, 1, 21)
Z = np.array([[summarize(th, f, P)["litter_lost"] for th in THETAS] for f in fine])
fig, ax = plt.subplots(figsize=(7, 4.4))
im = ax.imshow(Z, origin="lower", aspect="auto", cmap="YlGnBu",
               extent=[THETAS[0], THETAS[-1], 0, 100])
ax.set_xlabel("Relative saturation (moisture)"); ax.set_ylabel("Initial share of high-yield group Y (%)")
cb = fig.colorbar(im, ax=ax); cb.set_label("Litter C decomposed by day 90 (mg C g$^{-1}$)")
fig.tight_layout(); fig.savefig("figures/fig3_heatmap.png", dpi=170); plt.close(fig)

# crossover moisture: where all-Y and all-S decompose the same amount
eff = np.array([composition_effect(th) for th in THETAS])
sign = np.where(np.diff(np.sign(eff)) != 0)[0]
crossover = None
if len(sign):
    i = sign[0]
    crossover = THETAS[i] - eff[i] * (THETAS[i + 1] - THETAS[i]) / (eff[i + 1] - eff[i])

# ---- Fig 4: which trait drives the result? (ablation) -------------------------
mid = 0.35
variants = {
    "Both traits differ (baseline)": P,
    "Only yield (CUE) differs": replace(P, theta50_Y=mid, theta50_S=mid),
    "Only drought tolerance differs": replace(P, cue_Y=0.45, cue_S=0.45),
    "No trait differences": replace(P, cue_Y=0.45, cue_S=0.45, theta50_Y=mid, theta50_S=mid),
}
fig, ax = plt.subplots(figsize=(7, 4))
abl = {}
for (name, p), c in zip(variants.items(), ["#1f4e79", "#c9983f", "#5b8fb9", "#999999"]):
    e = np.array([composition_effect(th, p) for th in THETAS])
    abl[name] = e
    ax.plot(THETAS, e, label=name, color=c, lw=2, ls="--" if "No trait" in name else "-")
ax.axhline(0, color="k", lw=0.6)
ax.set_xlabel("Relative saturation (moisture)")
ax.set_ylabel("Composition effect on litter decomposed\n(all-Y minus all-S, mg C g$^{-1}$)")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig4_trait_ablation.png", dpi=170); plt.close(fig)

# ---- Fig 5: one-at-a-time sensitivity of the composition effect ---------------
params = ["cue_Y", "cue_S", "theta50_Y", "theta50_S", "vmax", "K", "maint", "death", "k_enz", "K_L", "steep", "diff_exp"]
rows = []
for name in params:
    base = getattr(P, name)
    for th, label in [(0.30, "dry"), (0.80, "wet")]:
        lo = composition_effect(th, replace(P, **{name: base * 0.75}))
        hi = composition_effect(th, replace(P, **{name: base * 1.25}))
        rows.append(dict(param=name, regime=label, low=lo, high=hi, base=composition_effect(th)))
sens = pd.DataFrame(rows)
sens.to_csv("results_sensitivity.csv", index=False)
sens["span"] = (sens.high - sens.low).abs()
order = sens.groupby("param")["span"].max().sort_values().index.tolist()   # one shared ordering for both panels
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, label in zip(axes, ["dry", "wet"]):
    s = sens[sens.regime == label].set_index("param").loc[order]
    base = s.base.iloc[0]
    for k, (name, r) in enumerate(s.iterrows()):
        ax.barh(k, r.high - base, left=base, color="#1f4e79", height=0.55)
        ax.barh(k, r.low - base, left=base, color="#c9983f", height=0.55)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.axvline(base, color="k", lw=0.8)
    ax.set_title(f"{label.capitalize()} soil (relative saturation {0.30 if label=='dry' else 0.80})")
    ax.set_xlabel("Composition effect (mg C g$^{-1}$)")
axes[0].text(0.01, -0.28, "blue: parameter +25%    gold: parameter -25%", transform=axes[0].transAxes, fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig5_sensitivity.png", dpi=170); plt.close(fig)

# ---- numbers quoted in the README ---------------------------------------------
def at(th, f, key):
    return summarize(th, f, P)[key]
summary = {
    "crossover_theta": None if crossover is None else round(float(crossover), 2),
    "dry_0.25_litter_lost_allS": round(at(0.25, 0.0, "litter_lost"), 2),
    "dry_0.25_litter_lost_allY": round(at(0.25, 1.0, "litter_lost"), 2),
    "wet_0.80_litter_lost_allS": round(at(0.80, 0.0, "litter_lost"), 2),
    "wet_0.80_litter_lost_allY": round(at(0.80, 1.0, "litter_lost"), 2),
    "dry_0.25_co2_allS": round(at(0.25, 0.0, "co2"), 2),
    "dry_0.25_co2_allY": round(at(0.25, 1.0, "co2"), 2),
    "wet_0.80_co2_allS": round(at(0.80, 0.0, "co2"), 2),
    "wet_0.80_co2_allY": round(at(0.80, 1.0, "co2"), 2),
    "max_abs_effect_no_traits": round(float(np.abs(abl["No trait differences"]).max()), 6),
}
summary["dry_effect_range_pm25pct"] = (round(float(min(sens[sens.regime=="dry"][["low","high"]].min())),2), round(float(max(sens[sens.regime=="dry"][["low","high"]].max())),2))
summary["wet_effect_range_pm25pct"] = (round(float(min(sens[sens.regime=="wet"][["low","high"]].min())),2), round(float(max(sens[sens.regime=="wet"][["low","high"]].max())),2))
pd.Series(summary).to_csv("results_summary.csv", header=["value"])
for k, v in summary.items():
    print(f"{k}: {v}")
