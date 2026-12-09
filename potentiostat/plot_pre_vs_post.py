#!/usr/bin/env python3
"""Paper figures: raw measured |Z| vs frequency, pre-growth (chip 2) vs post-growth (chip 1).

Usage (from potentiostat/):  python plot_pre_vs_post.py
Writes to plots/growth_analysis/:
  fig_pre_vs_post_raw.png   one curve per pad; colour = condition, marker = diameter
  fig_pre_vs_post_mean.png  geometric mean |Z| per (condition, diameter), band = min-max
  fig_pre_vs_post_{35,500}um.png  one size each: thin = each pad, thick = geometric mean
Writes to plots/pre_vs_post_by_pad/:
  pad{3..8}_pre_vs_post.png  one pad each, pre vs post, |Z| + phase, shared |Z| limits
Only 35 and 500 um pads (3-8): the 10 um pads (1-2) were not measured post-growth.
Uses one scan per pad: pad 8 post uses the E300 scan (OCP-matched like the other post
pads), consistent with analyze_growth.py.
"""
import glob
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare_eis import load  # noqa: E402

SIZE = {3: 35, 4: 35, 5: 35, 6: 500, 7: 500, 8: 500}
MARK = {35: "s", 500: "^"}
LS = {35: "--", 500: "-"}
C_PRE, C_POST = "#257de0", "#f47230"
INK, INK2, GRID = "#1a1a1a", "#6b6b6b", "#e6e6e6"
SKIP = {"1206_c2_p1_pre_eis_E164", "1207_c1_p8_post_eis_E173_preE"}
SETS = (("1206_eis_unplated_chip2", C_PRE), ("1207_eis_chip1_post_growth", C_POST))

plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.5, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False})



def save(fig, name, folder="growth_analysis"):
    out = HERE / "plots" / folder / name
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out.with_suffix(".png"), dpi=300)
    print(out.with_suffix(".png"))


# runs[(color, size)] = list of (f, |Z|) arrays, one per pad
runs = {}
for folder, color in SETS:
    for fn in sorted(glob.glob(str(HERE / "data" / folder / "*.csv"))):
        stem = Path(fn).stem
        pad = int(stem.split("_p")[1].split("_")[0])
        if stem in SKIP or pad not in SIZE:
            continue
        _, d = load(fn)
        d = d[np.argsort(d[:, 0])]
        runs.setdefault((color, SIZE[pad]), []).append(d[:, [0, 3]])

# --- Figure A: every pad ---
fig, ax = plt.subplots(figsize=(3.5, 2.9))
for (color, size), ds in runs.items():
    for d in ds:
        ax.loglog(d[:, 0], d[:, 1], color=color, lw=1.0, alpha=0.9,
                  marker=MARK[size], ms=2.5, mew=0, markevery=3)
n_pre = sum(len(v) for (c, _), v in runs.items() if c == C_PRE)
n_post = sum(len(v) for (c, _), v in runs.items() if c == C_POST)
ax.set(xlabel="Frequency (Hz)", ylabel="|Z| (Ω)", xlim=(0.08, 1.3e4))
handles = [Line2D([], [], color=C_PRE, lw=1.5, label=f"Pre-growth (n = {n_pre} pads)"),
           Line2D([], [], color=C_POST, lw=1.5, label=f"Post-growth (n = {n_post} pads)")]
handles += [Line2D([], [], color=INK2, marker=MARK[s], ls="", ms=4, mew=0, label=f"{s} µm")
            for s in (35, 500)]
ax.legend(handles=handles, fontsize=7, loc="upper right", handlelength=1.5)
fig.tight_layout()
save(fig, "fig_pre_vs_post_raw")

# --- Figure B: geometric mean per (condition, size), min-max band ---
fig, ax = plt.subplots(figsize=(3.5, 2.9))
handles = []
for color, cond in ((C_PRE, "Pre"), (C_POST, "Post")):
    for size in (35, 500):
        ds = runs[(color, size)]
        f = ds[0][:, 0]
        assert all(np.allclose(d[:, 0], f, rtol=0.01) for d in ds), "frequency grids differ"
        z = np.array([d[:, 1] for d in ds])
        gm = np.exp(np.log(z).mean(0))
        ax.fill_between(f, z.min(0), z.max(0), color=color, alpha=0.15, lw=0)
        ax.loglog(f, gm, color=color, ls=LS[size], lw=1.4,
                  marker=MARK[size], ms=3, mew=0, markevery=3)
        handles.append(Line2D([], [], color=color, ls=LS[size], marker=MARK[size], ms=3.5,
                              mew=0, lw=1.4, label=f"{cond}, {size} µm (n = {len(ds)})"))
ax.set(xlabel="Frequency (Hz)", ylabel="|Z| (Ω)", xlim=(0.08, 1.3e4))
ax.legend(handles=handles, fontsize=7, loc="upper right", handlelength=2.2)
fig.tight_layout()
save(fig, "fig_pre_vs_post_mean")

# --- Figures C/D: one per size, individual pads + geometric mean, shared y-limits ---
allz = np.concatenate([d[:, 1] for ds in runs.values() for d in ds])
ylim = (allz.min() / 1.3, allz.max() * 1.3)
for size in (35, 500):
    fig, ax = plt.subplots(figsize=(3.5, 2.9))
    handles = []
    for color, cond in ((C_PRE, "Pre-growth"), (C_POST, "Post-growth")):
        ds = runs[(color, size)]
        f = ds[0][:, 0]
        z = np.array([d[:, 1] for d in ds])
        for zi in z:
            ax.loglog(f, zi, color=color, lw=0.7, alpha=0.45)
        ax.loglog(f, np.exp(np.log(z).mean(0)), color=color, lw=1.8,
                  marker=MARK[size], ms=3.5, mew=0, markevery=3)
        handles.append(Line2D([], [], color=color, lw=1.8, marker=MARK[size], ms=3.5, mew=0,
                              label=f"{cond} mean (n = {len(ds)})"))
    handles.append(Line2D([], [], color=INK2, lw=0.7, alpha=0.6, label="individual pads"))
    ax.set(xlabel="Frequency (Hz)", ylabel="|Z| (Ω)", xlim=(0.08, 1.3e4), ylim=ylim,
           title=f"{size} µm electrodes")
    ax.legend(handles=handles, fontsize=7, loc="upper right", handlelength=2.0)
    fig.tight_layout()
    save(fig, f"fig_pre_vs_post_{size}um")

# --- Figure E: one figure per pad, pre vs post, |Z| and phase ---
# pre = chip 2, post = chip 1, so these are matched pad positions, not the same electrode
for pad in sorted(SIZE):
    fig, (ax, axp) = plt.subplots(2, 1, figsize=(3.5, 4.0), sharex=True,
                                  gridspec_kw={"height_ratios": [2, 1]})
    for folder, color, cond in ((SETS[0][0], C_PRE, "Pre-growth (chip 2)"),
                                (SETS[1][0], C_POST, "Post-growth (chip 1)")):
        fn = next(f for f in sorted(glob.glob(str(HERE / "data" / folder / f"*_p{pad}_*.csv")))
                  if Path(f).stem not in SKIP)
        _, d = load(fn)
        d = d[np.argsort(d[:, 0])]
        kw = dict(color=color, lw=1.5, marker=MARK[SIZE[pad]], ms=3.5, mew=0, markevery=3)
        ax.loglog(d[:, 0], d[:, 3], label=cond, **kw)
        axp.semilogx(d[:, 0], d[:, 4], **kw)
    ax.set(ylabel="|Z| (Ω)", ylim=ylim, title=f"Pad {pad} ({SIZE[pad]} µm)")
    axp.set(xlabel="Frequency (Hz)", ylabel="Phase (°)", xlim=(0.08, 1.3e4), ylim=(-90, 5))
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    save(fig, f"pad{pad}_pre_vs_post", folder="pre_vs_post_by_pad")

# --- Figure F: repeat scans of pad 1 (10 um), chip 2, pre-growth, 3 min apart ---
fig, ax = plt.subplots(figsize=(3.5, 2.9))
for stem, color, label in (("1206_c2_p1_pre_eis_E164", C_PRE, "Scan 1, 13:11 (E = 164 mV)"),
                           ("1206_c2_p1_pre_eis_E190", "#0f4a96", "Scan 2, 13:14 (E = 190 mV)")):
    _, d = load(HERE / "data" / SETS[0][0] / f"{stem}.csv")
    d = d[np.argsort(d[:, 0])]
    ax.loglog(d[:, 0], d[:, 3], color=color, lw=1.5, marker="o", ms=3, mew=0, label=label)
ax.set(xlabel="Frequency (Hz)", ylabel="|Z| (Ω)", xlim=(0.08, 1.3e4),
       title="Pad 1 (10 µm), pre-growth: repeat scans")
ax.legend(fontsize=7, loc="upper right")
fig.tight_layout()
save(fig, "fig_pad1_pre_repeat")
