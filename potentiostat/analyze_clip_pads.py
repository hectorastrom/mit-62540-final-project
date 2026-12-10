#!/usr/bin/env python3
"""average *_clip EIS runs per pad and compare flat (pre-growth) vs growth (post-growth) pads."""
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compare_eis import load

folder = Path(sys.argv[1] if len(sys.argv) > 1 else "data/eis_debug_12_9")
out = Path("plots") / folder.name
out.mkdir(parents=True, exist_ok=True)

# group runs by (chip, pad, state)
groups = defaultdict(list)
for f in sorted(folder.glob("*_clip.csv")):
    m = re.match(r"(chip\d)_(pad\d)_(\w+?)_(\d+mV)_run(\d+)", f.name)
    chip, pad, state, amp, run = m.groups()
    groups[(chip, pad, state)].append((run, load(f)[1]))

# common log-spaced grid over the freq range shared by all runs
fmin = max(d[:, 0].min() for g in groups.values() for _, d in g)
fmax = min(d[:, 0].max() for g in groups.values() for _, d in g)
grid = np.logspace(np.log10(fmin), np.log10(fmax), 40)

def interp(d):
    # interpolate z' and z'' in log-f (data is descending in f)
    o = np.argsort(d[:, 0])
    lf = np.log10(d[o, 0])
    return np.interp(np.log10(grid), lf, d[o, 1]) + 1j * np.interp(np.log10(grid), lf, d[o, 2])

stats = {}
for k, runs in groups.items():
    Z = np.array([interp(d) for _, d in runs])
    mag = np.abs(Z)
    mean = Z.mean(0)
    # spread of |Z| across runs, as fractional std (nan for n=1)
    cv = mag.std(0, ddof=1) / mag.mean(0) if len(runs) > 1 else np.full(len(grid), np.nan)
    stats[k] = dict(Z=mean, n=len(runs), cv=cv, runs=[r for r, _ in runs], mag=mag)

fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for i, (k, s) in enumerate(stats.items()):
    chip, pad, state = k
    lab = f"{chip} {pad} {state} (n={s['n']}, runs {','.join(s['runs'])})"
    ls = "--" if state == "flat" else "-"
    c = f"C{i}"
    for m in s["mag"]:
        ax[1].loglog(grid, m, color=c, alpha=0.2, lw=0.8)
    ax[0].plot(s["Z"].real, -s["Z"].imag, ls, marker="o", ms=3, color=c, label=lab)
    ax[1].loglog(grid, np.abs(s["Z"]), ls, color=c, label=lab)
    ax[2].semilogx(grid, np.degrees(np.angle(s["Z"])), ls, color=c, label=lab)
ax[0].set(title="Nyquist (mean)", xlabel="Z' (Ω)", ylabel="-Z'' (Ω)")
ax[1].set(title="|Z| (mean bold, runs faint)", xlabel="f (Hz)", ylabel="|Z| (Ω)")
ax[2].set(title="phase", xlabel="f (Hz)", ylabel="deg")
ax[0].legend(fontsize=7)
for a in ax:
    a.grid(alpha=0.3, which="both")
fig.suptitle("clip EIS, 10 mV: pad-averaged, flat (dashed, pre) vs growth (solid, post)")
fig.tight_layout()
fig.savefig(out / "clip_pad_avg.png", dpi=150)

# table at selected freqs
sel = [1000, 300, 100, 10, 1]
print(f"grid {fmin:.3g}-{fmax:.3g} Hz\n")
print(f"{'group':28s}" + "".join(f"|Z|@{f}Hz".rjust(13) for f in sel) + "   run-to-run cv@100Hz")
for k, s in stats.items():
    row = "".join(f"{np.abs(s['Z'][np.argmin(abs(grid - f))]):13.3g}" for f in sel)
    cv = s["cv"][np.argmin(abs(grid - 100))]
    print(f"{' '.join(k)+' n='+str(s['n']):28s}{row}   {cv:.1%}")
flat = stats[("chip2", "pad6", "flat")]
print("\nratio flat/growth |Z| (>1 = growth lower impedance):")
for k, s in stats.items():
    if k[2] == "growth":
        r = np.abs(flat["Z"]) / np.abs(s["Z"])
        print(f"{' '.join(k):28s}" + "".join(f"{r[np.argmin(abs(grid - f))]:13.2f}" for f in sel))
