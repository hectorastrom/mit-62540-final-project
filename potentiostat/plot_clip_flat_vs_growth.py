#!/usr/bin/env python3
"""one png per pad that has both flat and growth _clip eis data in a folder."""
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from compare_eis import load

folder = Path(sys.argv[1] if len(sys.argv) > 1 else "data/eis_debug_12_9")
out = Path("plots") / folder.name
out.mkdir(parents=True, exist_ok=True)

pads = defaultdict(list)  # pad -> [(chip, state, run, data)]
for f in sorted(folder.glob("*_clip.csv")):
    chip, pad, state, _, run = re.match(r"(chip\d)_(pad\d)_(\w+?)_(\d+mV)_run(\d+)", f.name).groups()
    pads[pad].append((chip, state, run, load(f)[1]))

for pad, items in pads.items():
    if {s for _, s, _, _ in items} != {"flat", "growth"}:
        print(f"skip {pad}: only {sorted({s for _, s, _, _ in items})}")
        continue
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(15, 4.5))
    for chip, state, run, d in items:
        c = "tab:blue" if state == "flat" else "tab:red"
        ls = "-" if run == items[0][2] or state == "growth" else "--"
        kw = dict(color=c, ls=ls, marker="o", ms=3, label=f"{state} ({chip}, run{run})")
        a1.loglog(d[:, 0], d[:, 3], **kw)
        a2.semilogx(d[:, 0], d[:, 4], **kw)
        a3.loglog(d[:, 1], -d[:, 2], **kw)
    a1.set(title=f"{pad}: |Z|", xlabel="f (Hz)", ylabel="|Z| (Ω)")
    a2.set(title="phase", xlabel="f (Hz)", ylabel="deg")
    a3.set(title="Nyquist (log)", xlabel="Z' (Ω)", ylabel="-Z'' (Ω)")
    a1.legend(fontsize=8)
    for a in (a1, a2, a3):
        a.grid(alpha=0.3, which="both")
    fig.suptitle(f"{pad} clip, 10 mV: flat (blue) vs growth (red)")
    fig.tight_layout()
    fig.savefig(out / f"clip_{pad}_flat_vs_growth.png", dpi=130)
    print("saved", out / f"clip_{pad}_flat_vs_growth.png")
