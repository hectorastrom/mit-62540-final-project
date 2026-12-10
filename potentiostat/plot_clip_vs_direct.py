#!/usr/bin/env python3
"""per chip/pad overlay of clip vs direct (and direct_tape) eis, one png per pad that has both."""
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
pads = defaultdict(list)
for f in sorted(folder.glob("*.csv")):
    m = re.match(r"(chip\d)_(pad\d)_(\w+?)_(\d+)mV_run(\d+)(.*)\.csv", f.name, re.I)
    if not m:
        continue
    chip, pad, state, amp, run, tag = m.groups()
    meth = "clip" if tag == "_clip" else "direct_tape" if "direct_tape" in tag else "direct" if "direct" in tag else None
    if meth:
        pads[(chip, pad, state)].append((meth, amp, run, load(f)[1]))

col = {"clip": "tab:red", "direct": "tab:blue", "direct_tape": "tab:green"}
for (chip, pad, state), items in pads.items():
    if "clip" not in {i[0] for i in items} or len({i[0] for i in items}) < 2:
        print("skip", chip, pad, state)
        continue
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    for meth, amp, run, d in items:
        ls = "-" if meth == "clip" else "--" if amp == "100" else ":"
        kw = dict(color=col[meth], ls=ls, marker="o", ms=2.5, lw=1.2, label=f"{meth} {amp}mV run{run}")
        ax[0].loglog(d[:, 0], d[:, 3], **kw)
        ax[1].semilogx(d[:, 0], d[:, 4], **kw)
        ax[2].loglog(d[:, 1], -d[:, 2], **kw)
    ax[0].set(title="|Z|", xlabel="f (Hz)", ylabel="Ω")
    ax[1].set(title="phase", xlabel="f (Hz)", ylabel="deg")
    ax[2].set(title="Nyquist (log)", xlabel="Z' (Ω)", ylabel="-Z'' (Ω)")
    ax[0].legend(fontsize=7)
    for a in ax:
        a.grid(alpha=0.3, which="both")
    fig.suptitle(f"{chip} {pad} {state}: clip (red) vs direct (blue) vs direct_tape (green)")
    fig.tight_layout()
    p = out / f"clip_vs_direct_{chip}_{pad}_{state}.png"
    fig.savefig(p, dpi=130)
    print("saved", p)
