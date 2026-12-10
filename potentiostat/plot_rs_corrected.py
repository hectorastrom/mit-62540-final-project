#!/usr/bin/env python3
"""overlay eis runs with series resistance removed (z' at f_ref subtracted from each curve)."""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compare_eis import load

d = Path("data/eis_debug_12_9")
runs = [("pad6 flat run3", "chip2_pad6_flat_10mV_run3_clip.csv"),
        ("pad7 growth run7", "chip2_pad7_growth_10mV_run7_clip.csv"),
        ("pad7 growth run8", "chip2_pad7_growth_10mV_run8_clip.csv")]
fref = 1e4  # highest freq shared by all runs

fig, ax = plt.subplots(2, 3, figsize=(15, 8))
for i, (lab, fn) in enumerate(runs):
    x = load(d / fn)[1]
    o = np.argsort(x[:, 0])
    f, zr, zi = x[o, 0], x[o, 1], x[o, 2]
    rs = np.interp(np.log10(fref), np.log10(f), zr)  # z' at fref ~ rs + small elec term
    for row, off in ((0, 0.0), (1, rs)):
        z = (zr - off) + 1j * zi
        m = f <= fref * 1.01  # compare over shared range only
        kw = dict(color=f"C{i}", marker="o", ms=3, label=f"{lab}" + (f" (Rs={rs:.0f} Ω)" if row else ""))
        ax[row, 0].plot(z.real[m], -z.imag[m], **kw)
        ax[row, 1].loglog(f[m], np.abs(z)[m], **kw)
        ax[row, 2].semilogx(f[m], np.degrees(np.angle(z))[m], **kw)
for row, t in ((0, "raw"), (1, f"Z' shifted by Z'({fref:.0f} Hz)")):
    ax[row, 0].set(title=f"Nyquist, {t}", xlabel="Z' (Ω)", ylabel="-Z'' (Ω)")
    ax[row, 1].set(title="|Z|", xlabel="f (Hz)", ylabel="Ω")
    ax[row, 2].set(title="phase", xlabel="f (Hz)", ylabel="deg")
    ax[row, 0].legend(fontsize=7)
    for a in ax[row]:
        a.grid(alpha=0.3, which="both")
fig.tight_layout()
out = Path("plots/eis_debug_12_9/clip_rs_corrected.png")
fig.savefig(out, dpi=130)
print(out)
