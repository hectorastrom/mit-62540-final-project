#!/usr/bin/env python3
"""Overlay EIS spectra from several CHI660D CSVs on one figure.

Usage:
    python overlay_eis.py A.csv B.csv [C.csv ...] [-l "label A" -l "label B" ...] [-o out.png]

Draws Nyquist, Bode magnitude and Bode phase with one colour per file.
Labels default to "<file stem> (E=<Init E> V)". Output defaults to
plots/overlay_<stems joined by _>.png next to this script.
"""
import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    """Return (init_E or None, array of [f, Z', Z'', |Z|, phase])."""
    init_e, rows, in_data = None, [], False
    for line in Path(path).read_text(errors="replace").splitlines():
        if in_data:
            try:
                v = [float(x) for x in line.split(",")]
            except ValueError:
                continue
            if len(v) >= 5:
                rows.append(v[:5])
        elif line.startswith("Freq/Hz"):
            in_data = True
        else:
            m = re.match(r"\s*Init E \(V\)\s*=\s*([-\d.eE+]+)", line)
            if m:
                init_e = float(m.group(1))
    if not rows:
        raise SystemExit(f"No data found in {path}")
    return init_e, np.array(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csvs", nargs="+")
    ap.add_argument("-l", "--label", action="append", default=[],
                    help="legend label; repeat once per file, in order")
    ap.add_argument("-o", "--out", help="output PNG path")
    args = ap.parse_args()

    fig, (ax_n, ax_m, ax_p) = plt.subplots(1, 3, figsize=(15, 4.5))
    stems = []
    for i, p in enumerate(args.csvs):
        e, d = load(p)
        stem = Path(p).stem
        stems.append(stem)
        label = args.label[i] if i < len(args.label) else (
            f"{stem} (E={e} V)" if e is not None else stem)
        c = f"C{i}"
        ax_n.plot(d[:, 1], -d[:, 2], "o-", ms=3, lw=1, color=c, label=label)
        ax_m.loglog(d[:, 0], d[:, 3], "o-", ms=3, lw=1, color=c, label=label)
        ax_p.semilogx(d[:, 0], d[:, 4], "o-", ms=3, lw=1, color=c, label=label)

    ax_n.set(title="Nyquist", xlabel="Z' (Ω)", ylabel="-Z'' (Ω)")
    ax_n.set_aspect("equal", adjustable="datalim")
    ax_m.set(title="Bode magnitude", xlabel="Frequency (Hz)", ylabel="|Z| (Ω)")
    ax_p.set(title="Bode phase", xlabel="Frequency (Hz)", ylabel="Phase (deg)")
    for ax in (ax_n, ax_m, ax_p):
        ax.grid(True, which="both", alpha=0.3)
    ax_m.legend(fontsize=8)
    fig.suptitle("EIS overlay")
    fig.tight_layout()

    out = Path(args.out) if args.out else (
        Path(__file__).resolve().parent / "plots" / f"overlay_{'_'.join(stems)}.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200)
    print(out)


if __name__ == "__main__":
    main()
