#!/usr/bin/env python3
"""Compare CHI660D EIS CSVs: overlay plot plus an impedance table over a frequency range.

Usage:
    python compare_eis.py REF.csv OTHER.csv [OTHER2.csv ...]
        [-l "ref label" -l "other label" ...] [--fmin 100] [--fmax 300]
        [-o out.png] [--no-plot] [--no-table]

Plot:  Nyquist, Bode magnitude and Bode phase, one colour per file, saved to
       plots/overlay_<stems>.png next to this script unless -o is given.
Table: for each OTHER file vs REF (the first file), Z', -Z'', |Z| and phase at every
       REF frequency in [fmin, fmax] (nearest measured points just outside the range are
       included so the endpoints are covered), plus the |Z| difference and REF/OTHER ratios.
       Warns if Init E differs. Labels default to "<stem> (E=<Init E> V)".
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


def plot(runs, out, title="EIS overlay", note=None):
    fig, (ax_n, ax_m, ax_p) = plt.subplots(1, 3, figsize=(15, 4.5))
    for i, (label, _, d) in enumerate(runs):
        kw = dict(marker="o", ms=3, lw=1, color=f"C{i}", label=label)
        ax_n.plot(d[:, 1], -d[:, 2], **kw)
        ax_m.loglog(d[:, 0], d[:, 3], **kw)
        ax_p.semilogx(d[:, 0], d[:, 4], **kw)
    ax_n.set(title="Nyquist", xlabel="Z' (Ω)", ylabel="-Z'' (Ω)")
    ax_n.set_aspect("equal", adjustable="datalim")
    ax_m.set(title="Bode magnitude", xlabel="Frequency (Hz)", ylabel="|Z| (Ω)")
    ax_p.set(title="Bode phase", xlabel="Frequency (Hz)", ylabel="Phase (deg)")
    for ax in (ax_n, ax_m, ax_p):
        ax.grid(True, which="both", alpha=0.3)
    ax_m.legend(fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    if note:
        fig.subplots_adjust(bottom=0.2)
        fig.text(0.5, 0.01, note, ha="center", va="bottom", fontsize=9, style="italic")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200)
    print(out)


def table(ref, other, fmin, fmax):
    (lr, er, r), (lo, eo, o) = ref, other
    print(f"\nREF  {lr}\nvs   {lo}")
    if er is not None and eo is not None and er != eo:
        print(f"WARNING: Init E differs ({er} vs {eo} V)")
    freqs = np.unique(r[:, 0])
    lo_f = freqs[freqs <= fmin].max() if (freqs <= fmin).any() else freqs.min()
    hi_f = freqs[freqs >= fmax].min() if (freqs >= fmax).any() else freqs.max()
    sel = r[(r[:, 0] >= lo_f) & (r[:, 0] <= hi_f)]
    sel = sel[np.argsort(-sel[:, 0])]

    zp, zpp = "Z'", 'Z"'
    cols = ["f(Hz)", "R " + zp, "R -" + zpp, "R |Z|", "R ph",
            "O " + zp, "O -" + zpp, "O |Z|", "O ph",
            "d|Z|", "|Z| x", zp + " x", "-" + zpp + " x"]
    w = [8, 7, 7, 7, 6, 7, 7, 7, 6, 7, 6, 6, 6]
    c = [h.rjust(n) for h, n in zip(cols, w)]
    hdr = f"{c[0]} | {' '.join(c[1:5])} | {' '.join(c[5:9])} | {' '.join(c[9:])}"
    print(hdr)
    print("-" * len(hdr))
    for a in sel:
        b = o[np.argmin(np.abs(o[:, 0] - a[0]))]
        if abs(b[0] - a[0]) / a[0] > 0.05:
            print(f"{a[0]:8.1f} | no matching frequency in OTHER file")
            continue
        print(f"{a[0]:8.1f} | {a[1]:7.0f} {-a[2]:7.0f} {a[3]:7.0f} {a[4]:6.1f} | "
              f"{b[1]:7.0f} {-b[2]:7.0f} {b[3]:7.0f} {b[4]:6.1f} | "
              f"{b[3]-a[3]:7.0f} {a[3]/b[3]:6.1f} {a[1]/b[1]:6.1f} {a[2]/b[2]:6.1f}")
    print("R = REF, O = OTHER; 'x' columns are REF/OTHER ratios. Units: ohm, deg.")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csvs", nargs="+", help="REF first, then one or more files to compare")
    ap.add_argument("-l", "--label", action="append", default=[],
                    help="legend label; repeat once per file, in order")
    ap.add_argument("--fmin", type=float, default=100.0, help="Hz (default 100)")
    ap.add_argument("--fmax", type=float, default=300.0, help="Hz (default 300)")
    ap.add_argument("-o", "--out", help="output PNG path")
    ap.add_argument("--title", default="EIS overlay", help="figure title")
    ap.add_argument("--note", help="footnote under the plot")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--no-table", action="store_true")
    args = ap.parse_args()

    runs = []
    for i, p in enumerate(args.csvs):
        e, d = load(p)
        stem = Path(p).stem
        label = args.label[i] if i < len(args.label) else (
            f"{stem} (E={e} V)" if e is not None else stem)
        runs.append((label, e, d))

    if not args.no_table:
        if len(runs) < 2:
            raise SystemExit("Table needs at least two files (use --no-table to just plot).")
        for other in runs[1:]:
            table(runs[0], other, args.fmin, args.fmax)
    if not args.no_plot:
        out = Path(args.out) if args.out else (
            Path(__file__).resolve().parent / "plots"
            / f"overlay_{'_'.join(Path(p).stem for p in args.csvs)}.png")
        plot(runs, out, args.title, args.note)


if __name__ == "__main__":
    main()
