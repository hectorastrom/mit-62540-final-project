#!/usr/bin/env python3
"""Compare impedance from two CHI660D EIS CSVs over a frequency range.

Usage:
    python compare_eis.py BEFORE.csv AFTER.csv [--fmin 100] [--fmax 300]

Prints Z', -Z'', |Z| and phase for each file at every measured frequency
in range (matched to the nearest frequency in the second file), plus the
difference and ratio of |Z|, Z' and -Z''. Also shows each file's Init E.
"""
import argparse
import re
import sys


def load(path):
    """Return (init_E or None, rows of [f, Z', Z'', |Z|, phase])."""
    rows, init_e, in_data = [], None, False
    with open(path, errors="ignore") as fh:
        for line in fh:
            if in_data:
                try:
                    vals = [float(x) for x in line.split(",")]
                except ValueError:
                    continue
                if len(vals) >= 5:
                    rows.append(vals[:5])
            elif line.startswith("Freq/Hz"):
                in_data = True
            else:
                m = re.match(r"\s*Init E \(V\)\s*=\s*([-\d.eE+]+)", line)
                if m:
                    init_e = float(m.group(1))
    if not rows:
        sys.exit(f"No data found in {path}")
    return init_e, rows


def nearest(rows, f):
    return min(rows, key=lambda r: abs(r[0] - f))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("before")
    ap.add_argument("after")
    ap.add_argument("--fmin", type=float, default=100.0, help="Hz (default 100)")
    ap.add_argument("--fmax", type=float, default=300.0, help="Hz (default 300)")
    args = ap.parse_args()

    eb, b = load(args.before)
    ea, a = load(args.after)
    print(f"before: {args.before}  (Init E = {eb} V)")
    print(f"after:  {args.after}  (Init E = {ea} V)")
    if eb is not None and ea is not None and eb != ea:
        print(f"WARNING: Init E differs ({eb} vs {ea} V)")

    # Include the nearest measured points just outside the range so the
    # endpoints are covered even if no point lands exactly on fmin/fmax.
    freqs = sorted({r[0] for r in b})
    lo = max([f for f in freqs if f <= args.fmin], default=freqs[0])
    hi = min([f for f in freqs if f >= args.fmax], default=freqs[-1])
    sel = [r for r in b if lo <= r[0] <= hi]
    sel.sort(key=lambda r: -r[0])

    zp, zpp = "Z'", 'Z"'
    cols = ["f(Hz)", "B " + zp, "B -" + zpp, "B |Z|", "B ph",
            "A " + zp, "A -" + zpp, "A |Z|", "A ph",
            "d|Z|", "|Z| x", zp + " x", "-" + zpp + " x"]
    w = [8, 7, 7, 7, 6, 7, 7, 7, 6, 7, 6, 6, 6]
    c = [h.rjust(n) for h, n in zip(cols, w)]
    hdr = (f"{c[0]} | {' '.join(c[1:5])} | {' '.join(c[5:9])} | {' '.join(c[9:])}")
    print("\n" + hdr)
    print("-" * len(hdr))
    for r in sel:
        s = nearest(a, r[0])
        if abs(s[0] - r[0]) / r[0] > 0.05:
            print(f"{r[0]:8.1f} | no matching frequency in after file")
            continue
        print(f"{r[0]:8.1f} | {r[1]:7.0f} {-r[2]:7.0f} {r[3]:7.0f} {r[4]:6.1f} | "
              f"{s[1]:7.0f} {-s[2]:7.0f} {s[3]:7.0f} {s[4]:6.1f} | "
              f"{s[3]-r[3]:7.0f} {r[3]/s[3]:6.1f} {r[1]/s[1]:6.1f} {r[2]/s[2]:6.1f}")
    print("\nB = before, A = after; 'x' columns are before/after ratios. Units: ohm, deg.")


if __name__ == "__main__":
    main()
