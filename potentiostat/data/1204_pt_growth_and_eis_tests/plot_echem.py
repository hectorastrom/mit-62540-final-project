#!/usr/bin/env python3
"""Plot CHI660D CSV exports.

Usage:
    python plot_echem.py FILE.csv chrono|eis [-o plots]
    python plot_echem.py --all [-o plots]     # every CSV in the script's folder,
                                              # type auto-detected from header

chrono: current vs. time (top) and potential vs. time (bottom).
        The CSV holds only time/current; the potential is the held
        "Init E (V)" from the header, drawn as a constant line.
eis:    Nyquist (Z' vs -Z''), Bode magnitude, and Bode phase.
"""
import argparse
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_csv(path):
    """Return (header_params: dict, data: ndarray) from a CHI export."""
    params, rows = {}, []
    for line in Path(path).read_text(errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        parts = [p.strip() for p in line.split(",")]
        try:
            rows.append([float(p) for p in parts])
            continue
        except ValueError:
            pass
        m = re.match(r"^(.+?)\s*=\s*(.+)$", line)
        if m:
            params[m.group(1).strip()] = m.group(2).strip()
    return params, np.array(rows)


def detect_type(path):
    head = Path(path).read_text(errors="replace")[:300].lower()
    if "impedance" in head:
        return "eis"
    if "chronoamperometry" in head:
        return "chrono"
    raise ValueError(f"Cannot detect type of {path}")


def plot_chrono(path, out):
    params, d = read_csv(path)
    t, i = d[:, 0], d[:, 1]
    e = float(params.get("Init E (V)", "nan"))

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    a1.plot(t, i * 1e3, lw=1.2)
    a1.set_ylabel("Current (mA)")
    a2.plot([t[0], t[-1]], [e, e], lw=1.2, color="tab:red")
    a2.set_ylabel("Potential (V)")
    a2.set_xlabel("Time (s)")
    pad = 0.05 if np.isfinite(e) else 1
    a2.set_ylim(e - pad, e + pad)
    for a in (a1, a2):
        a.grid(alpha=0.3)
    fig.suptitle(f"{Path(path).stem}  (chronoamperometry, E = {e:g} V)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_eis(path, out):
    params, d = read_csv(path)
    f, zr, zi, zmag, phase = d.T

    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(15, 4.5))
    a1.plot(zr, -zi, "o-", ms=3, lw=1)
    a1.set_xlabel("Z' (Ω)")
    a1.set_ylabel("-Z'' (Ω)")
    a1.set_title("Nyquist")
    a1.set_aspect("equal", adjustable="datalim")

    a2.loglog(f, zmag, "o-", ms=3, lw=1)
    a2.set_xlabel("Frequency (Hz)")
    a2.set_ylabel("|Z| (Ω)")
    a2.set_title("Bode magnitude")

    a3.semilogx(f, phase, "o-", ms=3, lw=1, color="tab:red")
    a3.set_xlabel("Frequency (Hz)")
    a3.set_ylabel("Phase (deg)")
    a3.set_title("Bode phase")

    for a in (a1, a2, a3):
        a.grid(alpha=0.3, which="both")
    fig.suptitle(f"{Path(path).stem}  (EIS, E = {params.get('Init E (V)', '?')} V, "
                 f"amp = {params.get('Amplitude (V)', '?')} V)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


PLOTTERS = {"chrono": plot_chrono, "eis": plot_eis}


def run(path, kind, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{Path(path).stem.replace(' ', '_')}.png"
    PLOTTERS[kind](path, out)
    print(f"{path} [{kind}] -> {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", nargs="?", help="CSV file")
    ap.add_argument("type", nargs="?", choices=list(PLOTTERS), help="chrono or eis")
    ap.add_argument("-o", "--outdir", default="plots")
    ap.add_argument("--all", action="store_true",
                    help="plot every CSV next to this script (type auto-detected)")
    a = ap.parse_args()

    if a.all:
        for p in sorted(Path(__file__).resolve().parent.glob("*.csv")):
            run(p, detect_type(p), a.outdir)
    elif a.file and a.type:
        run(a.file, a.type, a.outdir)
    else:
        ap.error("give FILE and TYPE, or --all")


if __name__ == "__main__":
    sys.exit(main())
