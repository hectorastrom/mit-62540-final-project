#!/usr/bin/env python3
"""Plot CHI660D CSV exports.

Usage:
    python plot_echem.py FOLDER               # every CSV in FOLDER -> plots/FOLDER_NAME/
    python plot_echem.py FILE.csv [chrono|eis] # -> plots/<parent folder name>/
    A bare name also works if unique under data/ (extension optional), e.g.
    python plot_echem.py 1207_c1_p7_post_eis_E290
    (type is auto-detected from the CSV header; -o sets the root, default plots/)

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


def run_folder(folder, root):
    folder = Path(folder).resolve()
    csvs = sorted(folder.glob("*.csv"))
    if not csvs:
        sys.exit(f"No CSV files in {folder}")
    outdir = Path(root) / folder.name
    for p in csvs:
        try:
            run(p, detect_type(p), outdir)
        except Exception as e:  # keep going if one file is odd
            print(f"SKIP {p.name}: {e}", file=sys.stderr)


def resolve(arg, ap):
    """Accept a real path, or a bare name (with or without .csv) found under data/."""
    p = Path(arg)
    if p.exists():
        return p
    data = Path(__file__).resolve().parent / "data"
    name = p.name[:-4] if p.name.lower().endswith(".csv") else p.name
    hits = [h for h in data.rglob("*")
            if (h.is_dir() and h.name == name) or (h.is_file() and h.suffix == ".csv" and h.stem == name)]
    if len(hits) == 1:
        return hits[0]
    ap.error(f"{arg} not found" if not hits else
             f"{arg} is ambiguous: " + ", ".join(str(h.relative_to(data)) for h in hits))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", help="CSV file or folder of CSVs")
    ap.add_argument("type", nargs="?", choices=list(PLOTTERS),
                    help="chrono or eis (files only; auto-detected if omitted)")
    ap.add_argument("-o", "--outroot", default=str(Path(__file__).resolve().parent / "plots"),
                    help="root output dir (default: plots/ next to this script)")
    a = ap.parse_args()

    p = resolve(a.path, ap)
    if p.is_dir():
        run_folder(p, a.outroot)
    elif p.is_file():
        run(p, a.type or detect_type(p), Path(a.outroot) / p.resolve().parent.name)
    else:
        ap.error(f"{p} not found")


if __name__ == "__main__":
    sys.exit(main())
