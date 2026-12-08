#!/usr/bin/env python3
"""Pre- vs post-growth EIS analysis: chip 2 unplated (12/06) vs chip 1 after Pt growth (12/07).

Usage (from potentiostat/):
    python analyze_growth.py            # needs numpy, scipy, matplotlib
Writes figures to plots/growth_analysis/ and prints tables to stdout.

What it does
1. Loads every EIS file in the two folders.
2. Fits each spectrum to  Cp || (Rs + CPE || Rct):
     Rs  = series resistance (solution + trace + contact)
     CPE = interface, Z = 1/(Q (jw)^n). Q scales with electrochemically active area.
     Rct = charge-transfer (faradaic) resistance
     Cp  = stray capacitance across the cell/cables (shapes only the top decade)
   Residuals are relative (Z_fit - Z)/|Z|, so all decades weigh the same.
3. Splits |Z| into Rs and the interface Z_int = Z - Rs, and compares pre vs post
   at 10 Hz, 100 Hz and 1 kHz.
4. Thermal (Johnson) noise from Re(Z) via v_rms^2 = 4kT * integral Re Z df, per band,
   for total Z and for the interface alone.
5. Stats on log Q: permutation test across pads and a sign test over matched pads.
   Caveat: the chip is the experimental unit (n = 1 per condition), so these
   compare these two chips, not growth vs no growth in general.
"""
import glob
import itertools
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare_eis import load  # noqa: E402

OUT = HERE / "plots" / "growth_analysis"
PRE_DIR, POST_DIR = "1206_eis_unplated_chip2", "1207_eis_chip1_post_growth"
SIZE = {1: 10, 2: 10, 3: 35, 4: 35, 5: 35, 6: 500, 7: 500, 8: 500}  # um diameter
MARK = {10: "o", 35: "s", 500: "^"}
C_PRE, C_POST = "#257de0", "#f47230"
INK, INK2, GRID = "#1a1a1a", "#6b6b6b", "#e6e6e6"
kT4 = 4 * 1.380649e-23 * 298.15
BANDS = {"LFP/ECoG 1-300 Hz": (1, 300), "high-gamma 70-200 Hz": (70, 200),
         "spike 300-5000 Hz": (300, 5000)}

plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
                     "axes.spines.right": False, "lines.linewidth": 1.5,
                     "legend.frameon": False})


# ---------- model ----------
def z_model(p, w):
    rs, q, n, rct, cp = np.exp(p[0]), np.exp(p[1]), p[2], np.exp(p[3]), np.exp(p[4])
    z = rs + 1 / (q * (1j * w) ** n + 1 / rct)
    return 1 / (1 / z + 1j * w * cp)


def fit(d):
    w, z = 2 * np.pi * d[:, 0], d[:, 1] + 1j * d[:, 2]

    def res(p):
        e = (z_model(p, w) - z) / np.abs(z)
        return np.r_[e.real, e.imag]

    lb = [np.log(1), np.log(1e-9), 0.3, np.log(10), np.log(1e-13)]
    ub = [np.log(1e6), np.log(1e-1), 1.0, np.log(1e9), np.log(1e-6)]
    best = None
    for rs0, q0, n0 in itertools.product((100, 1e3, 5e3), (1e-6, 1e-5, 1e-4), (0.6, 0.85)):
        p0 = [np.log(rs0), np.log(q0), n0, np.log(1e6), np.log(1e-9)]
        s = least_squares(res, p0, bounds=(lb, ub))
        if best is None or s.cost < best.cost:
            best = s
    p = best.x
    return dict(Rs=np.exp(p[0]), Q=np.exp(p[1]), n=p[2], Rct=np.exp(p[3]), Cp=np.exp(p[4]),
                rms=np.sqrt(np.mean(best.fun ** 2)), p=p)


def z_int(r, f):
    """Interface-only impedance from the fit (CPE || Rct), no Rs, no Cp."""
    w = 2 * np.pi * f
    return 1 / (r["Q"] * (1j * w) ** r["n"] + 1 / r["Rct"])


def noise_uv(re_z_fn, f0, f1):
    f = np.logspace(np.log10(f0), np.log10(f1), 2000)
    return np.sqrt(kT4 * np.trapezoid(re_z_fn(f), f)) * 1e6


# ---------- load + fit ----------
runs = []
for folder, state in ((PRE_DIR, "pre"), (POST_DIR, "post")):
    for fn in sorted(glob.glob(str(HERE / "data" / folder / "*.csv"))):
        stem = Path(fn).stem
        e, d = load(fn)
        d = d[np.argsort(d[:, 0])]
        pad = int(stem.split("_p")[1].split("_")[0])
        r = fit(d)
        runs.append(dict(stem=stem, state=state, pad=pad, size=SIZE[pad], E=e, d=d, **r))

# One run per pad for the comparison: pad 1 pre has two scans (keep the later one, E190,
# which is also closer to the other pre OCPs). Pad 8 post has two; keep the E300 one
# (OCP-matched like every other post pad) and use E173 as a bias control.
SKIP = {"1206_c2_p1_pre_eis_E164", "1207_c1_p8_post_eis_E173_preE"}
main = [r for r in runs if r["stem"] not in SKIP]
pre = {r["pad"]: r for r in main if r["state"] == "pre"}
post = {r["pad"]: r for r in main if r["state"] == "post"}
by_stem = {r["stem"]: r for r in runs}


def at(r, f):
    d = r["d"]
    return d[np.argmin(np.abs(np.log(d[:, 0] / f)))]


# ---------- tables ----------
print("\n=== Fits:  Cp || (Rs + CPE || Rct) ===")
print(f"{'file':32s} {'size':>5s} {'E(V)':>6s} {'Rs(ohm)':>8s} {'Q(uF s^n-1)':>11s} {'n':>5s} "
      f"{'Rct(ohm)':>9s} {'Cp(nF)':>7s} {'fit rms':>7s}")
for r in runs:
    rct = f"{r['Rct']:9.2g}" if r["Rct"] < 5e8 else "     open"
    print(f"{r['stem']:32s} {r['size']:4d}u {r['E']:6.3f} {r['Rs']:8.0f} {r['Q']*1e6:11.2f} "
          f"{r['n']:5.3f} {rct} {r['Cp']*1e9:7.2f} {r['rms']*100:6.1f}%")

qpre = np.array([r["Q"] for r in pre.values()])
qpost = np.array([r["Q"] for r in post.values()])
npre = np.array([r["n"] for r in pre.values()])
npost = np.array([r["n"] for r in post.values()])
print(f"\nQ pre  (pads 1-8, n={len(qpre)}): mean {qpre.mean()*1e6:.2f} uF s^(n-1), "
      f"CV {qpre.std(ddof=1)/qpre.mean()*100:.1f}%")
print(f"Q post (pads 3-8, n={len(qpost)}): mean {qpost.mean()*1e6:.2f}, "
      f"CV {qpost.std(ddof=1)/qpost.mean()*100:.1f}%")
print(f"Q ratio post/pre (geo-mean): {np.exp(np.log(qpost).mean()-np.log(qpre).mean()):.2f}x")
print(f"n pre {npre.mean():.3f} +/- {npre.std(ddof=1):.3f}   n post {npost.mean():.3f} +/- "
      f"{npost.std(ddof=1):.3f}")
for s in (10, 35, 500):
    a = [r["Q"] * 1e6 for r in pre.values() if r["size"] == s]
    b = [r["Q"] * 1e6 for r in post.values() if r["size"] == s]
    print(f"  {s:3d} um: Q pre {np.round(a, 2)}  post {np.round(b, 2)}")

# permutation test on log Q, all pads
lq = np.log(np.r_[qpre, qpost])
obs = np.log(qpost).mean() - np.log(qpre).mean()
k = len(qpost)
diffs = [lq[list(c)].mean() - np.delete(lq, list(c)).mean()
         for c in itertools.combinations(range(len(lq)), k)]
p_perm = np.mean(np.abs(diffs) >= abs(obs) - 1e-12)
matched = sorted(set(pre) & set(post))
ratios = np.array([post[p]["Q"] / pre[p]["Q"] for p in matched])
p_sign = 2 * 0.5 ** len(matched) if (ratios > 1).all() or (ratios < 1).all() else np.nan
print(f"Exact permutation test on log Q ({len(qpre)} pre vs {k} post): p = {p_perm:.4f}")
print(f"Matched pads {matched}: Q post/pre = {np.round(ratios, 2)}, sign test p = {p_sign:.4f}")

print("\n=== Controls ===")
a, b = by_stem["1206_c2_p1_pre_eis_E164"], by_stem["1206_c2_p1_pre_eis_E190"]
print(f"Repeat scan, pad 1 pre, 3 min apart (E 164 -> 190 mV): Q {a['Q']*1e6:.2f} -> "
      f"{b['Q']*1e6:.2f} ({(b['Q']/a['Q']-1)*100:+.1f}%), Rs {a['Rs']:.0f} -> {b['Rs']:.0f} "
      f"({(b['Rs']/a['Rs']-1)*100:+.0f}%)")
a, b = by_stem["1207_c1_p8_post_eis_E300_sem"], by_stem["1207_c1_p8_post_eis_E173_preE"]
print(f"Bias control, pad 8 post (E 300 -> 173 mV, 15 min apart): Q {a['Q']*1e6:.2f} -> "
      f"{b['Q']*1e6:.2f} ({(b['Q']/a['Q']-1)*100:+.1f}%), Rs {a['Rs']:.0f} -> {b['Rs']:.0f}, "
      f"Rct {a['Rct']:.2g} -> {b['Rct']:.2g}")

print("\n=== |Z| by pad: raw total vs interface only (Rs removed) ===")
print(f"{'pad':>3s} {'size':>5s} {'f(Hz)':>6s} | {'|Z| pre':>8s} {'|Z| post':>8s} {'pre/post':>8s} | "
      f"{'Zint pre':>8s} {'Zint post':>9s} {'pre/post':>8s}")
for p in matched:
    for f in (10, 100, 1000):
        zp, zq = at(pre[p], f)[3], at(post[p], f)[3]
        ip, iq = abs(z_int(pre[p], f)), abs(z_int(post[p], f))
        print(f"{p:3d} {SIZE[p]:4d}u {f:6d} | {zp:8.0f} {zq:8.0f} {zp/zq:8.2f} | "
              f"{ip:8.0f} {iq:9.0f} {ip/iq:8.2f}")

print("\n=== Rs (series, ohm) by pad ===")
for p in range(1, 9):
    s = f"{pre[p]['Rs']:7.0f}" if p in pre else "      -"
    t = f"{post[p]['Rs']:7.0f}" if p in post else "      -"
    print(f"pad {p} ({SIZE[p]:3d} um): pre {s}   post {t}")

print("\n=== Johnson noise, uV rms (total Z from fit | interface only) ===")
noise = {}
for name, (f0, f1) in BANDS.items():
    print(name)
    for p in matched:
        row = []
        for r in (pre[p], post[p]):
            tot = noise_uv(lambda f, r=r: z_model(r["p"], 2 * np.pi * f).real, f0, f1)
            itf = noise_uv(lambda f, r=r: z_int(r, f).real, f0, f1)
            row += [tot, itf]
        noise[(name, p)] = row
        print(f"  pad {p} ({SIZE[p]:3d}u): pre {row[0]:.3f} | {row[1]:.3f}   post {row[2]:.3f} | "
              f"{row[3]:.3f}   interface SNR gain {20*np.log10(row[1]/row[3]):+.1f} dB, "
              f"total {20*np.log10(row[0]/row[2]):+.1f} dB")

print("\n=== Apparent electrode area implied by Q ===")
for cdl in (20e-6, 60e-6):
    print(f"if smooth Pt ~{cdl*1e6:.0f} uF/cm^2: pre Q -> {qpre.mean()/cdl:.3f} cm^2; "
          f"geometric areas: 10um {np.pi*(5e-4)**2:.1e}, 35um {np.pi*(17.5e-4)**2:.1e}, "
          f"500um {np.pi*(250e-4)**2:.1e} cm^2")

# ---------- figures ----------
OUT.mkdir(parents=True, exist_ok=True)


def label_runs(ax):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=C_PRE, label="pre-growth (chip 2, 12/06)"),
         Line2D([], [], color=C_POST, label="post-growth (chip 1, 12/07)")]
    h += [Line2D([], [], color=INK2, marker=MARK[s], ls="", ms=6, label=f"{s} µm")
          for s in (10, 35, 500)]
    ax.legend(handles=h, fontsize=8, loc="best")


# Fig 1: raw Bode
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
for r in main:
    c = C_PRE if r["state"] == "pre" else C_POST
    d = r["d"]
    a1.loglog(d[:, 0], d[:, 3], color=c, marker=MARK[r["size"]], ms=3.5, lw=1.2, alpha=0.85)
    a2.semilogx(d[:, 0], d[:, 4], color=c, marker=MARK[r["size"]], ms=3.5, lw=1.2, alpha=0.85)
a1.set(xlabel="Frequency (Hz)", ylabel="|Z| (Ω)", title="Measured |Z|: every pad")
a2.set(xlabel="Frequency (Hz)", ylabel="Phase (°)", title="Measured phase")
label_runs(a1)
fig.tight_layout()
fig.savefig(OUT / "1_raw_bode.png", dpi=200)

# Fig 2: fitted parameters by pad
fig, axs = plt.subplots(1, 3, figsize=(12, 3.8))
for ax, key, scale, yl, logy in ((axs[0], "Q", 1e6, "Q (µF·s$^{n-1}$)", False),
                                 (axs[1], "n", 1, "CPE exponent n", False),
                                 (axs[2], "Rs", 1, "Rs (Ω)", True)):
    for st, dd, c, dx in (("pre", pre, C_PRE, -0.12), ("post", post, C_POST, 0.12)):
        for p, r in dd.items():
            ax.plot(p + dx, r[key] * scale, MARK[r["size"]], color=c, ms=8,
                    mec="white", mew=1)
    ax.set(xlabel="Pad (1-2: 10 µm, 3-5: 35 µm, 6-8: 500 µm)", ylabel=yl, xticks=range(1, 9))
    if logy:
        ax.set_yscale("log")
axs[0].set_ylim(0, None)
axs[0].set_title("Interface Q (∝ active area)")
axs[1].set_title("CPE exponent")
axs[2].set_title("Series resistance (contact/trace)")
axs[1].set_ylim(0.5, 1.0)
label_runs(axs[1])
axs[1].legend(handles=axs[1].get_legend().legend_handles, fontsize=8, loc="lower center", ncol=2)
fig.tight_layout()
fig.savefig(OUT / "2_fit_params_by_pad.png", dpi=200)

# Fig 3: interface impedance pre vs post (Rs removed) + raw 1 kHz ratio
f = np.logspace(-1, 4, 300)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
for st, dd, c in (("pre", pre, C_PRE), ("post", post, C_POST)):
    zs = np.array([np.abs(z_int(r, f)) for r in dd.values()])
    a1.fill_between(f, zs.min(0), zs.max(0), color=c, alpha=0.2, lw=0)
    a1.loglog(f, np.exp(np.log(zs).mean(0)), color=c,
              label=f"{st}-growth, interface only (n={len(dd)} pads)")
rs_pre = np.array([r["Rs"] for r in pre.values()])
a1.axhspan(rs_pre.min(), rs_pre.max(), color=INK2, alpha=0.08, lw=0)
a1.text(0.15, np.sqrt(rs_pre.min() * rs_pre.max()), "range of Rs across pads\n(adds on top)",
        color=INK2, fontsize=8, va="center")
a1.set(xlabel="Frequency (Hz)", ylabel="|Z_int| (Ω)",
       title="Interface impedance (fit, Rs removed): band = pad range")
a1.legend(fontsize=8)
x = np.arange(len(matched))
raw = [at(pre[p], 1000)[3] / at(post[p], 1000)[3] for p in matched]
itf = [abs(z_int(pre[p], 1000)) / abs(z_int(post[p], 1000)) for p in matched]
a2.bar(x - 0.18, raw, 0.34, color=INK2, label="raw |Z| at 1 kHz")
a2.bar(x + 0.18, itf, 0.34, color=C_POST, label="interface |Z_int| at 1 kHz")
a2.axhline(1, color=INK, lw=0.8)
a2.set_yscale("log")
a2.set(xticks=x, xticklabels=[f"pad {p}\n{SIZE[p]} µm" for p in matched],
       ylabel="pre / post  (>1 = growth lowered Z)", title="Improvement factor by pad")
a2.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "3_interface_vs_raw.png", dpi=200)

print(f"\nFigures in {OUT}")
