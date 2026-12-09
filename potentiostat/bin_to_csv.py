#!/usr/bin/env python3
"""convert a chi660d eis .bin to csv matching the chi csv export layout.

usage: python bin_to_csv.py IN.bin [OUT.csv]

layout (reverse engineered): data starts at byte 1677 as float32 records
[f, f, Z', Z''] (freq is stored twice). header params aren't parsed.
"""
import math
import struct
import sys
from pathlib import Path

START = 1677


def main():
    src = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else src.with_suffix(".csv")
    b = src.read_bytes()
    n = (len(b) - START) // 16
    lines = ["Freq/Hz, Z'/ohm, Z\"/ohm, Z/ohm, Phase/deg", ""]
    for i in range(n):
        f, f2, re, im = struct.unpack_from("<4f", b, START + 16 * i)
        mag = math.hypot(re, im)
        ph = math.degrees(math.atan2(im, re))
        lines.append(f"{f:.4g}, {re:.4g}, {im:.4g}, {mag:.4g}, {ph:.1f}")
    # header line needed by compare_eis.load()
    out.write_text("\n".join(lines[:1] + [""] + lines[2:]) + "\n")
    print(out, n, "points")


main()
