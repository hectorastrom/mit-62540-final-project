#!/usr/bin/env python3
"""Interactively rename CHI660D exports to {MMDD}_c{chip}_p{pad}_{state}_{tech}_E{mV}[_{tag}].

Usage: python rename_data.py FOLDER_OR_FILES...   (renames the matching .bin too)

Date, technique (eis/ca) and Init E come from the CSV header. Chip and pad are
guessed from the old name (chip1, chip_1, pad8, pad_8 ...); you confirm or edit.
Files already in the standard form are skipped. Nothing is renamed until you confirm.
"""
import re
import sys
from datetime import datetime
from pathlib import Path

DONE = re.compile(r"^\d{4}_.*_E-?\d+(_\w+)?$")
TECH = {"a.c. impedance": "eis", "chronoamperometry": "ca"}
# tag: (question, default)
KNOWN_TAGS = {"ocp": ("Init E set to the OCP measured just before this scan?", "y"),
              "preE": ("Init E set to a previous run's OCP (e.g. the pre-growth value)? "
                       "Rare, probably no", "n")}


def header(path):
    lines = path.read_text(errors="replace").splitlines()
    m = re.match(r"\s*([A-Za-z]+)\.?\s+(\d+),\s*(\d{4})", lines[0])
    date = datetime.strptime(f"{m.group(1)[:3]} {m.group(2)} {m.group(3)}", "%b %d %Y")
    tech = TECH.get(lines[1].strip().lower())
    e = next(re.search(r"=\s*([-\d.eE+]+)", l).group(1) for l in lines if l.startswith("Init E (V)"))
    return date, tech, round(float(e) * 1000)


def ask(prompt, default=""):
    a = input(f"  {prompt}" + (f" [{default}]" if default else "") + ": ").strip()
    return a or default


def main():
    paths = []
    for a in sys.argv[1:] or ["."]:
        p = Path(a)
        paths += sorted(p.glob("*.csv")) if p.is_dir() else [p]
    plan, last = [], {}
    for p in paths:
        if DONE.match(p.stem):
            continue
        print(f"\n{p.name}")
        try:
            date, tech, mv = header(p)
        except Exception as e:
            print(f"  skipped (can't read header: {e})")
            continue
        print(f"  from header: {date:%b %d}, {tech or '?'}, Init E {mv} mV")
        tech = ask("technique (eis/ca)", tech or "")
        m = re.search(r"chip[_\s-]?(\d+)", p.stem, re.I)
        chip = ask("chip # (blank = none)", m.group(1) if m else last.get("chip", ""))
        m = re.search(r"pad[_\s-]?(\d+)", p.stem, re.I)
        pad = ask("pad # (blank = none)", m.group(1) if m else "")
        state = ask("state pre/post growth", last.get("state", ""))
        tags = [t for t, (q, d) in KNOWN_TAGS.items() if ask(f"tag '{t}': {q} y/n", d).lower() == "y"]
        extra = ask("other tag (one word, blank = none)")
        tags += [extra] if extra else []
        last.update(chip=chip, state=state)
        parts = [f"{date:%m%d}", f"c{chip}" if chip else "", f"p{pad}" if pad else "",
                 state, tech, f"E{mv}", *tags]
        plan.append((p, "_".join(x for x in parts if x)))

    if not plan:
        print("Nothing to rename.")
        return
    print("\nPlan:")
    for p, n in plan:
        print(f"  {p.name} -> {n}.csv")
    if input("Rename? [y/N] ").strip().lower() != "y":
        print("Aborted, nothing changed.")
        return
    for p, n in plan:
        for ext in (".csv", ".bin"):
            s, t = p.with_suffix(ext), p.with_name(n + ext)
            if s.exists():
                if t.exists():
                    print(f"  SKIP {s.name}: {t.name} already exists")
                else:
                    s.rename(t)
    print("Done.")


if __name__ == "__main__":
    main()
