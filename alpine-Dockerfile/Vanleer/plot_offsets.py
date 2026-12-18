#!/usr/bin/env python3
"""Plot where each array starts inside its 4 KB page (address mod 4096).

Input files: the output of test.c built with -DSHOW_OFFSETS (or of offsets.c):
one line per array, the array name first, then (optionally) its address, then
its page offset. The first plain integer after the name is taken as the offset.

Usage:
  python3 plot_offsets.py page_offsets.png \
      "2000x2000, glibc (default)=offsets_glibc_2000.txt" \
      "2000x2000, glibc + tunable=offsets_tunable_2000.txt" \
      "2000x2000, musl=offsets_musl_2000.txt"
  Optional: --xmax 1024   show only page offsets 0..1024 (zoom in when the offsets are bunched together)
            --note "text printed under the plot"
"""
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAGE = 4096
SERIES = "#257de0"        # data marks
PAGE_FILL = "#eeeeee"     # the 4 KB page drawn behind each row
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#d9d9d9"
MAX_STACK = 3          # up to this many arrays at one offset are drawn as stacked dots


def read_offsets(path):
    offsets = []
    with open(path) as fh:
        for line in fh:
            tokens = line.split()
            if len(tokens) < 2 or "mod" in tokens:   # skip the header line
                continue
            for tok in tokens[1:]:
                if tok.startswith("0x"):
                    continue
                if tok.isdigit():
                    offsets.append(int(tok) % PAGE)
                    break
    return offsets


def main(argv):
    xmax = PAGE
    if "--xmax" in argv:
        i = argv.index("--xmax")
        xmax = int(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    note = None
    if "--note" in argv:
        i = argv.index("--note")
        note = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if len(argv) < 2:
        sys.exit(__doc__)
    out = argv[0]
    rows = []
    for spec in argv[1:]:
        label, path = spec.rsplit("=", 1)
        offs = read_offsets(path)
        if not offs:
            sys.exit(f"no offsets found in {path}")
        rows.append((label, offs))

    n = len(rows)
    fig, ax = plt.subplots(figsize=(10, 0.75 * n + 1.6), dpi=150)
    fig.patch.set_facecolor("white")

    for r, (label, offs) in enumerate(rows):
        y = n - 1 - r
        ax.add_patch(plt.Rectangle((0, y - 0.32), xmax, 0.64, color=PAGE_FILL, lw=0, zorder=0))
        counts = Counter(offs)
        for x, c in counts.items():
            if c <= MAX_STACK:          # a few arrays at one offset: stack one dot per array
                ys = [y - 0.11 * (c - 1) + 0.22 * j for j in range(c)]
                ax.scatter([x] * c, ys, s=40, color=SERIES, edgecolors="white", linewidths=1.0, zorder=3)
            else:                       # many arrays at one offset: one dot and a count
                ax.scatter([x], [y], s=46, color=SERIES, edgecolors="white", linewidths=1.2, zorder=3)
                ax.annotate(f"{c} arrays", (x, y), xytext=(8, 7), textcoords="offset points",
                            fontsize=8.5, color=TEXT, va="bottom")
        ax.text(-xmax * 0.03, y, label, ha="right", va="center", fontsize=9.5, color=TEXT)
        ax.text(xmax * 1.03, y, f"{len(counts)} distinct\nof {len(offs)} arrays",
                ha="left", va="center", fontsize=8.5, color=TEXT_2)

    ax.set_xlim(-xmax * 0.015, xmax * 1.015)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xticks([round(xmax * k / 4) for k in range(5)])
    ax.set_xlabel("Page offset of the array's first element (address mod 4096, bytes)", fontsize=9.5, color=TEXT)
    ax.set_yticks([])
    for x in [round(xmax * k / 4) for k in (1, 2, 3)]:
        ax.axvline(x, color=GRID, lw=0.8, zorder=1)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(TEXT_2)
    ax.tick_params(axis="x", colors=TEXT_2, labelsize=8.5)
    ax.set_title("Where each array starts inside its 4 KB page", fontsize=11.5, color=TEXT, loc="left", pad=12)
    if note:
        fig.text(0.01, 0.01, note, fontsize=8, color=TEXT_2, ha="left", va="bottom")
    height = 0.75 * n + 1.6
    fig.subplots_adjust(left=0.27, right=0.88, top=1 - 0.55 / height, bottom=(0.95 if note else 0.75) / height)
    fig.savefig(out, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1:])
