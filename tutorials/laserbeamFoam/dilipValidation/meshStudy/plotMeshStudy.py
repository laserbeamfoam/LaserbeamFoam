#!/usr/bin/env python3
"""Melt-pool width against depth of the three meshes of the mesh study
(results/simtopcSummary.csv), with the experiment of Dilip et al. (2017)
(../results/dilip2017.csv). Prints the table and writes meshStudy.png.

    python3 plotMeshStudy.py

Only the meshes that were run are drawn: nothing is extrapolated.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
COLOURS = ["#f0b9b3", "#e0766c", "#b3261c"]     # coarse to fine
GREEN = "#1f6e35"


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


runs = sorted(rows(HERE / "results" / "simtopcSummary.csv"), key=lambda r: -float(r["cell_size"]))
speed, power = float(runs[0]["scan_speed"]), float(runs[0]["power"])
ref = next(r for r in rows(HERE.parent / "results" / "dilip2017.csv")
           if float(r["power_W"]) == power and float(r["scan_speed_m_s"]) == speed)
wRef, dRef = float(ref["width_um"]), float(ref["depth_um"])

pts = []
print(f"{'case':<13}{'cell (um)':>10}{'width (um)':>16}{'depth (um)':>15}{'width':>9}{'depth':>9}")
for r in runs:
    h, w, ws, d, ds = (1e6 * float(r[k]) for k in ("cell_size", "width_mean", "width_sd", "depth_mean", "depth_sd"))
    pts.append((r["case"], h, w, ws, d, ds))
    print(f"{r['case']:<13}{h:>10.2f}{w:>10.1f} +- {ws:.1f}{d:>9.1f} +- {ds:.1f}"
          f"{100 * (w / wRef - 1):>+8.1f}%{100 * (d / dRef - 1):>+8.1f}%")
for a, b in zip(pts[:-1], pts[1:]):
    print(f"{a[1]:.2f} -> {b[1]:.2f} um: cell {100 * (b[1] / a[1] - 1):+.0f} %, "
          f"width {100 * (b[2] / a[2] - 1):+.1f} %, depth {100 * (b[4] / a[4] - 1):+.1f} %")

fig, ax = plt.subplots(figsize=(7.4, 5.8), dpi=160)
ax.add_patch(Rectangle((0.9 * wRef, 0.9 * dRef), 0.2 * wRef, 0.2 * dRef, color="#2c9a4b", alpha=0.13, lw=0))
ax.plot(wRef, dRef, "D", ms=11, color=GREEN, zorder=6, label=f"Dilip et al. (2017): {wRef:.0f} / {dRef:.0f} µm")
for (name, h, w, ws, d, ds), c in zip(pts, COLOURS):
    ax.errorbar(w, d, xerr=ws, yerr=ds, fmt="o", ms=10, color=c, mec="white", mew=0.8, capsize=3,
                elinewidth=1.2, zorder=7, label=f"{h:.3g} µm cells: {w:.1f} / {d:.1f} µm")
    ax.annotate(f"{h:.3g} µm", (w, d), xytext=(0, -28), textcoords="offset points", ha="center",
                fontsize=9, color=c, weight="bold")
for a, b in zip(pts[:-1], pts[1:]):
    ax.annotate("", xy=(b[2], b[4]), xytext=(a[2], a[4]), zorder=8,
                arrowprops=dict(arrowstyle="-|>", color=COLOURS[-1], lw=1.5, shrinkA=7, shrinkB=7, mutation_scale=14))
ax.set_xlabel("melt-pool width (µm)")
ax.set_ylabel("melt-pool depth (µm)")
ax.set_xlim(wRef - 16, wRef + 24)
ax.set_ylim(dRef - 13, dRef + 11)
ax.grid(color="#eeeeec", lw=0.6)
ax.set_axisbelow(True)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.legend(fontsize=8.5, frameon=False, loc="upper right")
ax.set_title(f"Ti-6Al-4V single track, {power:.0f} W, {speed:.1f} m/s: three meshes, measured with SimToPC\n"
             "(mean ± sd along the track; box: experiment ± 10 %)", loc="left", fontsize=9.5)
fig.tight_layout()
fig.savefig(HERE / "meshStudy.png")
