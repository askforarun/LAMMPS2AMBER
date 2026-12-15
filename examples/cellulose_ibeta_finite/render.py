"""Render the exact fixture coordinates; requires matplotlib and ParmEd."""
from pathlib import Path
import numpy as np
import parmed
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection

root = Path(__file__).resolve().parent
p = parmed.load_file(str(root / "reference.prmtop"), xyz=str(root / "reference.inpcrd"))
xyz = p.coordinates
heavy = np.array([a.atomic_number != 1 for a in p.atoms])
segments = [[xyz[b.atom1.idx], xyz[b.atom2.idx]] for b in p.bonds
            if b.atom1.atomic_number != 1 and b.atom2.atomic_number != 1]
fig = plt.figure(figsize=(10, 7.5), facecolor="#f8fafc")
ax = fig.add_subplot(111, projection="3d", computed_zorder=False)
ax.set_facecolor("#f8fafc")
ax.add_collection3d(Line3DCollection(segments, colors="#94a3b8", linewidths=.8, alpha=.9))
colors = ["#e65050" if a.atomic_number == 8 else "#334155" for a in p.atoms if a.atomic_number != 1]
ax.scatter(*xyz[heavy].T, c=colors, s=12, depthshade=True, edgecolors="none", zorder=3)
box = p.box[:3]
for dimension in range(3):
    others = [i for i in range(3) if i != dimension]
    for first in (0, box[others[0]]):
        for second in (0, box[others[1]]):
            start = np.zeros(3); start[others] = [first, second]
            end = start.copy(); end[dimension] = box[dimension]
            ax.plot(*np.array([start, end]).T, color="#aab6c7", linewidth=.6, alpha=.55)
ax.set_box_aspect(box)
ax.view_init(elev=18, azim=-65)
ax.set_axis_off()
fig.suptitle("Finite-chain cellulose Iβ (110)", fontsize=23, fontweight="bold", color="#172b4d", y=.96)
fig.text(.5, .90, "18 capped chains · 8 glucose units per chain · 3,078 atoms", ha="center", fontsize=13, color="#475569")
fig.text(.5, .05, "Actual fixture coordinates · Carbon: slate · Oxygen: red · Hydrogens omitted", ha="center", fontsize=11, color="#475569")
fig.subplots_adjust(left=0, right=1, bottom=.08, top=.90)
fig.savefig(root / "structure.png", dpi=160, facecolor=fig.get_facecolor())
