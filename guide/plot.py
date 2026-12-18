"""Render the review figure from the released tables to a supplied PNG path."""

import sys
from pathlib import Path
import json
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
rows = []
data = json.loads((root / "holdout.json").read_text())
for day, night in data.items():
    if day.isdigit():
        hits = night["hits"]
        total = len(night["frames"])
        rows.append((f"Jan {day}", hits, f"{hits} of {total}", hits >= 2))
fig = plt.figure(figsize=(10, 2.15 + len(rows) * 0.39))
ink = "#18354a"
height = fig.get_figheight()
fig.text(
    0.04,
    1 - 0.40 / height,
    "Only the first and last nights pass the image check",
    size=15,
    weight="bold",
    color=ink,
)
fig.text(
    0.04,
    1 - 0.73 / height,
    "Frames with a peak within 0.6″ of the prediction from the other four nights. Two hits are required.",
    size=10,
    color="#385369",
)
ax = fig.add_axes([0.18, 0.78 / height, 0.65, 1 - 1.72 / height])
ax.set_axisbelow(True)
ax.grid(axis="x", color="#e0e8ed")
ax.spines[:].set_visible(False)
ax.tick_params(length=0, colors=ink, pad=7)
ax.axvline(0, color="#8c9ca9", lw=1)
for i, (label, value, display, selected) in enumerate(rows):
    color = "#ab4a15" if selected else "#086e77"
    ax.barh(i, value, height=0.5, color=color)
    ax.text(
        1.045,
        i,
        display,
        transform=ax.get_yaxis_transform(),
        color=color,
        weight="bold",
        va="center",
        size=11,
    )
ax.set(
    yticks=range(len(rows)),
    yticklabels=[r[0] for r in rows],
    ylim=(len(rows) - 0.45, -0.55),
)
ax.set_xlabel("Frames with a matching peak", color=ink, labelpad=8)
ax.set_xlim(0, 5)
fig.savefig(sys.argv[1], dpi=165)
