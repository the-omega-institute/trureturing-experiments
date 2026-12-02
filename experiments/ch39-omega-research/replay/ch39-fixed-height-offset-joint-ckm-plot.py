#!/usr/bin/env python3
"""Plot the five fixed offsets and directed containment of the readout intervals."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle

root = Path(__file__).resolve().parent
base = "ch39-fixed-height-offset-joint-ckm"
data = json.loads((root / (base + ".json")).read_text())
scale = data["bounds_denominator"]
colors = ("#176c8e", "#ad5c26")
fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained",
                         gridspec_kw={"width_ratios": [1, 1, 1.35]})
for axis, row, color in zip(axes[:2], data["anchors"], colors):
    points = [(sum(x)/(2*scale), sum(y)/(2*scale)) for x,y in row["vertices"]]
    axis.add_patch(Circle((0,0), 1, fill=False, color="0.65"))
    for (x,y), tau, weight in zip(points, data["offsets"], data["weights_numerators"]):
        axis.scatter(x, y, s=300*weight/data["weights_denominator"]+20,
                     color=color, alpha=.85)
        axis.annotate(f"{tau:+d}", (x,y), xytext=(5,6), textcoords="offset points")
    target = [sum(bound)/(2*scale) for bound in row["C"]]
    axis.scatter(*target, marker="*", s=120, color="#202020", label="Weighted coherence")
    axis.set(xlim=(-1.2,1.2), ylim=(-1.2,1.2), aspect="equal", xlabel="Re", ylabel="Im",
             title=f"Prime pair {tuple(row['primes'])}")
    axis.axhline(0, color="0.85", lw=.8)
    axis.axvline(0, color="0.85", lw=.8)
    axis.legend(loc="upper left", fontsize=8)
axis = axes[2]
for i, (name, (lo,hi)) in enumerate(zip(
        [r"$\theta_{12}$", r"$\theta_{23}$", r"$\theta_{13}$", r"$\delta$", r"$\rho$"],
        data["readout_box"])):
    lo, hi = float(lo), float(hi)
    for j, (row, color) in enumerate(zip(data["anchors"], colors)):
        a,b = row["uniform_actual"]["readouts"][i]
        a,b = (a/scale-lo)/(hi-lo), (b/scale-lo)/(hi-lo)
        y = i+(.13 if j else -.13)
        axis.plot([a,b], [y,y], color=color, lw=4, solid_capstyle="round",
                  label=str(tuple(row["primes"])) if i==0 else None)
    axis.text(-.04, i, name, ha="right", va="center")
axis.axvspan(0, 1, color="0.92", zorder=-1)
axis.set(xlim=(-.06,1.04), ylim=(4.5,-.5), yticks=[], xticks=[0,.25,.5,.75,1],
         xlabel="Position within accepted interval", title="Certified finite-error readout")
axis.legend(loc="lower center", fontsize=9)
fig.suptitle("Common rational weights and fixed physical height offsets", fontsize=14)
plt.rcParams["svg.hashsalt"] = base
fig.savefig(root / (base + ".svg"), metadata={"Date": None})
