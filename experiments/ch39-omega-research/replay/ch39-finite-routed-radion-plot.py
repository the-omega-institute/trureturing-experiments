"""Plot the certified angular faces and the analytic finite-route phase bound."""

from argparse import ArgumentParser
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    data = json.loads(args.data.read_text(encoding="utf-8"))
    lo, hi = data["root_box_nanoturns"]
    figure, (angle, phase) = plt.subplots(1, 2, figsize=(9.4, 3.65), layout="constrained")
    figure.set_dpi(170)
    navy, blue, orange = "#162841", "#245eaa", "#ac4d23"
    matplotlib.rcParams.update({"text.color": navy, "axes.labelcolor": navy,
                                "axes.titlecolor": navy, "axes.spines.top": False,
                                "axes.spines.right": False})
    for axis in (angle, phase):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=0.18)
        axis.set_axisbelow(True)

    offsets = [0, 1000*(hi-lo)]
    angle.axvspan(*offsets, color=blue, alpha=0.10, label="Certified root box")
    angle.axhline(0, color=navy, linewidth=0.9)
    for offset, face in zip(offsets, data["faces"], strict=True):
        lower, upper = (bound * 1e13 for bound in face["derivative"])
        angle.errorbar(offset, (lower+upper)/2, yerr=(upper-lower)/2,
                       marker="o", capsize=4, color=blue, zorder=4)
    angle.set(xlim=(-0.07, 0.57), ylim=(-9, 8),
              xlabel=r"Angular offset from 6.899 nturn (pturn)",
              ylabel=r"Normalized slope  $10^{13} H_A'(t)$",
              title="Wilson equilibrium at the reference radius")
    angle.text(0.055, 3.5, f"Curvature > {data['angular_floor']}", color=blue, fontsize=10)
    angle.legend(loc="upper left", frameon=False, fontsize=9)

    mismatch = np.linspace(0, 0.25, 400)
    loss = -np.expm1(-21*data["x_floor"]*mismatch)/(21*19)
    phase.plot(mismatch, 1e3*loss, linewidth=2.2, color=orange)
    phase.fill_between(mismatch, 0, 1e3*loss, color=orange, alpha=0.14)
    phase.set(xlim=(0, 0.25), ylim=(0, 2.7),
              xlabel=r"Phase mismatch  $u=1-\sum_p q_p\cos\eta_p$",
              ylabel=r"Normalized loss floor  $10^3\,\Delta W/(Q\lambda^2)$",
              title="Finite-route phase penalty")
    phase.text(0.16, 0.7, "Excluded by the bound", ha="center", color=orange, fontsize=10)
    figure.savefig(args.figure, dpi=170, facecolor="white")


if __name__ == "__main__":
    main()
