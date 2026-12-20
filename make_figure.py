"""Recreate the figure with Matplotlib and the local pendulum module."""
from pathlib import Path
from math import cos, sin

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pendulum import PERTURBATION, RELEASE, compare, tip, trajectory

NAVY, TEAL, RUST, GREY = "#132f44", "#027765", "#bc4921", "#506577"


def main():
    rate, duration, instant = 240, 36, 32
    base, sep, ref = compare(rate=rate, duration=duration)
    near = trajectory((RELEASE[0]+PERTURBATION, *RELEASE[1:]), duration, rate)
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.6), dpi=150,
                                     gridspec_kw={"width_ratios": [1, 1.47]})
    fig.subplots_adjust(left=.07, right=.968, bottom=.22, top=.75, wspace=.3)
    fig.text(.036, .904, "Two nearly identical releases", color=NAVY, size=21, weight="bold")
    fig.text(.037, .844, "Point masses and rigid links  /  no damping  /  angles measured from downward vertical",
             color=GREY, size=11)
    left.set_title("01    Positions at t = 32", color=NAVY, weight="bold", loc="left", pad=12)
    left.set_aspect("equal", adjustable="box")
    left.add_patch(plt.Circle((0, 0), 2, ec="#b9c8ce", ls="--", fc="#f8faf9", lw=1))
    end = instant * rate
    for states, color, name in [(base, TEAL, "Baseline"), (near, RUST, "Perturbed")]:
        trail = [tip(q) for q in states[end - rate*2:end+1]]
        left.plot(*zip(*trail), color=color, alpha=.55, lw=1.4)
        state = states[end]
        elbow = (sin(state[0]), -cos(state[0]))
        left.plot(*zip((0, 0), elbow, tip(state)), color=color, label=name,
                  lw=2.8, marker="o", ms=9, mec="white", mew=1.2)
    left.scatter([0], [0], s=65, c=NAVY, zorder=5)
    left.set(xlim=(-2.07, 2.07), ylim=(-2.07, 2.07))
    left.axis("off")
    left.legend(loc="upper center", bbox_to_anchor=(.5, -.02), frameon=False,
                ncol=2, fontsize=9, labelcolor=NAVY)
    right.set_title("02    Distance between lower masses", color=NAVY, weight="bold", loc="left", pad=12)
    times = [k/rate for k in range(1, len(base))]
    right.semilogy(times, sep[1:], color=RUST, lw=1.5, label="Change release by 0.00001 rad")
    right.semilogy(times, ref[1:], color=NAVY, lw=1.3, label="Halve the time step")
    right.set(xlim=(0, duration), ylim=(1e-13, 1e2), xticks=range(0, duration+1, 4))
    right.set_xlabel("Dimensionless time", color=NAVY, labelpad=7)
    right.set_ylabel("Tip distance in rod lengths", color=NAVY)
    right.spines[["top", "right"]].set_visible(False)
    right.spines[["left", "bottom"]].set_color("#b5c2ca")
    right.tick_params(colors=GREY, length=0, pad=6)
    right.grid(True, which="major", axis="y", color="#e0e8ea", linewidth=.9)
    right.axvline(instant, color="#91a6ac", ls="--", lw=1)
    right.legend(loc="lower right", framealpha=.96, edgecolor="none", fontsize=9, labelcolor=NAVY)
    fig.text(.037, .045, "The thin trails show two time units. The dashed vertical line marks the snapshot. "
             "Both comparisons use the same baseline.", color=GREY, size=10)
    fig.savefig(Path(__file__).with_name("overview.png"), facecolor="white")


if __name__ == "__main__":
    main()
