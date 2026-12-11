"""Show the signed pulse measurement and two independent magnetic field sweeps."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from magnetometry import DELAY_FS, angles

INK, MUTED, TEAL, RUST, PALE = "#142f45", "#496174", "#00776f", "#b64a21", "#e3e9ef"


def style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=.8, color=PALE)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6, labelsize=10, colors=MUTED)


def draw_loops(pulses, sweeps, path):
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.8), sharex="col", sharey="row")
    fig.subplots_adjust(left=.105, right=.97, bottom=.145, top=.785, wspace=.11, hspace=.15)
    fig.text(.028, .935, "The largest disagreement occurs near reversal",
             color=INK, weight="bold", fontsize=17)
    fig.text(.028, .885, "Each panel follows the field sweep in acquisition order. "
             "The open circles show the ten test pulses.", fontsize=10.5, color=MUTED)
    for k, loop in enumerate(sweeps):
        top, lower = axes[:, k]
        h, opt = loop.field, loop.estimates["optical_loop"]
        error = angles(opt, loop.reference)
        selected = pulses.leg == k
        pick = pulses.estimates["signed_sample"][selected]
        pulse_err = angles(pick, pulses.reference[selected])
        for ax in (top, lower):
            style(ax)
            ax.set_xticks([-8, -6, -4, -2, 0, 2, 4, 6, 8])
            ax.set_xlim((8.2, -8.2) if k == 0 else (-8.2, 8.2))
            ax.axvline(h[error.argmax()], color="#8fa0ad", lw=1.0, ls=":")
        top.set_title(("Descending field", "Ascending field")[k], color=INK,
                      fontsize=12, weight="bold", pad=9)
        top.plot(h, loop.reference[:, 0], color=INK, lw=2.1, ls="--")
        top.plot(h, opt[:, 0], color=TEAL, lw=2.2)
        top.set_ylim(-1.13, 1.13)
        top.set_yticks([-1, -.5, 0, .5, 1])
        lower.plot(h, error, color=TEAL, lw=2.1, marker=".", ms=3)
        lower.set_ylim(-3, 71)
        lower.set_yticks([0, 20, 40, 60])
        lower.set_xlabel("Applied field (kA/m)", labelpad=8, color=INK)
        lower.annotate(f"{error.max():.2f}°", (h[error.argmax()], error.max()),
                       xytext=(-9, 2), textcoords="offset points", ha="right", va="center",
                       fontsize=11, color=TEAL, weight="bold")
        for ax, y in ((top, pick[:, 0]), (lower, pulse_err)):
            ax.scatter(pulses.field[selected], y, s=36, fc="white", ec=RUST, lw=1.65, zorder=4)
    axes[0, 0].set_ylabel("Normalized transverse moment", color=INK, labelpad=10)
    axes[1, 0].set_ylabel("Angle from VSM (degrees)", color=INK, labelpad=10)
    legend = [Line2D([], [], color=INK, ls="--", lw=2, label="Magnetometer (VSM)"),
              Line2D([], [], color=TEAL, lw=2.3, label="THz hysteresis sweep"),
              Line2D([], [], color=RUST, ls="", marker="o", mfc="white", mew=1.5,
                     label="THz pulse at 2.060 ps")]
    fig.legend(handles=legend, loc="lower center", ncol=3, bbox_to_anchor=(.5, .002),
               frameon=False, labelcolor=INK, columnspacing=2.5)
    fig.savefig(path, dpi=165, facecolor="white")
    plt.close(fig)


def draw_pulse(data, pulses, path):
    """Link one recorded time trace to the in-plane vector it predicts."""
    h = 3.74
    j, = np.flatnonzero(data["field_kAm"] == h)
    k, = np.flatnonzero(pulses.field == h)
    delay = data["delay_fs"] / 1000
    sample, = np.flatnonzero(data["delay_fs"] == DELAY_FS)
    signal = data["electric_field"][:, j]
    estimate = pulses.estimates["signed_sample"][k]
    vsm = pulses.reference[k]
    angle = angles(estimate[None, :], vsm[None, :])[0]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.5), width_ratios=[1.65, 1])
    fig.subplots_adjust(left=.1, right=.98, top=.77, bottom=.17, wspace=.22)
    fig.text(.03, .894, "One pulse at +3.74 kA/m on the descending sweep",
             fontsize=16, weight="bold", color=INK)
    for ax in (left, right):
        style(ax)
    left.axvline(DELAY_FS / 1000, color=MUTED, lw=1, ls=":")
    for i, (label, color) in enumerate((("Ex", TEAL), ("Ey", RUST))):
        left.plot(delay, signal[:, i], lw=2, color=color, label=label)
        left.scatter(delay[sample], signal[sample, i], color=color, s=34, edgecolors="white", zorder=4)
    left.set_xlim(1.1, 3.4)
    left.set_xlabel("Delay (ps)", color=INK, labelpad=6)
    left.set_ylabel("Electric field (a.u.)", color=INK, labelpad=6)
    left.legend(loc="lower right", frameon=False, ncol=2, labelcolor=INK)
    left.set_title("Signed sample at 2.060 ps", fontsize=11, color=INK, weight="bold")
    for vec, style_name, color, label in ((vsm, "--", INK, "VSM"), (estimate, "-", TEAL, "THz")):
        right.plot([0, vec[0]], [0, vec[1]], ls=style_name, lw=2.2, color=color, label=label)
        right.scatter(*vec, color=color, s=38, zorder=4)
    right.set(xlim=(-.04, 1.02), ylim=(-.04, 1.02), aspect="equal")
    right.set_xlabel("Transverse component", color=INK, labelpad=6)
    right.set_ylabel("Longitudinal component", color=INK, labelpad=6)
    right.set_title(f"Directions differ by {angle:.2f}°", fontsize=11, color=INK, weight="bold")
    right.legend(loc="upper left", frameon=False, labelcolor=INK)
    fig.savefig(path, dpi=165, facecolor="white")
    plt.close(fig)
