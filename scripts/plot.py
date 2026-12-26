"""Plots solver output. Run in the directory with the .dat files:

    python3 scripts/plot.py            final T, W, S and vmax(t)  -> fields.png
    python3 scripts/plot.py movie      T and S snapshots          -> temperature.gif
    python3 scripts/plot.py mms        Poisson convergence        -> mms_convergence.png
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter


def contours(ax, f, levels):
    """Filled contours of one field (rows are y, columns are x, height 1)."""
    ny, nx = f.shape
    x = np.arange(nx) / (ny - 1)
    y = np.arange(ny) / (ny - 1)
    filled = ax.contourf(x, y, f, levels=levels, cmap="turbo", extend="both")
    ax.contour(x, y, f, levels=levels, colors="black", linewidths=0.4)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    return filled


def arrows(ax, S):
    """Velocity vx = dS/dy, vy = -dS/dx, about 8 arrows per unit length.

    Length 1/8 is the median over time of the largest speed, so that a fast start does not shrink all later arrows.
    """
    h = 1 / (len(S) - 1)
    dSdy, dSdx = np.gradient(S, h)
    step = max(1, (len(S) - 1) // 8)
    j, i = np.mgrid[step // 2:S.shape[0]:step, step // 2:S.shape[1]:step]
    typical = np.median(np.loadtxt("vmax_t.dat", ndmin=2)[:, 1]) or 1
    ax.quiver(i * h, j * h, dSdy[j, i], -dSdx[j, i], angles="xy", scale_units="xy", scale=8 * typical,
              units="y", width=0.01, color="white", edgecolor="black", linewidth=0.4)


def plot_fields():
    S = np.loadtxt("S.dat")
    ny, nx = S.shape
    layout = dict(nrows=4, figsize=(9, 12)) if nx > 1.5 * ny else dict(nrows=2, ncols=2, figsize=(10, 9))
    fig, axes = plt.subplots(**layout, constrained_layout=True)
    axes = axes.flat
    for ax, name, file in zip(axes, "TWS", ("Tfinal.dat", "Wfinal.dat", "S.dat")):
        f = np.loadtxt(file)
        top = 1 if name == "T" else np.abs(f).max() or 1
        fig.colorbar(contours(ax, f, np.linspace(0 if name == "T" else -top, top, 21)), ax=ax, label=name)
        if name != "W":
            arrows(ax, S)
    axes[3].plot(*np.loadtxt("vmax_t.dat", ndmin=2).T)
    axes[3].set_xlabel("time")
    axes[3].set_ylabel("largest speed")
    axes[3].grid()
    fig.savefig("fields.png", dpi=150)


def plot_movie():
    files = sorted(Path("dynamic_data").glob("T_*.dat"))
    if not files:
        sys.exit("No snapshots in dynamic_data/, set snapshot_every > 0")
    ny, nx = np.loadtxt(files[0]).shape
    fig, ax = plt.subplots(figsize=(2 + 4 * nx / ny, 4), constrained_layout=True)

    def draw_frame(file):
        ax.clear()
        ax.set_title(f"T, step {int(file.stem[2:])}")
        filled = contours(ax, np.loadtxt(file), np.linspace(0, 1, 21))
        arrows(ax, np.loadtxt(file.with_name(file.name.replace("T_", "S_"))))
        return filled

    fig.colorbar(draw_frame(files[0]), ax=ax)
    FuncAnimation(fig, draw_frame, frames=files).save("temperature.gif", writer=PillowWriter(fps=10))


def plot_mms():
    N, h, cycles, l2, linf = np.loadtxt("mms_results.dat", unpack=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    ax1.loglog(h, l2, "s-", label="L2 error")
    ax1.loglog(h, linf, "^--", label="largest error")
    ax1.loglog(h, l2[-1] * (h / h[-1]) ** 2, "k:", label="$h^2$")
    ax1.set_xlabel("grid spacing h")
    ax1.legend()
    ax2.semilogx(N, cycles, "s-", base=2)
    ax2.set_ylim(bottom=0)
    ax2.set_xlabel("grid points per side")
    ax2.set_ylabel("V-cycles to relative residual 1e-10")
    fig.savefig("mms_convergence.png", dpi=150)


{"fields": plot_fields, "movie": plot_movie, "mms": plot_mms}[sys.argv[1] if len(sys.argv) > 1 else "fields"]()
plt.show()
