from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

data_dir = Path(__file__).resolve().parent
files = sorted(data_dir.glob("T_*.dat"))
if not files:
    raise FileNotFoundError(f"No T_*.dat snapshot files found in {data_dir}.")

fields = [np.loadtxt(f) for f in files]

ny, nx = fields[0].shape
x = np.arange(nx)
y = np.arange(ny)
X, Y = np.meshgrid(x, y)

fig, ax = plt.subplots(figsize=(10, 5))

# Keep contour levels fixed throughout the animation
levels = np.linspace(0, 1, 21)

def draw_frame(frame):
    ax.clear()
    T = fields[frame]

    filled = ax.contourf(
        X, Y, T, levels=levels, cmap="turbo", extend="both"
    )
    ax.contour(
        X, Y, T, levels=levels, colors="black", linewidths=0.5
    )

    ax.set_title(f"Temperature T — frame {frame}")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_aspect("equal")
    return []

animation = FuncAnimation(
    fig, draw_frame, frames=len(fields), interval=100, blit=False
)

fig.colorbar(
    plt.contourf(X, Y, fields[0], levels=levels, cmap="turbo"),
    ax=ax, label="T", shrink=0.7
)

animation.save(data_dir / "temperature.gif", writer=PillowWriter(fps=10))
plt.show()
