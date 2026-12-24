import numpy as np
import matplotlib.pyplot as plt

T = np.loadtxt("Tfinal.dat")
S = np.loadtxt("S.dat")
W = np.loadtxt("Wfinal.dat")

# Array dimensions: rows are y, columns are x
ny, nx = T.shape
x = np.arange(nx)
y = np.arange(ny)
X, Y = np.meshgrid(x, y)

fig, axes = plt.subplots(
    3, 1, figsize=(13, 12), constrained_layout=True
)

plots = [
    (axes[0], T, "T", np.linspace(0, 1, 21)),
    (axes[1], W, "W", np.linspace(-np.max(np.abs(W)), np.max(np.abs(W)), 21)),
    (axes[2], S, "S", np.linspace(-np.max(np.abs(S)), np.max(np.abs(S)), 21)),
]

# First three contour plots
for ax, Z, title, levels in plots:
    filled = ax.contourf(
        X, Y, Z, levels=levels, cmap="turbo"
    )
    ax.contour(
        X, Y, Z, levels=levels,
        colors="black", linewidths=0.5
    )

    fig.colorbar(filled, ax=ax)
    ax.set_title(title)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_aspect("equal")

plt.show()

# Fourth plot: maximum velocity vs time
data = np.loadtxt("vmax_t.dat")

plt.plot(data[:,0], data[:,1])
plt.xlabel("Time")
plt.ylabel("vmax")
plt.grid()
plt.show()
