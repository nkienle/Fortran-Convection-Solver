"""Prints numbers to compare with reference values. Run in the directory with the .dat files."""
import numpy as np

S = np.loadtxt("S.dat")  # rows are y, columns are x
T = np.loadtxt("Tfinal.dat")
vmax = np.loadtxt("vmax_t.dat", ndmin=2)
ny, nx = S.shape
h = 1 / (ny - 1)

vx = np.gradient(S, h, axis=0, edge_order=2)
vy = -np.gradient(S, h, axis=1, edge_order=2)


def mean(f):
    """Trapezoidal mean along the last axis."""
    return (f[..., :-1] + f[..., 1:]).mean(axis=-1) / 2


def nusselt(wall, first, second):
    """Mean of -dT/dn at a hot wall, from a second-order one-sided difference."""
    return mean(3 * wall - 4 * first + second) / (2 * h)


print(f"end time                {vmax[-1, 0]:.6g}")
print(f"largest interior speed  {vmax[-1, 1]:.5g}")
print(f"rms velocity            {np.sqrt(mean(mean(vx**2 + vy**2))):.5g}")
print(f"vx on x = L/2           {vx[:, nx // 2].min():.4f} to {vx[:, nx // 2].max():.4f}")
print(f"vy on y = 1/2           {vy[ny // 2].min():.4f} to {vy[ny // 2].max():.4f}")
if np.all(T[0] == 1):
    print(f"Nusselt number, bottom  {nusselt(T[0], T[1], T[2]):.4f}")
elif np.all(T[:, 0] == 1):
    print(f"Nusselt number, left    {nusselt(T[:, 0], T[:, 1], T[:, 2]):.4f}")
