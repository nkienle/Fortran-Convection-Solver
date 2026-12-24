import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("mms_results.dat")
if data.ndim == 1:
    data = data[None, :]

N = data[:, 0]
h = data[:, 1]
cyc_orig = data[:, 2]
l2_orig = data[:, 3]
linf_orig = data[:, 4]
cyc_fw = data[:, 5]
l2_fw = data[:, 6]
linf_fw = data[:, 7]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)

# Spatial convergence (log-log)
ax1.loglog(h, l2_orig, "o-", label="Original (Injection + GS) L2")
ax1.loglog(h, l2_fw, "s-", label="Enhanced (Full-Weight + RBGS) L2")
ax1.loglog(h, linf_fw, "^--", label="Enhanced (Full-Weight + RBGS) Linf")

# Reference O(h^2) slope
ref = l2_fw[-1] * (h / h[-1]) ** 2
ax1.loglog(h, ref, "k:", linewidth=1.2, label=r"Reference $\mathcal{O}(h^2)$")

ax1.set_xlabel("Grid spacing h")
ax1.set_ylabel("Error norm")
ax1.set_title("MMS Poisson Convergence")
ax1.grid(True, which="both", linestyle="--", alpha=0.5)
ax1.legend(fontsize=8)

# Multigrid V-cycles needed to reach tolerance
ax2.plot(N, cyc_orig, "o-", label="Original (Injection + GS, alpha=0.7)")
ax2.plot(N, cyc_fw, "s-", label="Enhanced (Full-Weight + RBGS, omega=1.0)")
ax2.set_xscale("log", base=2)
ax2.set_xticks(N)
ax2.set_xticklabels([str(int(n)) for n in N])
ax2.set_xlabel("Grid dimension N (N x N)")
ax2.set_ylabel("V-cycles to relative residual 1e-10")
ax2.set_title("Multigrid Convergence Rate")
ax2.grid(True, linestyle="--", alpha=0.5)
ax2.legend(fontsize=8)

fig.savefig("mms_convergence.png", dpi=150)
print("Saved mms_convergence.png")
plt.show()
