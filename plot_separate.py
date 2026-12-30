import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 11,
    "axes.linewidth": 0.9,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

N = 129
x = np.linspace(0.0, 1.0, N)
y = np.linspace(0.0, 1.0, N)
X, Y = np.meshgrid(x, y)

for Re in [100, 400, 1000]:
    raw = np.loadtxt(f"fields_Re{Re}.csv", delimiter=",")
    u = raw[:, 0].reshape(N, N)
    v = raw[:, 1].reshape(N, N)
    T = raw[:, 2].reshape(N, N)

    fig, ax = plt.subplots(figsize=(5.2, 4.8))
    ax.streamplot(x, y, u, v, color="black", density=1.4, linewidth=0.8, arrowsize=0.85)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("$x/L$")
    ax.set_ylabel("$y/L$")
    ax.set_title(f"Streamlines ($Re = {Re}$)")
    plt.tight_layout()
    plt.savefig(f"streamlines_Re{Re}.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 4.8))
    cs = ax.contour(X, Y, T, levels=np.linspace(0.05, 0.95, 19), colors="black", linewidths=0.85)
    ax.clabel(cs, inline=True, fontsize=7.5, fmt="%.2f")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("$x/L$")
    ax.set_ylabel("$y/L$")
    ax.set_title(f"Isotherms ($Re = {Re},\\ Pr = 0.71$)")
    plt.tight_layout()
    plt.savefig(f"isotherms_Re{Re}.png", dpi=220)
    plt.close(fig)

print("Saved all 6 separate PNG images.")
