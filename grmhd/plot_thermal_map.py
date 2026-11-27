"""Render the nominal S7 per-cell Killing energy increments from --map."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm
from matplotlib.lines import Line2D
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv")
    parser.add_argument("output")
    args = parser.parse_args()
    cells = np.genfromtxt(args.csv, delimiter=",", names=True)
    nr = len(np.unique(cells["r"]))
    grid = cells.reshape(-1, nr)
    r, th = grid["r"], grid["theta"]
    dr = r[0, 1] - r[0, 0]
    dt = th[1, 0] - th[0, 0]
    re, te = np.meshgrid(r[0, 0] + (np.arange(nr + 1) - .5) * dr,
                         th[0, 0] + (np.arange(len(th) + 1) - .5) * dt)
    x, z = r * np.sin(th), r * np.cos(th)
    energies = [grid[key] / grid["dV"] for key in ("floor_energy", "repair_energy")]
    high = np.max(np.abs(energies))
    if not np.isfinite(high) or high == 0:
        raise ValueError("No finite thermal signal to plot")
    low = high * 1e-6
    signed = np.min(energies) < 0
    norm = SymLogNorm(low, vmin=-high, vmax=high) if signed else LogNorm(low, high)
    fig, axes = plt.subplots(1, 2, figsize=(9, 5.8), sharey=True, layout="constrained")
    for ax, energy, title in zip(axes, energies, ("Plancher thermique", "Réparation d’inversion")):
        ax.set_facecolor("#eeeeee")
        im = ax.pcolormesh(re * np.sin(te), re * np.cos(te), np.ma.masked_equal(energy, 0),
                           norm=norm, cmap="RdBu_r" if signed else "inferno")
        for threshold, style in ((1e-6, "-"), (.2, "--")):
            ax.contour(x, z, (grid["rho_initial"] >= threshold).astype(float), levels=[.5],
                       colors="#248395", linestyles=style, linewidths=1.1)
        ax.set(aspect="equal", xlim=(0, 44), ylim=(-28, 28), title=title,
               xlabel="r sin θ / M")
    axes[0].set_ylabel("r cos θ / M")
    axes[0].legend([Line2D([], [], color="#248395"), Line2D([], [], color="#248395", ls="--")],
                   ["Surface initiale", "Bord du cœur"], loc="upper left", fontsize=8)
    fig.colorbar(im, ax=axes, orientation="horizontal", shrink=.78, extend="min",
                 label="Énergie de Killing ajoutée par unité de volume propre")
    fig.savefig(args.output, dpi=160)


if __name__ == "__main__":
    main()
