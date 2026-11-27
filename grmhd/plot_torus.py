"""Plot the meridional density drift exported by grmhd_s4_torus --map."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv")
    parser.add_argument("output")
    args = parser.parse_args()
    data = np.genfromtxt(args.csv, names=True, delimiter=",")
    nr = len(np.unique(data["r"]))
    r, theta, torus, rho0, rho = (data[name].reshape(-1, nr) for name in data.dtype.names)
    # Draw each FV cell with its actual four projected grid vertices.
    dr, dt = r[0, 1] - r[0, 0], theta[1, 0] - theta[0, 0]
    re = r[0, 0] + (np.arange(nr + 1) - 0.5) * dr
    te = theta[0, 0] + (np.arange(r.shape[0] + 1) - 0.5) * dt
    re, te = np.meshgrid(re, te)
    x, z = r * np.sin(theta), r * np.cos(theta)
    relative = np.ma.masked_where(torus <= 0, (rho - rho0) / rho0)
    fig, ax = plt.subplots(figsize=(8.3, 7.2), layout="constrained")
    ax.set_facecolor("#eeeeee")
    im = ax.pcolormesh(re * np.sin(te), re * np.cos(te), relative,
                       cmap="RdBu_r", norm=SymLogNorm(0.01, vmin=-1, vmax=1))
    ax.contour(x, z, (torus > 0).astype(float), levels=[0.5], colors="#222222",
               linewidths=1.2)
    ax.contour(x, z, torus, levels=[0.1], colors="#222222", linestyles="--",
               linewidths=0.9)
    ax.set(xlim=(3, 44), ylim=(-21, 21), aspect="equal",
           xlabel=r"$r\,\sin\theta\;/\;M$", ylabel=r"$r\,\cos\theta\;/\;M$",
           title=f"Tore de Fishbone–Moncrief · une orbite · {nr} × {r.shape[0]} cellules")
    ax.text(0.02, 0.985, "Trait plein · surface initiale\nPointillé · bord du cœur",
            transform=ax.transAxes, va="top", fontsize=9)
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.76, extend="both",
                      ticks=[-1, -0.1, -0.01, 0, 0.01, 0.1, 1])
    cb.set_ticklabels(["−100 %", "−10 %", "−1 %", "0", "+1 %", "+10 %", "+100 %"])
    cb.set_label("Variation locale de densité par rapport à l’état initial")
    fig.savefig(args.output, dpi=160)


if __name__ == "__main__":
    main()

