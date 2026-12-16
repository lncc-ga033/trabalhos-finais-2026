#!/usr/bin/python3
"""Plots for the 2D Taylor-Green vortex run (./ns).

Reads, from the results directory written by ./ns (default ../results):
  tg_convergence_k=<k>.csv   n,h,u_l2,u_h1,p_l2   (one row per mesh, one file per order)
  tg_solution.csv            x,y,u,v,p            (finest mesh, regular grid)
and writes into this folder:
  tg_convergence.png   log-log L2 errors vs h for all orders, with reference slopes
  tg_streamlines.png   streamlines over speed, and pressure contours

Usage:  python3 plots/plots.py [--results DIR] [--show]
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def load_csv(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def load_convergence(results):
    """Return {k: structured array}, sorted by k."""
    data = {}
    for f in results.glob("tg_convergence_k=*.csv"):
        k = int(f.stem.split("=")[1])
        data[k] = load_csv(f)
    if not data:
        raise FileNotFoundError(f"no tg_convergence_k=*.csv in {results}")
    return dict(sorted(data.items()))


def observed_rates(h, e):
    return np.log(e[:-1] / e[1:]) / np.log(h[:-1] / h[1:])


def plot_convergence(results, out):
    data = load_convergence(results)
    cmap = plt.get_cmap("tab10")

    # (column, ylabel, title, reference slope as a function of k)
    panels = [("u_l2", r"$\|u - u_h\|_{L^2}$", "Velocity", lambda k: k + 1),
              ("p_l2", r"$\|p - p_h\|_{L^2}$", "Pressure", lambda k: k)]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, (key, ylabel, title, slope_of) in zip(axes, panels):
        for i, (k, d) in enumerate(data.items()):
            h, e = d["h"], d[key]
            color = cmap(i)
            ax.loglog(h, e, "o-", color=color, label=rf"$k={k}$")
            # Reference slope anchored at the finest mesh.
            s = slope_of(k)
            ax.loglog(h, e[-1] * (h / h[-1]) ** s, "--", color=color,
                      alpha=0.5, label=rf"$O(h^{{{s}}})$")
        ax.set_xlabel("h")
        ax.set_ylabel(ylabel)
        ax.set_title(f"{title}, $Q_k/Q_{{k-1}}$")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(ncol=2, fontsize=8)

    fig.suptitle("Taylor-Green vortex, Re = 100, final time error")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")

    # Observed rates, for the record (and for the paper table).
    for key, _, title, slope_of in panels:
        print(f"\n{title} (L2):")
        for k, d in data.items():
            r = observed_rates(d["h"], d[key])
            print(f"  k={k}: rates {np.round(r, 2)} (optimal {slope_of(k)})")


def plot_streamlines(results, out):
    d = load_csv(results / "tg_solution.csv")
    m = int(round(np.sqrt(d.size)))
    grid = lambda k: d[k].reshape(m, m)  # rows: y, columns: x
    x, y, u, v, p = (grid(k) for k in ("x", "y", "u", "v", "p"))
    speed = np.hypot(u, v)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))

    ax = axes[0]
    cf = ax.contourf(x, y, speed, levels=30, cmap="viridis")
    ax.streamplot(x[0], y[:, 0], u, v, color="white", density=1.4,
                  linewidth=0.7, arrowsize=0.8)
    fig.colorbar(cf, ax=ax, label="|u|")
    ax.set_title("Streamlines over speed")

    ax = axes[1]
    cf = ax.contourf(x, y, p, levels=30, cmap="RdBu_r")
    ax.contour(x, y, p, levels=15, colors="k", linewidths=0.4)
    fig.colorbar(cf, ax=ax, label="p")
    ax.set_title("Pressure")

    for ax in axes:
        ax.set_xlim(x.min(), x.max())
        ax.set_ylim(y.min(), y.max())
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--results", type=Path, default=HERE.parent / "results",
                    help="directory with the CSV files written by ./ns")
    ap.add_argument("--show", action="store_true", help="also open the figures")
    args = ap.parse_args()

    plot_convergence(args.results, HERE / "tg_convergence.png")
    plot_streamlines(args.results, HERE / "tg_streamlines.png")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()