"""Figures for the simulation: tree-reconstruction accuracy and cost."""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd

mpl.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "savefig.dpi": 300,
                     "xtick.direction": "out", "ytick.direction": "out",
                     "figure.facecolor": "white"})

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
STYLE = {"marker":   ("#9fb3c8", "marker genes\n(10 core genes)"),
         "presence": ("#c3b091", "gene presence/absence\n(all families, binary)"),
         "aligned":  ("#e07b39", "aligned pangenome\n(all families, base level)")}


def accuracy(df):
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    for route, (c, lab) in STYLE.items():
        d = df[df.route == route].sort_values("n_genomes")
        ax.plot(d.n_genomes, d.rf_normalised, "o-", color=c, lw=1.8, ms=5, label=lab)
        ax.annotate(lab.split("\n")[0], (d.n_genomes.iloc[-1], d.rf_normalised.iloc[-1]),
                    xytext=(6, 0), textcoords="offset points", fontsize=7.5,
                    color=c, va="center")
    ax.set_xscale("log", base=2)
    ax.set_xticks(sorted(df.n_genomes.unique()))
    ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.set_xlabel("strains in the simulated species")
    ax.set_ylabel("normalised Robinson–Foulds distance\nfrom the true tree")
    ax.set_ylim(-0.04, 1.0)
    ax.set_xlim(7, 300)
    ax.text(0.015, 0.97, "0 = the true tree recovered exactly", transform=ax.transAxes,
            fontsize=7.5, va="top", color="#4a5560")
    ax.set_title("Only the base-level alignment keeps the tree as strains accumulate", loc="left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(RES / "accuracy.png")
    return fig


def cost(df):
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.6))
    for ax, col, ylab in zip(axes, ["seconds", "peak_mb"],
                             ["wall-clock seconds", "peak memory (MB)"]):
        for route, (c, lab) in STYLE.items():
            d = df[df.route == route].sort_values("n_genomes")
            ax.plot(d.n_genomes, d[col], "o-", color=c, lw=1.8, ms=5,
                    label=lab.split("\n")[0])
        ax.set_xscale("log", base=2)
        ax.set_xticks(sorted(df.n_genomes.unique()))
        ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
        ax.set_xlabel("strains in the simulated species")
        ax.set_ylabel(ylab)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].legend(frameon=False, loc="upper left")
    axes[0].set_title("The aligned route costs more", loc="left")
    axes[1].set_title("and the gap widens with strain count", loc="left")
    fig.tight_layout()
    fig.savefig(RES / "cost.png")
    return fig


if __name__ == "__main__":
    df = pd.read_csv(RES / "benchmark.csv")
    accuracy(df)
    cost(df)
    print("wrote", RES / "accuracy.png", "and", RES / "cost.png")
