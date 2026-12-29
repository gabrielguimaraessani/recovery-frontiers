"""Recreate the two vector figures from the distributed tables."""

import csv
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FixedFormatter


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


ink, teal, red, gold = "#172e46", "#006e66", "#ac4525", "#a07918"
plt.rcParams.update(
    {
        "font.size": 9,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#b8ced6",
        "pdf.fonttype": 42,
    }
)


def pair():
    fig, axes = plt.subplots(1, 2, figsize=(9.25, 2.98))
    fig.subplots_adjust(left=0.08, right=0.982, bottom=0.2, top=0.836, wspace=0.35)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d9e5eb", lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=2.5)
    return fig, *axes


def save(fig, name):
    fig.savefig(name + ".pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def directional(ax):
    rows = [row for row in read("mismatch") if int(row["a"]) == 1]
    directions = (
        ("real", "Real", teal, "o"),
        ("imag", "Imaginary", red, "s"),
        ("diagonal", "Diagonal", ink, "^"),
        ("balanced", "Balanced", gold, "D"),
    )
    for direction, label, color, marker in directions:
        d = sorted(
            (row for row in rows if row["direction"] == direction),
            key=lambda row: int(row["m"]),
        )
        ax.plot(
            [int(row["m"]) for row in d],
            [float(row["ratio"]) for row in d],
            marker=marker,
            lw=1.2,
            ms=3.5,
            color=color,
            label=label,
        )
    ax.set_xscale("log", base=2)
    ticks = [16, 64, 256, 1024]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FixedFormatter(list(map(str, ticks))))
    ax.set(xlabel="Continued-fraction digit m", ylabel="Numerical gain / leading gain", ylim=(0.98, 2.05))
    ax.axhline(1, linewidth=0.6, color=ink, linestyle="--")
    ax.legend(loc="upper right", ncol=2, frameon=False, fontsize=8, columnspacing=1)


def overview():
    fig, a, b = pair()
    rows = [r for r in read("sweep") if int(r["m"]) == 338]
    x = np.array([int(r["extra"]) for r in rows])
    y = 50 * np.array([float(r["ratio_lo"]) + float(r["ratio_hi"]) for r in rows])
    a.set_title("A   Minimax risk at degree 339", loc="left", fontsize=11, pad=10)
    a.set_xlabel("Number of additional readings")
    a.set_ylabel("Original error retained (%)")
    a.set_xscale("log")
    a.plot(x, y, "o-", color=teal, ms=2.6)
    a.set(xlim=(0.9, 210), ylim=(0, 55))
    ticks = [1, 3, 8, 20, 60, 168]
    a.xaxis.set_major_locator(FixedLocator(ticks))
    a.xaxis.set_major_formatter(FixedFormatter(list(map(str, ticks))))
    a.scatter(x[-1], y[-1], color=red, s=24, zorder=3)
    a.annotate(
        "0.6985% at 168",
        xy=(168, y[-1]),
        xytext=(15, 19),
        color=red,
        arrowprops=dict(arrowstyle="-", color=red),
    )
    b.set_title(
        "B   Directional recovery", loc="left", fontsize=11, pad=10
    )
    directional(b)
    save(fig, "overview")


if __name__ == "__main__":
    overview()


def masks():
    fig, a, b = pair()
    d = read("sweep")
    x = np.array([int(r["extra"]) for r in d])
    count = np.array([int(r["early_count"]) for r in d])
    alpha = 2 / (338 + np.sqrt(338 * 340))
    s = np.pi * (x + 1) * alpha
    curve = np.arctan2(np.sin(s), 2 + np.cos(s)) / (np.pi * alpha)
    a.set_title("A   Where the omissions change side", loc="left", fontsize=11, pad=10)
    a.plot(x, (x + 1) / 3, "--", lw=1.4, color=red, label="One third of a")
    a.step(x, count, where="mid", lw=1.5, color=teal, label="Certified count")
    a.set_ylabel("Early omissions")
    a.legend(loc="upper left", frameon=False)
    b.set_title("B   Error of the curved prediction", loc="left", fontsize=11, pad=10)
    b.scatter(x, count - curve, s=8, color=teal, linewidth=0)
    b.axhline(0, lw=0.7, color=ink)
    b.set_ylabel("Count minus predicted location")
    for ax in a, b:
        ax.set(xlim=(0, 170), xticks=[1, 40, 80, 120, 168])
        ax.set_xlabel("Number of additional readings")
    save(fig, "masks")


if __name__ == "__main__":
    masks()
