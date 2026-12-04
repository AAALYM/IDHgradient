"""Plot held-out expression across matched CAPITAL nodes for real terminal pairs."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from path_support import IDENTITY_MARKERS


def plot(directory, labels):
    # Keep aligned positions and insert gaps instead of connecting absent nodes.
    paths = pd.read_csv(directory / "paths.csv")
    trends = pd.read_csv(directory / "held_marker_node_trends.csv")
    for row in paths.loc[paths.paired_leaf & paths.both_end_occupied].itertuples():
        profile = trends.loc[
            trends.alignment.eq(row.alignment) & trends.marker.isin(IDENTITY_MARKERS)
        ]
        fig, axes = plt.subplots(2, 2, figsize=(8, 6), layout="constrained", sharex=True)
        for marker, axis in zip(IDENTITY_MARKERS, axes.flat):
            table = profile.loc[profile.marker.eq(marker)].pivot(
                index="position", columns="side", values="mean"
            ).reindex(range(row.length))
            for side, color, label in zip(("a", "b"), ("#1D6584", "#A74D3D"), labels):
                axis.plot(table.index, table[side], marker="o", color=color, label=label)
            axis.set_title(marker.removeprefix("held_") + " panel")
            axis.set_ylabel("Mean log-normalized expression")
            axis.grid(axis="y", alpha=0.2)
        axes[1, 0].set_xlabel("Aligned node position")
        axes[1, 1].set_xlabel("Aligned node position")
        axes[0, 1].legend(loc="best", frameon=False)
        fig.suptitle(f"CAPITAL path {row.alignment}")
        fig.savefig(directory / f"{row.alignment}_held_marker_trends.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pair", type=Path)
    parser.add_argument("labels", nargs=2)
    args = parser.parse_args()
    plot(args.pair, args.labels)
