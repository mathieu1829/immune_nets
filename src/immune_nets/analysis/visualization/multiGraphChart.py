
import pandas as pd
from pathlib import Path

from immune_nets.analysis.visualization.graphVisualization import graphVisualization
from immune_nets.creation.algorithms.simpleVectorBetaDistance import simpleVectorBetaDistance
from immune_nets.creation.distance.alignment import sequenceAligner
from immune_nets.factories import ImmuneRepertoireFactory

from tests.utils.cdr3SetGenerator import *
from matplotlib import pyplot as plt


def multiGraphChart(groups, immuneNets, filename):
    fig, axes = plt.subplots(
        nrows=1,
        ncols=len(groups),
        figsize=(15, 10)
    )

    if len(groups) == 1:
        axes = [axes]

    for group_num, group in enumerate(groups):
        axes[group_num].set_title(
            group,
            loc="left",
            fontsize=20,
            fontweight="bold"
        )

        graphVisualization(
            immuneNets[group_num],
            axes[group_num]
        )

    plt.savefig(filename)
    plt.close(fig)


if __name__ == "__main__":

    root_dir = Path.cwd()

    csv_path = root_dir / "post_selection_sample.csv"

    # --------------------------------------------------
    # Load original repertoire
    # --------------------------------------------------

    repertoire = ImmuneRepertoireFactory.fromCSVTest(csv_path)
    repertoire_healthy = ImmuneRepertoireFactory.fromCSVTest(csv_path)

    

    # --------------------------------------------------
    # Generate a small related subset
    # --------------------------------------------------

    distance_fun = sequenceAligner("BLOSUM62")

    generator = cdr3SetGenerator()

    related_sequences = generator.generateRelatedSubset(
        n=10,
        distance=0.3,
        distanceFun=distance_fun
    )

    # --------------------------------------------------
    # Convert generated sequences into clonotype rows
    # --------------------------------------------------

    related_df = pd.DataFrame({
        "tcrb_aa": related_sequences,
        "frequency": 1
    })

    # --------------------------------------------------
    # Add related sequences to original repertoire
    # --------------------------------------------------

    combined = pd.concat(
        [repertoire.clones, related_df],
        ignore_index=True
    )

    # Merge identical TCRs and sum their frequencies
    combined = (
        combined.groupby("tcrb_aa", as_index=False)
        ["frequency"].sum()
    )

    # Recalculate proportions
    combined["proportion"] = (
        combined["frequency"] / combined["frequency"].sum()
    )

    repertoire.clones = combined

    # --------------------------------------------------
    # Construct immune network
    # --------------------------------------------------

    groups = ["healthy + related subset", "healthy"]

    immuneNets = [
        simpleVectorBetaDistance(
            repertoire=repertoire,
            distance=distance_fun,
            threshold=0.21
        ),
        simpleVectorBetaDistance(
            repertoire=repertoire_healthy,
            distance=distance_fun,
            threshold=0.21
        )
    ]

    # --------------------------------------------------
    # Visualize
    # --------------------------------------------------

    multiGraphChart(
        groups,
        immuneNets,
        root_dir / "immune_network.png"
    )

    
