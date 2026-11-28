from matplotlib.figure import Figure
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist
import plotly.graph_objects as go

from analytics.contacts import (
    build_contact_graph,
    consensus_contact_graph,
    contact_frequency_matrix,
)

def _contact_matrix(results, sequence):
    graphs = [build_contact_graph(r["structure"]) for r in results]
    consensus = consensus_contact_graph(graphs)
    return contact_frequency_matrix(consensus, len(sequence))

def contact_heatmap_from_runs(results, sequence):
    """Heatmap of how often each residue pair is in contact in the lowest-energy structures."""
    if not results:
        return None

    matrix = _contact_matrix(results, sequence)

    fig = go.Figure(
        data=go.Heatmap(
            z=matrix,
            colorscale="Viridis",
            zmin=0.0,
            zmax=1.0,
            colorbar=dict(title="Fraction of runs"),
        )
    )
    fig.update_layout(
        xaxis_title="Residue index",
        yaxis_title="Residue index",
        height=400,
        margin=dict(l=0, r=0, t=30, b=0),
    )
    return fig

def contact_dendrogram_from_runs(results, sequence):
    """Hierarchical clustering (average linkage, Euclidean) of residues by contact profile."""
    if not results or len(sequence) < 2:
        return None

    matrix = _contact_matrix(results, sequence)
    if not matrix.any():
        return None  # no contacts: every residue has the same (empty) profile

    Z = linkage(pdist(matrix, metric="euclidean"), method="average")

    labels = [f"{aa}{i}" for i, aa in enumerate(sequence)]
    fig = Figure(figsize=(4, 5))
    ax = fig.subplots()
    dendrogram(Z, orientation="right", labels=labels, ax=ax, leaf_font_size=8)
    ax.set_xlabel("Euclidean distance between contact profiles")
    fig.tight_layout()
    return fig