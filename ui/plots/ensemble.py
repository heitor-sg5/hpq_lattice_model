import numpy as np
import plotly.graph_objects as go

def pooled_ensemble_energies(results):
    """All sampled energies from all runs."""
    return np.concatenate([np.asarray(r["ensemble"]["energies"], dtype=float) for r in results])

def plot_sampled_energy_histogram(results):
    """Histogram of energies sampled in the last part of every run, with the mean marked."""
    energies = pooled_ensemble_energies(results)
    fig = go.Figure(go.Histogram(x=energies, nbinsx=30, name="Sampled energies"))
    fig.add_vline(
        x=float(energies.mean()),
        line_dash="dash",
        annotation_text="mean",
        annotation_position="top",
    )
    fig.update_layout(
        xaxis_title="Total energy",
        yaxis_title="Samples",
        height=300,
        margin=dict(l=0, r=0, t=30, b=0),
        showlegend=False,
    )
    return fig