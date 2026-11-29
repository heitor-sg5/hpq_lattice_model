import numpy as np
import pandas as pd
import plotly.graph_objects as go

from ui.colors import CLASS_COLORS, CLASS_NAMES
from ui.plots.sequence import residue_classes

def build_positions_from_step(step):
    """Extract positions from trajectory step."""
    positions = step["positions"]
    df = pd.DataFrame(positions)
    df = df.sort_values("index")
    return df

def build_color_values(df_positions, residue_props, local_energies, sequence, mode):
    """Build color values array based on selected mode."""
    if mode == "Hydrophobicity":
        vals = np.array(
            [residue_props[aa]["hydrophobicity"] for aa in sequence], dtype=float
        )
    elif mode == "Charge":
        vals = np.array([residue_props[aa]["charge"] for aa in sequence], dtype=float)
    elif mode == "Local energy":
        vals = np.array(
            [local_energies.get(int(idx), 0.0) for idx in df_positions["index"]],
            dtype=float,
        )
    else:
        vals = np.zeros(len(df_positions), dtype=float)
    return vals

def plot_lattice_3d(step, residue_props, sequence, color_mode,):
    """Create 3D Plotly figure of lattice structure."""
    df_pos = build_positions_from_step(step)
    local_energies = step.get("local_energies", {})

    x = df_pos["x"].to_numpy()
    y = df_pos["y"].to_numpy()
    z = df_pos["z"].to_numpy()
    labels = [f"{aa}{i + 1}" for i, aa in enumerate(sequence)] 

    fig = go.Figure()

    fig.add_trace(
        go.Scatter3d(
            x=x, y=y, z=z,
            mode="lines",
            line=dict(color="black", width=2),
            hoverinfo="skip",
            showlegend=False,
        )
    )

    if color_mode == "HPQ class":
        classes = np.array(residue_classes(sequence, residue_props))
        for cls in ("H", "P", "Q"):
            mask = classes == cls
            if not mask.any():
                continue
            fig.add_trace(
                go.Scatter3d(
                    x=x[mask], y=y[mask], z=z[mask],
                    mode="markers",
                    marker=dict(size=6, color=CLASS_COLORS[cls]),
                    text=[l for l, m in zip(labels, mask) if m],
                    hoverinfo="text",
                    name=CLASS_NAMES[cls],
                )
            )
    else:
        colors = build_color_values(df_pos, residue_props, local_energies, sequence, color_mode)
        vmax = max(abs(colors.min()), abs(colors.max())) if np.any(colors) else 1.0
        if vmax == 0:
            vmax = 1.0
        fig.add_trace(
            go.Scatter3d(
                x=x, y=y, z=z,
                mode="markers",
                marker=dict(
                    size=6,
                    color=colors,
                    colorscale="RdBu",
                    cmin=-vmax,
                    cmax=vmax,
                    colorbar=dict(title=color_mode),
                ),
                text=[f"{l}: {c:.2f}" for l, c in zip(labels, colors)],
                hoverinfo="text",
                showlegend=False,
            )
        )

    # N- and C-terminus markers
    fig.add_trace(
        go.Scatter3d(
            x=[x[0], x[-1]], y=[y[0], y[-1]], z=[z[0], z[-1]],
            mode="markers+text",
            marker=dict(size=11, symbol="diamond-open", color="#d62728"),
            text=["N", "C"],
            textposition="top center",
            textfont=dict(size=16, color="#d62728"),
            hovertext=["N-terminus", "C-terminus"],
            hoverinfo="text",
            name="Termini (N, C)",
        )
    )

    fig.update_layout(
        height=600,
        margin=dict(l=0, r=0, t=0, b=0),
        legend=dict(orientation="h", y=1.02, x=0),
        scene=dict(
            xaxis_title="X",
            yaxis_title="Y",
            zaxis_title="Z",
            aspectmode="data",
        ),
    )
    return fig