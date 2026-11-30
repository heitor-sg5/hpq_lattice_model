import numpy as np
import plotly.graph_objects as go

from analytics.landscape import landscape_samples, landscape_grid

def plot_landscape(results):
    """
    Free-energy-like maps of the sampled states: (2D map, 3D surface):
    x = total contacts, y = native-contact fraction Q (relative to the lowest-energy
    structure found), z = -ln(P / P_max) from the binned samples.
    """
    x, q, energy, n_ref = landscape_samples(results)
    if len(x) == 0 or not n_ref:
        return None
    x_c, q_c, F, mean_e, counts = landscape_grid(x, q, energy, n_ref)

    hover = np.stack([counts, mean_e], axis=-1)
    template = (
        "contacts %{x:.0f}<br>Q %{y:.2f}<br>F %{z:.2f}"
        "<br>samples %{customdata[0]:.0f}<br>mean E %{customdata[1]:.2f}<extra></extra>"
    )
    layout = dict(height=450, margin=dict(l=0, r=0, t=30, b=0))

    fig_2d = go.Figure(go.Heatmap(
        x=x_c, y=q_c, z=F, customdata=hover, hovertemplate=template,
        colorscale="Viridis_r", colorbar=dict(title="F"), xgap=1, ygap=1,
    ))
    fig_2d.update_layout(xaxis_title="Total contacts", yaxis_title="Native-contact fraction, Q", **layout)

    fig_3d = go.Figure(go.Surface(
        x=x_c, y=q_c, z=F, customdata=hover, hovertemplate=template,
        colorscale="Viridis_r", showscale=False,
    ))
    fig_3d.update_layout(scene=dict(
        xaxis_title="Total contacts",
        yaxis_title="Native-contact fraction, Q",
        zaxis_title="F = -ln(P/Pmax)",
    ), **layout)
    return fig_2d, fig_3d