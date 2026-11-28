import streamlit as st

from ui.panels.toolbar import toolbar, run_simulations
from ui.panels.playback import sidebar_runs
from ui.panels.analytics import analytics_panel
from ui.panels.export import export_tools
from ui.plots.lattice import plot_lattice_3d
from utils.io import load_residue_props

def get_best_step_for_run(result):
    """
    Return a step-like dict representing the lowest-energy conformation
    for a given run.
    """
    return result.get("best_step")

def workspace():
    """Render main workspace with simulation controls and visualization."""
    residue_props = load_residue_props()

    if not st.session_state.get("results"):
        # First entry into workspace (run an initial simulation)
        run_simulations(residue_props)

    toolbar(residue_props)

    cols = st.columns([1.2, 3, 1.5])

    with cols[0]:
        sidebar_runs()
        export_tools()

    results = st.session_state.get("results", [])
    if not results:
        return

    current_run_idx = st.session_state["current_run_index"]
    current_result = results[current_run_idx]

    with cols[1]:
        color_mode = st.radio(
            "Coloring",
            options=["Hydrophobicity", "Local energy", "Charge"],
            horizontal=True,
            key="color_mode",
        )

        best_step = get_best_step_for_run(current_result)
        if best_step is not None:
            fig = plot_lattice_3d(
                best_step,
                residue_props=residue_props,
                sequence=st.session_state.get("sequence", ""),
                color_mode=color_mode,
            )
            st.plotly_chart(fig)
            st.caption("Showing lowest-energy conformation for the selected run.")
        else:
            st.info("No conformation recorded for this run.")

    with cols[2]:
        analytics_panel()

    # Allow returning to the landing page to enter a new peptide
    st.markdown("---")
    if st.button("Return to start page"):
        st.session_state["view"] = "landing"
        st.session_state["results"] = []
        st.session_state["sequence"] = ""
        st.rerun()