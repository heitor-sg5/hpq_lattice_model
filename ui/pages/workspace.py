import numpy as np
import streamlit as st

from ui.panels.toolbar import toolbar, run_simulations, clear_toolbar_state
from ui.panels.playback import sidebar_runs
from ui.panels.analytics import analytics_panel
from ui.panels.export import export_tools
from ui.plots.lattice import plot_lattice_3d
from ui.plots.sequence import sequence_html
from utils.io import load_residue_props

def get_best_step_for_run(result):
    """
    Return a step-like dict representing the lowest-energy conformation
    for a given run.
    """
    return result.get("best_step")

def _found_at(result):
    """Text saying when a run reached its lowest energy."""
    step = result["min_step"]
    return "starting chain" if step is None else f"step {step}"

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
    best_idx = int(np.argmin([r["min_energy"] for r in results]))

    with cols[1]:
        # Lowest energy: selected run, and best of all runs when there are several
        metric_cols = st.columns(2 if len(results) > 1 else 1)
        metric_cols[0].metric(
            f"Lowest energy, run {current_run_idx + 1}",
            f"{current_result['min_energy']:.3f}",
            delta=f"reached at {_found_at(current_result)}",
            delta_color="off",
        )
        if len(results) > 1:
            best = results[best_idx]
            metric_cols[1].metric(
                f"Best of {len(results)} runs: run {best_idx + 1}",
                f"{best['min_energy']:.3f}",
                delta=f"reached at {_found_at(best)}",
                delta_color="off",
            )

        color_mode = st.radio(
            "Coloring",
            options=["HPQ class", "Hydrophobicity", "Local energy", "Charge"],
            horizontal=True,
            key="color_mode",
        )

        best_step = get_best_step_for_run(current_result)
        sequence = st.session_state.get("sequence", "")
        if best_step is not None:
            fig = plot_lattice_3d(
                best_step,
                residue_props=residue_props,
                sequence=sequence,
                color_mode=color_mode,
            )
            st.plotly_chart(fig)
            st.caption("Lowest-energy conformation of the selected run. N and C mark the chain termini.")
            st.markdown(sequence_html(sequence, residue_props), unsafe_allow_html=True)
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
        clear_toolbar_state()
        st.rerun()