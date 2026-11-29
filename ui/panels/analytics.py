import streamlit as st

from analytics.statistics import compute_statistics_table
from ui.plots.energy import plot_energy_vs_step_interactive, plot_energy_multi_runs
from ui.plots.ensemble import plot_sampled_energy_histogram
from ui.plots.moves import plot_moves_histogram_single, plot_moves_histogram_multi
from ui.plots.contacts import (
    SOURCES,
    contact_heatmap_from_runs,
    contact_dendrogram_from_runs,
)

def _temperature_note(trajectory):
    """One-line description of the temperature schedule."""
    t_first, t_last = trajectory[0]["temperature"], trajectory[-1]["temperature"]
    if abs(t_first - t_last) < 1e-12:
        return f"Fixed temperature T = {t_first:.3g}."
    return f"Annealing: T falls exponentially from {t_first:.3g} to {t_last:.3g}."

def _ensemble_note(results):
    """Where the sampled ensemble comes from, and whether it is an equilibrium sample."""
    e = results[0]["ensemble"]
    window = f"every 10th step of the last 50% of each run ({sum(r['ensemble']['n_samples'] for r in results)} samples)"
    return (
        f"Sampled {window}, while T fell from {e['T_first']:.3g} to {e['T_last']:.3g}. "
        "This mixes temperatures, so it describes where the runs ended up, not an equilibrium average."
    )

def analytics_panel():
    """Render analytics panel with tabs for different visualizations."""
    results = st.session_state.get("results", [])
    if not results:
        return

    tabs = st.tabs(["Energy", "Ensemble", "Moves", "Contacts", "Contact dendrogram"])

    with tabs[0]:
        if len(results) == 1:
            fig = plot_energy_vs_step_interactive(results[0]["trajectory"])
        else:
            fig = plot_energy_multi_runs([r["trajectory"] for r in results])
        st.plotly_chart(fig)
        st.caption(_temperature_note(results[0]["trajectory"]))

    with tabs[1]:
        st.plotly_chart(plot_sampled_energy_histogram(results))
        st.caption(_ensemble_note(results))

    with tabs[2]:
        if len(results) == 1:
            fig = plot_moves_histogram_single(results[0])
        else:
            fig = plot_moves_histogram_multi(results)
        st.plotly_chart(fig)

    seq = st.session_state.get("sequence", "")

    with tabs[3]:
        source = st.radio("Contacts from", SOURCES, key="contact_source", horizontal=True)
        fig = contact_heatmap_from_runs(results, seq, source)
        if fig is not None:
            st.plotly_chart(fig)
            if source == SOURCES[0]:
                st.caption("Fraction of sampled conformations (pooled over runs) with each contact.")
            else:
                st.caption("Fraction of runs whose lowest-energy structure has each contact.")

    with tabs[4]:
        fig = contact_dendrogram_from_runs(results, seq, st.session_state["contact_source"])
        if fig is not None:
            st.pyplot(fig)
        else:
            st.info(
                "The dendrogram needs at least two residues and at least one "
                "contact in the chosen conformations."
            )

    # Statistics table below all charts
    st.markdown("---")
    st.markdown("**Simulation Statistics**")
    stats_df = compute_statistics_table(results, seq)
    st.dataframe(stats_df, hide_index=True)