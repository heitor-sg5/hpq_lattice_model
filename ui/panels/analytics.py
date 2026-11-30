import streamlit as st

from analytics.statistics import compute_statistics_table
from ui.plots.energy import plot_energy_vs_step_interactive, plot_energy_multi_runs
from ui.plots.ensemble import plot_sampled_energy_histogram
from ui.plots.landscape import plot_landscape
from ui.plots.moves import plot_moves_histogram_single, plot_moves_histogram_multi
from ui.plots.contacts import (
    SOURCES,
    contact_heatmap_from_runs,
    contact_dendrogram_from_runs,
)

def analytics_panel():
    """Render analytics panel with tabs for different visualizations."""
    results = st.session_state.get("results", [])
    if not results:
        return

    tabs = st.tabs(["Energy", "Ensemble", "Landscape", "Moves", "Contacts", "Contact dendrogram"])

    with tabs[0]:
        if len(results) == 1:
            fig = plot_energy_vs_step_interactive(results[0]["trajectory"])
        else:
            fig = plot_energy_multi_runs([r["trajectory"] for r in results])
        st.plotly_chart(fig)

    with tabs[1]:
        st.plotly_chart(plot_sampled_energy_histogram(results))

    with tabs[2]:
        figs = plot_landscape(results)
        if figs is not None:
            c1, c2 = st.columns(2)
            c1.plotly_chart(figs[0])
            c2.plotly_chart(figs[1])
        else:
            st.info("The lowest-energy structure has no contacts, so there is no landscape to show.")

    with tabs[3]:
        if len(results) == 1:
            fig = plot_moves_histogram_single(results[0])
        else:
            fig = plot_moves_histogram_multi(results)
        st.plotly_chart(fig)

    seq = st.session_state.get("sequence", "")

    with tabs[4]:
        source = st.radio("Contacts from", SOURCES, key="contact_source", horizontal=True)
        fig = contact_heatmap_from_runs(results, seq, source)
        if fig is not None:
            st.plotly_chart(fig)
            if source == SOURCES[0]:
                st.caption("Fraction of sampled conformations (pooled over runs) with each contact.")
            else:
                st.caption("Fraction of runs whose lowest-energy structure has each contact.")

    with tabs[5]:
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