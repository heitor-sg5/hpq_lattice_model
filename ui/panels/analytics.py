import streamlit as st

from analytics.statistics import compute_statistics_table
from ui.plots.energy import plot_energy_vs_step_interactive, plot_energy_multi_runs
from ui.plots.temperature import plot_temperature_vs_step_interactive, plot_temperature_multi_runs
from ui.plots.moves import plot_moves_histogram_single, plot_moves_histogram_multi
from ui.plots.contacts import contact_heatmap_from_runs, contact_dendrogram_from_runs

def analytics_panel():
    """Render analytics panel with tabs for different visualizations."""
    results = st.session_state.get("results", [])
    if not results:
        return

    tabs = st.tabs(["Energy", "Temperature", "Moves", "Contacts", "Contact dendrogram"])

    with tabs[0]:
        if len(results) == 1:
            fig = plot_energy_vs_step_interactive(results[0]["trajectory"])
        else:
            fig = plot_energy_multi_runs([r["trajectory"] for r in results])
        st.plotly_chart(fig)

    with tabs[1]:
        if len(results) == 1:
            fig = plot_temperature_vs_step_interactive(results[0]["trajectory"])
        else:
            fig = plot_temperature_multi_runs([r["trajectory"] for r in results])
        st.plotly_chart(fig)

    with tabs[2]:
        if len(results) == 1:
            fig = plot_moves_histogram_single(results[0])
        else:
            fig = plot_moves_histogram_multi(results)
        st.plotly_chart(fig)

    with tabs[3]:
        seq = st.session_state.get("sequence", "")
        fig = contact_heatmap_from_runs(results, seq)
        if fig is not None:
            st.plotly_chart(fig)
            st.caption("Fraction of runs whose lowest-energy structure has each contact.")

    with tabs[4]:
        seq = st.session_state.get("sequence", "")
        fig = contact_dendrogram_from_runs(results, seq)
        if fig is not None:
            st.pyplot(fig)
        else:
            st.info(
                "The dendrogram needs at least two residues and at least one "
                "contact in the lowest-energy structures."
            )

    # Statistics table below all charts
    st.markdown("---")
    st.markdown("**Simulation Statistics**")
    seq = st.session_state.get("sequence", "")
    stats_df = compute_statistics_table(results, seq)
    st.dataframe(stats_df, hide_index=True)