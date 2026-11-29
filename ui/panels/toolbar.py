import streamlit as st

from core.config import DEFAULT_PARAMS
from core.simulation import run_simulation

def _widget_values(p):
    """Toolbar widget state (keys start with 'w_') for a parameter dictionary."""
    return {
        "w_T_start": float(p["T_start"]),
        "w_T_end": float(p["T_end"]),
        "w_alpha": float(p["alpha"]),
        "w_eps_HH": float(p["eps_HH"]),
        "w_eps_HP": float(p["eps_HP"]),
        "w_eps_PP": float(p["eps_PP"]),
        "w_eps_Q": float(p["eps_Q"]),
        "w_pivot_p": float(p["pivot_p"]),
        "w_crankshaft_p": float(p["crankshaft_p"]),
        "w_steps": int(p["steps"]),
        "w_seed": int(p["seed"]),
        "w_runs": int(p["runs"]),
    }

def reset_parameters():
    """Button callback: put every toolbar field back to its default (does not re-run)."""
    st.session_state["params"] = DEFAULT_PARAMS.copy()
    for key, value in _widget_values(DEFAULT_PARAMS).items():
        st.session_state[key] = value

def clear_toolbar_state():
    """Forget toolbar widget state so the next workspace visit starts from params."""
    for key in [k for k in st.session_state if k.startswith("w_")]:
        del st.session_state[key]

def run_simulations(residue_props):
    """Run simulations for all runs."""
    seq = st.session_state.get("sequence", "")
    params = st.session_state["params"]
    n_runs = int(params["runs"])
    T_start = float(params["T_start"])
    T_end = float(params["T_end"])

    progress = st.progress(0.0, text="Running simulations...")
    results = []
    for i in range(n_runs):
        r = run_simulation(
            sequence=seq,
            residue_props=residue_props,
            steps=int(params["steps"]),
            seed=int(params["seed"]),
            run_id=i,
            T_start=T_start,
            T_end=T_end,
            alpha=float(params["alpha"]),
            eps_HH=float(params["eps_HH"]),
            eps_HP=float(params["eps_HP"]),
            eps_PP=float(params["eps_PP"]),
            eps_Q=float(params["eps_Q"]),
            pivot_p=float(params["pivot_p"]),
            crankshaft_p=float(params["crankshaft_p"]),
        )
        results.append(r)
        progress.progress((i + 1) / n_runs, text=f"Run {i + 1} of {n_runs}")
    progress.empty()

    st.session_state["results"] = results
    st.session_state["current_run_index"] = 0
    st.session_state["current_step_index"] = 0

def toolbar(residue_props):
    """Render parameter toolbar."""
    params = st.session_state["params"]

    for key, value in _widget_values(params).items():
        st.session_state.setdefault(key, value)

    with st.container():
        cols = st.columns([2, 3, 3, 2])

        with cols[0]:
            st.markdown("**Temperature & Annealing**")
            params["T_start"] = st.number_input(
                "Initial T", min_value=0.01, step=0.1, key="w_T_start"
            )
            params["T_end"] = st.number_input(
                "Final T", min_value=0.01, step=0.1, key="w_T_end"
            )

        with cols[1]:
            st.markdown("**Energy scores**")
            params["alpha"] = st.number_input(
                "Solvent exposure (α)", min_value=0.0, step=0.05, key="w_alpha"
            )
            params["eps_HH"] = st.number_input(
                "Hydrophobic-hydrophobic (εHH)", min_value=0.0, step=0.1, key="w_eps_HH",
                help="Scaled by the mean hydrophobicity of the pair relative to 1.5 "
                     "(Ile-Ile is stronger than Ala-Ala).",
            )
            params["eps_HP"] = st.number_input(
                "Hydrophobic-polar/charged (εHP)", min_value=0.0, step=0.1, key="w_eps_HP"
            )
            params["eps_PP"] = st.number_input(
                "Polar-polar (εPP)", min_value=0.0, step=0.1, key="w_eps_PP"
            )
            params["eps_Q"] = st.number_input(
                "Charge-charge (εQQ)", min_value=0.0, step=0.1, key="w_eps_Q"
            )

        with cols[2]:
            st.markdown("**MC moves**")
            params["pivot_p"] = st.slider(
                "Pivot probability", min_value=0.0, max_value=1.0, key="w_pivot_p"
            )
            params["crankshaft_p"] = st.slider(
                "Crankshaft probability", min_value=0.0, max_value=1.0, key="w_crankshaft_p"
            )
            if params["pivot_p"] + params["crankshaft_p"] > 1.0:
                st.warning("Probabilities sum to more than 1: they will be normalised and no end/corner moves are attempted.")
            else:
                local_p = 1.0 - params["pivot_p"] - params["crankshaft_p"]
                st.caption(f"End/corner moves: {local_p:.0%} of proposals.")

        with cols[3]:
            st.markdown("**Randomness & steps**")
            params["steps"] = st.number_input(
                "MC steps", min_value=100, max_value=100000, step=100, key="w_steps"
            )
            params["seed"] = st.number_input("Seed", step=1, key="w_seed")
            params["runs"] = st.number_input(
                "Runs", min_value=1, max_value=1000, step=1, key="w_runs"
            )

        st.session_state["params"] = params

        button_cols = st.columns([1, 1, 6])
        with button_cols[0]:
            rerun = st.button("Re-run simulation", type="primary")
        with button_cols[1]:
            st.button("Reset parameters", on_click=reset_parameters,
                      help="Restore every field above to its default value (does not re-run).")
        if rerun:
            run_simulations(residue_props)
            st.rerun()