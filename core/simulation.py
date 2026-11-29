import random
import time
from collections import Counter

from model.chain import PeptideChain
from model.lattice import Lattice
from folding.energy import EnergyModel
from folding.relax import relax_chain

def run_simulation(
    sequence,
    residue_props,
    steps,
    seed,
    run_id=0,
    T_start=2.0,
    T_end=0.5,
    alpha=0.2,
    eps_HH=1.0,
    eps_HP=0.3,
    eps_PP=0.1,
    eps_Q=1.0,
    pivot_p=0.25,
    crankshaft_p=0.5,
    sample_frac=0.5,
    sample_every=10,
):
    """
    Run a single Monte Carlo simulation.

    ``run_id`` is a 0-based run index. Each (seed, run_id) pair gets its own
    random generator, so runs never share a stream and run 0 of a multi-run
    experiment is identical to a single run with the same seed.

    Set T_end equal to T_start for a fixed-temperature (equilibrium) run.

    Returns a dictionary with simulation results including:
    - initial_energy, final_energy, min_energy
    - min_step (step at which the lowest energy was first reached; None = starting chain)
    - move_counts (accepted moves by type)
    - runtime
    - structure (lowest-energy conformation)
    - best_step (positions and local energies of that conformation)
    - ensemble (contact frequencies and energies sampled in the last part of the run)
    - trajectory
    """
    steps = int(steps)
    if steps < 1:
        raise ValueError("steps must be at least 1.")
    if T_start <= 0 or T_end <= 0:
        raise ValueError("Temperatures must be positive.")

    rng = random.Random(f"{seed}:{run_id}")
    run_tag = f"run_{run_id + 1}"

    start_time = time.time()

    lattice = Lattice()
    chain = PeptideChain(residue_props=residue_props, lattice=lattice)
    chain.initialize_linear(sequence)

    energy_model = EnergyModel(
        alpha=alpha,
        eps_HH=eps_HH,
        eps_HP=eps_HP,
        eps_PP=eps_PP,
        eps_Q=eps_Q,
    )
    initial_energy = energy_model.compute_total_energy(
        energy_model.compute_local_energies(chain)
    )

    trajectory, best_chain, ensemble = relax_chain(
        chain,
        lattice,
        energy_model,
        rng,
        n_steps=steps,
        T_start=T_start,
        T_end=T_end,
        pivot_p=pivot_p,
        crankshaft_p=crankshaft_p,
        sample_frac=sample_frac,
        sample_every=sample_every,
    )

    # Best (lowest-energy) conformation structure
    structure = best_chain.get_structure()

    # Snapshot of the best conformation for visualization
    best_local_energies = energy_model.compute_local_energies(best_chain)
    best_positions = [
        {
            "index": c.index,
            "x": c.position[0],
            "y": c.position[1],
            "z": c.position[2],
        }
        for c in best_chain.residues
    ]
    best_step = {
        "positions": best_positions,
        "local_energies": best_local_energies,
    }
    runtime = time.time() - start_time

    move_counts = Counter(
        step["move_type"] for step in trajectory if step["accepted"]
    )

    final_energy = trajectory[-1]["total_energy"]
    min_energy = energy_model.compute_total_energy(best_local_energies)
    # first step at which the best conformation was reached
    min_step = next(
        (s["step"] for s in trajectory if s["total_energy"] <= min_energy + 1e-9), None
    )

    return {
        "run_tag": run_tag,
        "initial_energy": initial_energy,
        "final_energy": final_energy,
        "min_energy": min_energy,
        "min_step": min_step,
        "move_counts": dict(move_counts),
        "runtime": runtime,
        "structure": structure,
        "best_step": best_step,
        "ensemble": ensemble,
        "trajectory": trajectory
    }