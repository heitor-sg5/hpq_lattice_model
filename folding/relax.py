import copy
import math

from folding.moves import propose_move, apply_move

def relax_chain(
    chain,
    lattice,
    energy_model,
    rng,
    n_steps=1000,
    T_start=2.0,
    T_end=0.5,
    pivot_p=0.25,
    crankshaft_p=0.5,
):
    """Metropolis Monte Carlo with exponential (geometric) annealing."""
    if n_steps < 1:
        raise ValueError("n_steps must be at least 1.")
    if T_start <= 0 or T_end <= 0:
        raise ValueError("Temperatures must be positive.")

    trajectory = []

    old_energy = energy_model.compute_total_energy(energy_model.compute_local_energies(chain))
    best_energy = old_energy
    best_chain = copy.deepcopy(chain)  # the starting conformation is a candidate too
    ratio = T_end / T_start

    for step in range(n_steps):
        fraction = step / (n_steps - 1) if n_steps > 1 else 0.0
        temperature = T_start * ratio ** fraction

        move_type, move = propose_move(chain, rng, pivot_p, crankshaft_p)
        if move is None:
            trajectory.append({
                "step": step,
                "temperature": temperature,
                "delta_E": 0.0,
                "accepted": False,
                "valid": False,
                "move_type": move_type,
                "total_energy": old_energy,
            })
            continue

        # Save old positions for rollback, then apply the move
        affected = move["cube_indices"]
        old_positions = {i: chain.residues[i].position for i in affected}
        apply_move(chain, move)

        new_energy = energy_model.compute_total_energy(energy_model.compute_local_energies(chain))
        delta_E = new_energy - old_energy

        accepted = delta_E <= 0 or rng.random() < math.exp(-delta_E / temperature)
        if accepted:
            old_energy = new_energy
            if old_energy < best_energy:
                best_energy = old_energy
                best_chain = copy.deepcopy(chain)
        else:
            # Roll back: free all moved sites first, then restore
            for idx in affected:
                lattice.remove_cube(chain.residues[idx])
            for idx, pos in old_positions.items():
                chain.residues[idx].set_position(pos)
                lattice.add_cube(chain.residues[idx])

        trajectory.append({
            "step": step,
            "temperature": temperature,
            "delta_E": delta_E,
            "accepted": accepted,
            "valid": True,
            "move_type": move_type,
            "total_energy": old_energy,  # energy of the current chain after this step
        })

    return trajectory, best_chain