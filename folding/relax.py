import copy
import math

import numpy as np

from folding.moves import propose_move, apply_move

def _sample_contacts(counts, chain):
    """Add the chain's non-bonded contacts to a symmetric count matrix."""
    lattice = chain.lattice
    pairs = []
    for cube in chain.residues:
        for nbr in lattice.get_neighbours(cube.position):
            other = lattice.get_cube(nbr)
            if other is not None and other.index > cube.index + 1:
                counts[cube.index, other.index] += 1
                counts[other.index, cube.index] += 1
                pairs.append((cube.index, other.index))
    return pairs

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
    sample_frac=0.5,
    sample_every=10,
):
    """
    Metropolis Monte Carlo with exponential (geometric) annealing."""
    if n_steps < 1:
        raise ValueError("n_steps must be at least 1.")
    if T_start <= 0 or T_end <= 0:
        raise ValueError("Temperatures must be positive.")
    if not 0 < sample_frac <= 1 or sample_every < 1:
        raise ValueError("sample_frac must be in (0, 1] and sample_every at least 1.")

    trajectory = []
    n = len(chain.residues)

    old_energy = energy_model.compute_total_energy(energy_model.compute_local_energies(chain))
    best_energy = old_energy
    best_chain = copy.deepcopy(chain)  # the starting conformation is a candidate too
    ratio = T_end / T_start

    sample_start = int(n_steps * (1 - sample_frac))
    contact_counts = np.zeros((n, n))
    sample_energies = []
    sample_T = []
    sample_contacts = []

    for step in range(n_steps):
        fraction = step / (n_steps - 1) if n_steps > 1 else 0.0
        temperature = T_start * ratio ** fraction

        move_type, move = propose_move(chain, rng, pivot_p, crankshaft_p)
        if move is None:
            valid, accepted, delta_E = False, False, 0.0
        else:
            valid = True
            # Save old positions for rollback, then apply the move
            affected = move["cube_indices"]
            old_positions = {i: chain.residues[i].position for i in affected}
            apply_move(chain, move)

            new_energy = energy_model.compute_total_energy(
                energy_model.compute_local_energies(chain)
            )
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
            "valid": valid,
            "move_type": move_type,
            "total_energy": old_energy,  # energy of the current chain after this step
        })

        # Ensemble sampling window (rejected / illegal steps count: the chain stays put)
        if step >= sample_start and (step - sample_start) % sample_every == 0:
            sample_contacts.append(_sample_contacts(contact_counts, chain))
            sample_energies.append(old_energy)
            sample_T.append(temperature)

    n_samples = len(sample_energies)
    ensemble = {
        "contact_freq": contact_counts / n_samples,
        "energies": sample_energies,
        "contacts": sample_contacts, 
        "n_contacts": [len(c) for c in sample_contacts],
        "n_samples": n_samples,
        "T_first": sample_T[0],
        "T_last": sample_T[-1],
    }
    return trajectory, best_chain, ensemble