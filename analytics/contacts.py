import itertools
from collections import defaultdict
import numpy as np

def build_contact_graph(structure):
    """Build a contact graph from a folded structure."""
    residues = structure["residues"]
    positions = {r["index"]: (r["x"], r["y"], r["z"]) for r in residues}
    graph = {}

    # Check all unordered residue pairs
    for i, j in itertools.combinations(sorted(positions), 2):
        if abs(i - j) <= 1:
            continue  # skip covalently bonded neighbours
        # Contact if residues occupy face-adjacent lattice sites
        distance = sum(abs(a - b) for a, b in zip(positions[i], positions[j]))
        if distance == 1:
            graph[(i, j)] = 1.0  # binary contact
    return graph

def consensus_contact_graph(graphs):
    """Fraction of structures (one per run) in which each contact is present."""
    consensus = defaultdict(float)
    # Count contact occurrences across runs
    for g in graphs:
        for edge in g:
            consensus[edge] += 1.0
    # Normalize by number of runs to obtain frequencies
    n = len(graphs)
    for edge in consensus:
        consensus[edge] /= n
    return dict(consensus)

def contact_frequency_matrix(consensus, n_residues):
    """Convert a contact graph into a symmetric contact-frequency matrix."""
    M = np.zeros((n_residues, n_residues))
    # Matrix entry (i, j) = fraction of structures in which residues i and j are in contact
    for (i, j), w in consensus.items():
        M[i, j] = w
        M[j, i] = w  # enforce symmetry
    return M