import numpy as np

def structure_contacts(structure):
    """Set of non-bonded contacts (i, j), i < j, of a structure dict."""
    residues = structure["residues"]
    where = {(r["x"], r["y"], r["z"]): r["index"] for r in residues}
    contacts = set()
    for (x, y, z), i in where.items():
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            j = where.get((x + dx, y + dy, z + dz))
            if j is not None and abs(i - j) > 1:
                contacts.add((min(i, j), max(i, j)))
    return contacts

def native_contacts(results):
    """Contacts of the lowest-energy structure found over all runs (the reference)."""
    best = min(results, key=lambda r: r["min_energy"])
    return structure_contacts(best["structure"])

def landscape_samples(results):
    """Per-sample (contacts, Q, energy) arrays pooled over runs."""
    native = native_contacts(results)
    n_ref = len(native)
    xs, qs, es = [], [], []
    for r in results:
        ens = r["ensemble"]
        for k, energy in enumerate(ens["energies"]):
            xs.append(ens["n_contacts"][k])
            qs.append(len(native.intersection(ens["contacts"][k])) / n_ref if n_ref else np.nan)
            es.append(energy)
    return np.array(xs, float), np.array(qs, float), np.array(es, float), n_ref

def landscape_grid(x, q, energy, n_ref, max_q_bins=20):
    """
    Bin samples on (contacts, Q) and return a free-energy-like map.
    F = -ln(P / P_max) over occupied bins (0 at the most visited bin), 
    in units of kT at the mixed sampling temperatures. 
    """
    x_edges = np.arange(int(x.min()) - 0.5, int(x.max()) + 1.5, 1.0)
    if n_ref <= max_q_bins:
        q_edges = (np.arange(n_ref + 2) - 0.5) / n_ref  # one bin per possible Q value
        q_c = np.arange(n_ref + 1) / n_ref
    else:
        q_edges = np.linspace(0, 1, max_q_bins + 1)
        q_edges[0], q_edges[-1] = -1e-9, 1 + 1e-9
        q_c = 0.5 * (q_edges[:-1] + q_edges[1:])
    counts, _, _ = np.histogram2d(x, q, bins=[x_edges, q_edges])
    e_sum, _, _ = np.histogram2d(x, q, bins=[x_edges, q_edges], weights=energy)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_e = np.where(counts > 0, e_sum / counts, np.nan)
        prob = counts / counts.sum()
        F = np.where(counts > 0, -np.log(prob / prob.max()), np.nan)
    x_c = 0.5 * (x_edges[:-1] + x_edges[1:])
    return x_c, q_c, F.T, mean_e.T, counts.T