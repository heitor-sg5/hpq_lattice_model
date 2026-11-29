H_REF = 1.5  # mean hydrophobicity

def classify(hydrophobicity, charge):
    """Classify a residue as 'Q' (charged), 'H' (hydrophobic) or 'P' (polar)."""
    if charge != 0:
        return "Q"
    if hydrophobicity > 0:
        return "H"
    return "P"

def residue_class(cube):
    """Classify a residue as 'Q' (charged), 'H' (hydrophobic) or 'P' (polar)."""
    return classify(cube.hydrophobicity, cube.charge)

class EnergyModel:
    def __init__(self, alpha=0.2, eps_HH=1.0, eps_HP=0.3, eps_PP=0.1, eps_Q=1.0):
        self.alpha = alpha # scales hydrophobic exposure energy
        self.eps_HH = eps_HH # energy gain for hydrophobic-hydrophobic contact
        self.eps_HP = eps_HP # energy penalty for hydrophobic-(polar or charged) contact
        self.eps_PP = eps_PP # energy gain for polar-polar contact
        self.eps_Q = eps_Q # magnitude of the charge-charge interaction

    def pair_energy(self, a, b):
        """Energy of one contact between two non-bonded residues."""
        ca, cb = residue_class(a), residue_class(b)
        if ca == "Q" and cb == "Q":
            # opposite charges attract (-eps_Q), like charges repel (+eps_Q)
            return -self.eps_Q if a.charge * b.charge < 0 else self.eps_Q
        if ca == "H" and cb == "H":
            # scaled by the mean hydrophobicity (Ile-Ile strongest, Ala-Ala weakest)
            scale = (a.hydrophobicity + b.hydrophobicity) / (2 * H_REF)
            return -self.eps_HH * scale # favorable, energy decreases
        if ca == "H" or cb == "H":
            return self.eps_HP # hydrophobic residue touching polar/charged: penalty
        if ca == "P" and cb == "P":
            return -self.eps_PP # favorable, energy decreases
        return 0.0 # polar-charged: no interaction

    def compute_solvent_energy(self, cube, lattice):
        """Compute energy (= alpha * H * exposed) due to solvent exposure."""
        exposed = 6
        for nbr in lattice.get_neighbours(cube.position):
            if lattice.is_occupied(nbr):
                exposed -= 1
        if cube.hydrophobicity > 0:
            return self.alpha * cube.hydrophobicity * exposed
        return 0.0

    def compute_contact_energy(self, cube, lattice):
        """Contact energy attributed to one residue."""
        energy = 0.0
        for nbr_pos in lattice.get_neighbours(cube.position):
            other = lattice.get_cube(nbr_pos)
            if other is None or abs(cube.index - other.index) <= 1:
                continue # empty site, or covalently bonded neighbour
            energy += self.pair_energy(cube, other) / 2
        return energy

    def compute_local_energies(self, chain):
        """Compute local energies for the entire chain."""
        local = {}
        lattice = chain.lattice
        for cube in chain.residues:
            local[cube.index] = (
                self.compute_solvent_energy(cube, lattice)
                + self.compute_contact_energy(cube, lattice)
            )
        return local

    def compute_total_energy(self, local):
        return sum(local.values())