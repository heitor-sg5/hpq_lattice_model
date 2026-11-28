from model.cube import Cube

class PeptideChain:
    def __init__(self, residue_props, lattice):
        self.residues = [] # list of Cube objects
        self.residue_props = residue_props
        self.lattice = lattice

    # Initialize chain as a straight line along the x-axis.
    def initialize_linear(self, sequence):
        for i, aa in enumerate(sequence):
            properties = self.residue_props.get(aa)
            if properties is None:
                raise ValueError(f"Unknown amino acid: {aa}")
            pos = (i, 0, 0)
            cube = Cube(index=i, aa=aa, properties=properties, position=pos)
            self.residues.append(cube)
            self.lattice.add_cube(cube)

    def bonds_valid(self):
        """True if every pair of sequential residues is face-adjacent."""
        return all(
            sum(abs(a - b) for a, b in zip(r1.position, r2.position)) == 1
            for r1, r2 in zip(self.residues, self.residues[1:])
        )

    def get_cube_at(self, position):
        for cube in self.residues:
            if cube.position == position:
                return cube # return the cube at a given position
        return None

    # Returns chain structure as a dict
    def get_structure(self):
        return {
            "sequence": "".join([c.aa for c in self.residues]),
            "residues": [
                {
                    "index": c.index,
                    "aa": c.aa,
                    "x": c.position[0],
                    "y": c.position[1],
                    "z": c.position[2],
                    "H": c.hydrophobicity,
                    "Q": c.charge
                }
                for c in self.residues
            ]
        }

    # Returns state of the chain for logging
    def get_log_state(self):
        return {
            "length": len(self.residues),
            "residues": [
                {
                    "index": c.index,
                    "aa": c.aa,
                    "position": c.position,
                    "H": c.hydrophobicity,
                    "Q": c.charge
                }
                for c in self.residues
            ]
        }