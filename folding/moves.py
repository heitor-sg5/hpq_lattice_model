def _build_rotations():
    """The 24 proper rotations of the cube as integer 3x3 matrices."""
    def mul(a, b):
        return tuple(
            tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3))
            for i in range(3)
        )

    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    generators = [
        ((1, 0, 0), (0, 0, -1), (0, 1, 0)),   # 90 degrees about x
        ((0, 0, 1), (0, 1, 0), (-1, 0, 0)),   # 90 degrees about y
        ((0, -1, 0), (1, 0, 0), (0, 0, 1)),   # 90 degrees about z
    ]
    seen = {identity}
    frontier = [identity]
    while frontier:
        nxt = []
        for m in frontier:
            for g in generators:
                p = mul(g, m)
                if p not in seen:
                    seen.add(p)
                    nxt.append(p)
        frontier = nxt
    assert len(seen) == 24
    return sorted(m for m in seen if m != identity)

ROTATIONS = _build_rotations()  # 23 non-identity rotations; the set is closed under inverse

UNIT_VECTORS = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]

def _add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

def _apply(matrix, v):
    return tuple(sum(matrix[i][j] * v[j] for j in range(3)) for i in range(3))

def are_adjacent(pos1, pos2):
    """Check if two lattice positions are face-adjacent."""
    return sum(abs(a - b) for a, b in zip(pos1, pos2)) == 1

def _free(lattice, pos, moving):
    """A site is free if empty or occupied only by a residue that is itself moving."""
    cube = lattice.get_cube(pos)
    return cube is None or cube.index in moving

def choose_move_type(rng, pivot_p, crankshaft_p):
    """Pick 'pivot', 'crankshaft' or 'local' (end/corner)."""
    w_pivot = max(0.0, float(pivot_p))
    w_crank = max(0.0, float(crankshaft_p))
    w_local = max(0.0, 1.0 - w_pivot - w_crank)
    r = rng.random() * (w_pivot + w_crank + w_local)
    if r < w_pivot:
        return "pivot"
    if r < w_pivot + w_crank:
        return "crankshaft"
    return "local"

def _propose_local(chain, rng):
    residues = chain.residues
    lattice = chain.lattice
    n = len(residues)
    if n < 2:
        return "end", None
    i = rng.randrange(n)

    if i == 0 or i == n - 1:
        bonded = residues[1] if i == 0 else residues[n - 2]
        current = residues[i].position
        sites = [
            _add(bonded.position, v) for v in UNIT_VECTORS
            if _add(bonded.position, v) != current
        ]
        pos = rng.choice(sites)
        if lattice.is_occupied(pos):
            return "end", None
        return "end", {"type": "end", "cube_indices": [i], "new_positions": [pos]}

    prev_pos = residues[i - 1].position
    cur = residues[i].position
    next_pos = residues[i + 1].position
    pos = _sub(_add(prev_pos, next_pos), cur)
    if pos == cur or lattice.is_occupied(pos):  # collinear bonds, or target occupied
        return "corner", None
    return "corner", {"type": "corner", "cube_indices": [i], "new_positions": [pos]}

def _propose_crankshaft(chain, rng):
    residues = chain.residues
    lattice = chain.lattice
    n = len(residues)
    if n < 4:
        return None
    i = rng.randrange(1, n - 2)  # residues i and i+1 move; i-1 and i+2 are anchors
    a = residues[i - 1].position
    b = residues[i].position
    c = residues[i + 1].position
    d = residues[i + 2].position
    axis = _sub(d, a)
    if sum(abs(x) for x in axis) != 1:  # anchors must be adjacent (U shape)
        return None
    u = _sub(b, a)
    if _sub(c, d) != u:  # guaranteed for a valid chain
        return None
    perpendicular = [
        v for v in UNIT_VECTORS
        if sum(x * y for x, y in zip(v, axis)) == 0 and v != u
    ]  # three alternative sideways directions (90, 180, 270 degrees)
    v = rng.choice(perpendicular)
    new_b, new_c = _add(a, v), _add(d, v)
    moving = {i, i + 1}
    if not (_free(lattice, new_b, moving) and _free(lattice, new_c, moving)):
        return None
    return {"type": "crankshaft", "cube_indices": [i, i + 1], "new_positions": [new_b, new_c]}

def _propose_pivot(chain, rng):
    residues = chain.residues
    lattice = chain.lattice
    n = len(residues)
    if n < 3:
        return None
    i = rng.randrange(1, n - 1)
    indices = list(range(i + 1, n)) if rng.random() < 0.5 else list(range(0, i))
    rotation = rng.choice(ROTATIONS)
    centre = residues[i].position
    moving = set(indices)
    new_positions = []
    for idx in indices:
        pos = _add(centre, _apply(rotation, _sub(residues[idx].position, centre)))
        if not _free(lattice, pos, moving):
            return None
        new_positions.append(pos)
    return {"type": "pivot", "cube_indices": indices, "new_positions": new_positions}

def propose_move(chain, rng, pivot_p=0.25, crankshaft_p=0.5):
    """Propose one random move. Returns (move_type, move_or_None)."""
    kind = choose_move_type(rng, pivot_p, crankshaft_p)
    if kind == "pivot":
        return "pivot", _propose_pivot(chain, rng)
    if kind == "crankshaft":
        return "crankshaft", _propose_crankshaft(chain, rng)
    return _propose_local(chain, rng)

def apply_move(chain, move):
    """Apply a move to the chain and update lattice occupancy."""
    lattice = chain.lattice
    indices = move["cube_indices"]

    # Remove old positions from lattice first 
    for idx in indices:
        lattice.remove_cube(chain.residues[idx])

    # Set new positions and update lattice
    for idx, pos in zip(indices, move["new_positions"]):
        chain.residues[idx].set_position(pos)
        lattice.add_cube(chain.residues[idx])