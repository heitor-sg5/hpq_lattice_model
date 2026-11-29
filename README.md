# HPQ Lattice Protein Folding Model

A small, interactive simulation of a coarse-grained protein on a cubic lattice. It combines:
- **Metropolis Monte Carlo** sampling of chain conformations, with **simulated annealing**
- A simple **HPQ energy model** (hydrophobic / polar / charged residues)
- **Self-avoiding chains on a cubic lattice**, one bead per residue
- A **Streamlit** interface to run, repeat and inspect simulations

It is a teaching and exploration tool for lattice-model ideas. It does not predict real protein structures (see [Limitations](#limitations)).

## Background

### What does this tool do?

Proteins fold into three-dimensional structures that depend on their amino-acid sequence. Predicting a structure from sequence is hard because the number of possible conformations grows exponentially with chain length. Lattice models make the problem tractable by keeping only the essentials:

1. **Each residue is one bead** on a site of a cubic lattice; consecutive residues occupy neighbouring sites and no two residues share a site.
2. **An energy function** rewards hydrophobic residues for clustering, charges for pairing, and penalises exposed hydrophobic residues.
3. **Monte Carlo moves** change the conformation; the Metropolis rule accepts or rejects each move based on the energy change and a temperature.
4. **Annealing** lowers the temperature during the run so the chain settles into low-energy conformations.

### Key concepts

- **Hydrophobic effect**: non-polar residues tend to cluster away from water, a major driving force of folding.
- **Lattice model**: residues occupy discrete lattice points, which keeps the conformation space finite and cheap to explore.
- **HPQ model**: residues are classed as Hydrophobic (H), Polar (P) or charged (Q).
- **Metropolis algorithm**: accept a move with probability `min(1, exp(-ΔE/T))`.
- **Simulated annealing**: slowly lowering `T` to find low-energy states. The output is an optimisation result, not an equilibrium ensemble.

## Mathematics

### Residue classes

Each residue has a hydrophobicity score `H` (Kyte–Doolittle hydropathy divided by 2, `data/residues.json`) and a charge `q`. The class is decided in this order:

| Class | Rule | Residues |
|---|---|---|
| **Q** (charged) | `q ≠ 0` | R, K, H (+1); D, E (−1) |
| **H** (hydrophobic) | `q = 0` and `H > 0` | A, C, F, I, L, M, V |
| **P** (polar) | `q = 0` and `H ≤ 0` | G, N, P, Q, S, T, W, Y |

Note that residue *letters* H, P and Q here are the amino acids histidine, proline and glutamine; the class labels H/P/Q are separate. The input box takes the 20 one-letter amino-acid codes only.

### Energy model

$$E = E_{contact} + E_{solvent}$$

**Contact energy.** For every pair of residues that sit on neighbouring lattice sites and are not sequence neighbours (`|i − j| > 1`), each such contact is counted once:

| Pair | Energy |
|---|---|
| H–H | $-\epsilon_{HH}$ |
| H–P or H–Q | $+\epsilon_{HP}$ |
| P–P | $-\epsilon_{PP}$ |
| Q–Q, opposite charge | $-\epsilon_{Q}$ |
| Q–Q, same charge | $+\epsilon_{Q}$ |
| P–Q | 0 |

Defaults: $\epsilon_{HH} = 1.0$, $\epsilon_{HP} = 0.3$, $\epsilon_{PP} = 0.1$, $\epsilon_Q = 1.0$.

**Solvent exposure energy.** For each hydrophobic residue ($H > 0$):

$$E_{solvent} = \alpha \cdot H \cdot (6 - n_{neighbors})$$

where $\alpha = 0.2$ and $n_{neighbors}$ is the number of occupied lattice sites among its 6 neighbours (this includes its chain neighbours).

All constants can be changed in the UI. Energies are in arbitrary units and $k_B = 1$.

### Monte Carlo sampling

Each step proposes **one** random move and applies the Metropolis rule:

1. Choose a move type (probabilities below), then one random instance of it. If the instance is illegal (it would overlap another residue, or the geometry does not allow it) the step is a rejected proposal.
2. Compute $\Delta E = E_{new} - E_{old}$.
3. Accept with probability $1$ if $\Delta E \le 0$, otherwise $e^{-\Delta E / T}$.

### Moves

| Move | What it does |
|---|---|
| **End** | Move a terminal residue to any free neighbour of the residue it is bonded to |
| **Corner** | Flip an interior residue across a 90° kink (to the site `previous + next − current`) |
| **Crankshaft** | For a U-shaped pair of residues, rotate the pair about the axis joining its two anchors (90°, 180° or 270°) |
| **Pivot** | Rotate the head or tail of the chain about a randomly chosen residue by one of the 23 non-identity cube rotations |

**Move probabilities.** *Pivot probability* and *Crankshaft probability* (defaults 0.25 and 0.5) are the probabilities of proposing those move types. The remainder (default 0.25) is spent on local moves: a residue is picked uniformly, and an end or corner move is proposed depending on whether it is terminal. If the two probabilities sum to more than 1 they are normalised. A crankshaft move needs a U-shape, so crankshaft-only runs cannot leave the straight starting chain.

**Initial conformation.** A straight line along the x-axis, `(i, 0, 0)`.

### Annealing

The temperature falls **exponentially (geometrically)** from `T_start` to `T_end`:

$$T(s) = T_{start}\left(\frac{T_{end}}{T_{start}}\right)^{s/(S-1)}, \qquad s = 0,\dots,S-1$$

Defaults: `T_start = 2.0`, `T_end = 0.5`. Both must be positive.

## Installation

### Requirements
- Python 3.9 or later (developed and tested on Python 3.13)
- Packages in `requirements.txt` (Streamlit 1.40 or later is required)

### Setup

```bash
git clone https://github.com/heitor-sg5/hpq_lattice_model.git
cd hpq_lattice_model
pip install -r requirements.txt
```

## Usage

### Running the application

```bash
streamlit run app.py
```

This opens the interface at `http://localhost:8501`.

### Landing page

Enter a sequence of one-letter amino-acid codes (at least 2 residues, e.g. `FSSLKKVSSLTTVASSLKKV`). Under *Advanced options*:

- **Random seed** (default 42)
- **Number of independent runs** (1–1000, default 1)
- **Total MC steps** (100–100000, default 1000)

Short runs are rough: for the 20-residue example, the mean lowest energy over 10 seeds was about 2.1 after 1,000 steps, −3.3 after 10,000 and −4.9 after 50,000.

### Workspace toolbar

Once a simulation has started, the toolbar above the results lets you change and re-run:

- **Temperature & annealing**: initial and final temperature
- **Energy scores**: α, εHH, εHP, εPP, εQQ
- **MC moves**: pivot and crankshaft probabilities
- **Randomness & steps**: seed, number of runs, steps

### Reproducibility

Each run uses its own random generator seeded from `(seed, run index)`. The same seed gives the same results, run 1 of a multi-run experiment equals the single run with that seed, and no two (seed, run) pairs share a stream.

### Output

The workspace shows:

| Where | Content |
|---|---|
| **Centre** | Interactive 3D view of the lowest-energy conformation of the selected run, coloured by hydrophobicity, local energy or charge |
| **Energy** tab | Energy at every MC step (one run), or mean ± 1 std across runs at each step |
| **Temperature** tab | The annealing schedule |
| **Moves** tab | Number of *accepted* moves of each type, shown as log10(count + 1) |
| **Contacts** tab | Heatmap of the fraction of runs whose lowest-energy structure has each residue contact |
| **Contact dendrogram** tab | Hierarchical clustering (average linkage, Euclidean distance) of residues by their contact profiles; shown only if there is at least one contact |
| **Simulation Statistics** | Initial, final and minimum energy, energy change, acceptance rate, accepted moves by type; mean ± std over runs when there is more than one |

*Acceptance rate* is accepted moves divided by all steps, including proposals that were illegal.

Downloads:

- **Current trajectory (JSON)**: per-step temperature, ΔE, acceptance, move type and energy for the selected run
- **Lowest-energy structures (JSON)**: coordinates of the lowest-energy conformation of every run

## Project structure

```
hpq_lattice_model/
├── app.py                    # Streamlit entry point
├── requirements.txt
├── core/
│   ├── config.py             # Default parameters and data path
│   ├── simulation.py         # Runs one simulation (one run)
│   └── validation.py         # Sequence validation
├── folding/
│   ├── energy.py             # HPQ energy model
│   ├── moves.py              # Move proposals (end, corner, crankshaft, pivot)
│   └── relax.py              # Metropolis loop with annealing
├── model/
│   ├── chain.py              # Peptide chain
│   ├── cube.py               # One residue
│   └── lattice.py            # Occupied sites on the cubic lattice
├── analytics/
│   ├── contacts.py           # Contact graphs and contact-frequency matrix
│   ├── statistics.py         # Statistics table
│   └── trajectories.py       # Trajectory to energy trace
├── ui/
│   ├── state.py              # Session state defaults
│   ├── pages/                # landing.py, workspace.py
│   ├── panels/               # toolbar, run selector, analytics tabs, export
│   └── plots/                # energy, temperature, moves, contacts, 3D lattice
├── utils/
│   └── io.py                 # Loads data/residues.json
├── data/
│   └── residues.json         # Residue hydrophobicity and charge
├── tests/
│   └── test_invariants.py    # Correctness checks
└── screenshots/
```

## Implementation details

- **Energy** (`folding/energy.py`): `compute_contact_energy()` gives each residue half of each of its contacts (so every contact is counted once in the total); `compute_solvent_energy()` gives the exposure penalty. The total energy is **recomputed from scratch for the whole chain after every proposed move**, so a step costs O(n) in chain length. Measured on one machine: a 20-residue chain took about 0.24 s for 10,000 steps, and a 100-residue chain about 0.27 s for 2,000 steps.
- **Rejected proposals**: with the default settings about 70% of proposals are illegal (they would overlap another residue) and are rejected without evaluating the energy. Of all steps in a typical 10,000-step run about 17% were accepted.
- **Best structure**: the lowest-energy conformation seen during the run, including the starting conformation, is kept and reported.
- **Trajectory log**: `total_energy` in each trajectory entry is the energy of the chain after that step (unchanged if the move was rejected); `valid` is false for illegal proposals.

## Example workflow

1. **Input sequence**: `FSSLKKVSSLTTVASSLKKV`
2. **Configure**: 10 runs, 10000 steps, seed 42
3. **Run**: inspect the 3D structure, the energy and temperature traces, the contact heatmap and the dendrogram
4. **Download**: the trajectory and lowest-energy structure files

## Limitations

- **Not a structure predictor.** One bead per residue, no backbone or side-chain geometry, and a cubic lattice (which only allows contacts between residues whose sequence separation is odd). It illustrates folding concepts; it is not validated against real proteins or against published HP-model benchmarks.
- **Energy function is heuristic.** The ε and α values are arbitrary. The hydrophobic effect is rewarded twice (H–H contacts and reduced exposure). The H–P penalty and the P–P attraction are additions to the standard HP model. Hydrophobicity magnitudes only enter the solvent term; contacts use residue class only. Histidine is always treated as charged +1, and charge interactions have no distance dependence or screening.
- **Solvent term counts chain neighbours** as occupied sites, so the exposure of a residue depends on its position in the chain as well as on the fold.
- **Annealing gives an optimisation result, not thermodynamics.** Temperature is in arbitrary units, MC steps are not physical time, and a single annealing run is not guaranteed to reach the global minimum. Short runs are far from converged.
- **Consensus contacts** are averages over each run's lowest-energy structure, not an equilibrium ensemble average.
- **Dendrogram** clusters residues by contact pattern; it is not a phylogenetic tree.
- **Simulations run synchronously** inside the Streamlit script; large numbers of runs and steps will block the page until they finish.
- **Screenshots** in `screenshots/` may show an earlier version of the interface.

## User interface

### Landing page
- Sequence input with validation
- Advanced options expander (seed, runs, steps)
- "Start folding" button

![Figure 1: landing page](screenshots/landing.jpg)

### Results workspace
- Parameter toolbar with "Re-run simulation"
- Interactive 3D structure viewer
- Analysis tabs and statistics table
- Download buttons

![Figure 2: results workspace](screenshots/workspace.jpg)