# HPQ Lattice Protein Folding Model

This tool implements a simplified lattice-based protein folding simulation using the HPQ model, combining:
- **Monte Carlo sampling** with Metropolis acceptance and simulated annealing for conformational exploration
- **HPQ energy model** incorporating hydrophobicity, polarity, and electrostatic interactions
- **Cubic lattice constraints** for simplified spatial representation
- **Interactive Streamlit UI** for running, repeating and inspecting simulations

## Biology/Chemistry Background

### What does this tool do?

Proteins fold into specific three-dimensional structures to perform their biological functions. The protein folding problem involves predicting how a linear sequence of amino acids adopts its native conformation. This is computationally challenging due to the vast conformational space.

This simulation uses a lattice model where:
1. **Amino acids are placed on a cubic lattice**, one bead per residue, with simplified spatial constraints
2. **Energy calculations drive folding** based on hydrophobic effects, polar interactions, and charges
3. **Monte Carlo sampling explores conformations** using the Metropolis criterion
4. **Temperature annealing** helps escape local minima to find lower-energy structures

### Key Concepts

- **Hydrophobic effect**: Non-polar (hydrophobic) amino acids tend to cluster together away from water, driving protein folding
- **Lattice models**: Simplified representations where amino acids occupy discrete lattice points, reducing computational complexity
- **HPQ model**: Three-state model where amino acids are classified as Hydrophobic (H), Polar (P), or charged (Q)
- **Monte Carlo methods**: Stochastic sampling techniques to explore conformational space
- **Metropolis algorithm**: Acceptance criterion for moves based on energy differences and temperature
- **Simulated annealing**: Lowering the temperature during a run to find low-energy states. The result is an optimisation, not an equilibrium ensemble

## Mathematics

### Energy Model

The total energy $E$ of a conformation consists of two components:

1. **Contact energy** ($E_{contact}$): Interactions between adjacent residues
2. **Solvent exposure energy** ($E_{solvent}$): Penalty for hydrophobic residues exposed to solvent

$$E = E_{contact} + E_{solvent}$$

#### Contact Energy

For each pair of non-sequential residues $(i,j)$, with $|i - j| > 1$, on neighbouring lattice sites (each contact is counted once):

| Contact | Energy |
|---|---|
| Hydrophobic-hydrophobic | $E_{HH} = -\epsilon_{HH}\,\dfrac{H_i + H_j}{2\,H_{ref}}$ (favorable) |
| Hydrophobic-polar or hydrophobic-charged | $E_{HP} = +\epsilon_{HP}$ (unfavorable) |
| Polar-polar | $E_{PP} = -\epsilon_{PP}$ (favorable) |
| Opposite charge | $E_{QQ} = -\epsilon_Q$ (favorable) |
| Same charge | $E_{QQ} = +\epsilon_Q$ (unfavorable) |
| Polar-charged | 0 |

Where $\epsilon_{HH} = 1.0$, $\epsilon_{HP} = 0.3$, $\epsilon_{PP} = 0.1$, $\epsilon_Q = 1.0$.

$H_i$ is the hydrophobicity score of residue $i$ and $H_{ref} = 1.5$ is the mean score of the hydrophobic residues, so the hydrophobic-hydrophobic contact scales with the pair's mean hydrophobicity: at $\epsilon_{HH} = 1$, Ile-Ile is $-1.5$, Ile-Ala $-1.05$ and Ala-Ala $-0.6$.

#### Solvent Exposure Energy

For each hydrophobic residue ($H > 0$), exposed to solvent:

$$E_{solvent} = \alpha \cdot H \cdot (6 - n_{neighbors})$$

Where:
- $\alpha = 0.2$ (scaling factor)
- $H$ is the hydrophobicity score
- $n_{neighbors}$ is the number of occupied adjacent lattice sites (0-6), including the residue's chain neighbours

### Monte Carlo Sampling

The Metropolis algorithm generates a Markov chain of conformations. Each step:

1. Chooses a move type (probabilities below), then proposes one random instance of it. If the proposal is illegal (it would overlap another residue, or the geometry does not allow it) the step is a rejected proposal
2. Calculates the energy change $\Delta E = E_{new} - E_{old}$
3. Accepts the move with probability:
   - $P_{accept} = 1$ if $\Delta E \leq 0$
   - $P_{accept} = e^{-\Delta E / T}$ if $\Delta E > 0$

Every proposal has the same probability as its reverse, so at a constant temperature the chain samples the Boltzmann distribution. Temperature is in arbitrary units with $k_B = 1$.

### Annealing Schedule

The temperature falls **exponentially (geometrically)** from $T_{start}$ to $T_{end}$ over the $S$ steps of a run:

$$T(s) = T_{start}\left(\frac{T_{end}}{T_{start}}\right)^{s/(S-1)}, \qquad s = 0,\dots,S-1$$

Defaults: $T_{start} = 2.0$, $T_{end} = 0.5$. Both must be positive.

### Sampled Ensemble

Besides its lowest-energy structure, every run records a sample of conformations: one every 10th step over the last 50% of the run. Their energies are shown in the **Ensemble** tab, their contact frequencies in the **Contacts** tab, and their contact counts and contact sets in the **Landscape** tab. 

### Landscape

The **Landscape** tab maps the sampled conformations (pooled over runs) onto two coordinates:

- **Total contacts**: the number of non-bonded contacts in the conformation
- **Native-contact fraction $Q$**: the fraction of the contacts of the lowest-energy structure found (over all runs) that are present

Samples are binned on these two coordinates, and the height is

$$F = -\ln\frac{P}{P_{max}}$$

where $P$ is the fraction of samples in a bin. The most visited bin has $F = 0$ and rarer bins are higher. Empty bins are left blank, with no interpolation or smoothing. The tab shows a 2D map and a 3D surface of the same data, and hovering a bin shows its sample count and mean energy.

## Model Aspects

### HPQ Classification

Amino acids are classified using modified Kyte-Doolittle hydrophobicity scores divided by 2. The charge is checked first, then the hydrophobicity:

| Class | Rule | Residues | Scores |
|---|---|---|---|
| **Charged (Q)** | charge $\neq 0$ | R, K, H (+1); D, E (-1) | -2.25 to -1.60 |
| **Hydrophobic (H)** | charge $= 0$ and $H > 0$ | A, C, F, I, L, M, V | 0.90 to 2.25 |
| **Polar (P)** | charge $= 0$ and $H \leq 0$ | G, N, P, Q, S, T, W, Y | -1.75 to -0.20 |

### Lattice Representation

- **Cubic lattice**: Residues occupy integer coordinates (x,y,z)
- **Self-avoiding walk**: No two residues occupy the same lattice site
- **Bond constraints**: Sequential residues must be adjacent (face-connected)
- **Initial conformation**: Straight line along the x-axis, `(i, 0, 0)`

### Monte Carlo Moves

Four types of moves maintain chain connectivity:
- **End moves**: Move a terminal residue to any free neighbour of the residue it is bonded to
- **Corner moves**: Flip an interior residue across a 90-degree kink (to the site `previous + next - current`)
- **Pivot moves**: Rotate the head or tail of the chain about a randomly chosen residue, using one of the 23 non-identity cube rotations
- **Crankshaft moves**: For a U-shaped pair of adjacent residues, rotate the pair about the axis joining its two anchor residues (90, 180 or 270 degrees)

**Move probabilities.** *Pivot probability* (default 0.25) and *Crankshaft probability* (default 0.5) are the probabilities of proposing those move types. The remainder (default 0.25) goes to local moves: a residue is picked uniformly, and an end or corner move is proposed depending on whether it is terminal. If the two probabilities sum to more than 1 they are normalised.

## Installation

### Requirements
- Python 3.9 or later (developed and tested on Python 3.13)
- Dependencies listed in `requirements.txt` (the interface was tested with Streamlit 1.67)

### Setup

```bash
git clone https://github.com/heitor-sg5/hpq_lattice_model.git
cd hpq_lattice_model
pip install -r requirements.txt
```

## Usage

### Running the Application

```bash
streamlit run app.py
```

This launches the interactive Streamlit GUI at `http://localhost:8501`.

### Input

#### Peptide Sequence
Enter at least two amino acids using the 20 single-letter codes (A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y). Lower-case letters are accepted. The HPQ class of each residue is derived from its properties in `data/residues.json`.

#### Configuration Parameters

On the landing page:

- **Random seed**: For reproducible simulations (default 42)
- **Number of runs**: Independent Monte Carlo trajectories (1-1000)
- **MC steps**: Total Monte Carlo steps per run (100-100000, default 1000)

In the workspace toolbar, all of these can be changed and re-run, together with:

- **Temperature & Annealing**: Initial and final temperature
- **Energy scores**: α, εHH, εHP, εPP, εQQ
- **MC moves**: Pivot and crankshaft probabilities
- **Reset parameters**: Restores every toolbar field to its default (it does not re-run the simulation)

#### Reproducibility

Each run uses its own random generator seeded from the seed and the run index. The same seed always gives the same results, run 1 of a multi-run experiment equals the single run with that seed, and no two runs share a random stream.

### Output

#### Simulation Results

1. **Trajectory data**: Energy at every step for each run
2. **Lowest-energy structures**: The lowest-energy conformation of each run, including the run and step where it was reached
3. **Sampled ensemble**: Energies, contact frequencies, contact counts and contact sets from the last part of each run
4. **Contact maps**: Residue-residue contact-frequency matrices
5. **Energy statistics**: Initial, final and minimum energies, sampled energies, and acceptance rate (mean ± std over runs when there are several)

#### Interactive Visualizations

The workspace shows the 3D structure in the centre and analysis tabs on the right:

| Tab | Visualization | Info |
|-----|---|---|
| **Energy** | Energy at every MC step (one run), or mean ± 1 std across runs | Convergence; the temperature schedule is given under the plot |
| **Ensemble** | Histogram of the sampled energies, pooled over runs | Where the runs settled, and over which temperature range |
| **Landscape** | 2D map and 3D surface of $F = -\ln(P/P_{max})$ over total contacts and native-contact fraction $Q$, from the sampled ensemble | Whether sampling funnels toward the lowest-energy structure |
| **Moves** | Accepted moves of each type, as log10(count + 1) | Sampling efficiency |
| **Contacts** | Heatmap of contact frequency | Contacts from the sampled ensemble or from each run's lowest-energy structure |
| **Contact dendrogram** | Hierarchical clustering (average linkage, Euclidean distance) of residues by contact profile | Groups of residues with similar contacts; same source as the heatmap |

Below the tabs is a statistics table. *Acceptance rate* is accepted moves divided by all steps, including illegal proposals.

Around the 3D structure:

- Above the plot, the lowest energy of the selected run and the step where it was reached and, for several runs, the best run overall. The run list shows each run's lowest energy and marks the best run with ★
- Colour by HPQ class (default), hydrophobicity, local energy or charge
- Open red diamonds labelled **N** and **C** mark the chain termini; hovering shows the residue and its number
- Under the plot, the sequence is shown with one box per residue coloured by class (orange H, blue P, pink Q) and numbered from the N-terminus

Residue numbers start at 1 everywhere.

#### Downloads

- **Current trajectory (JSON)**: Per-step temperature, ΔE, acceptance, move type and energy for the selected run
- **Lowest-energy structures (JSON)**: Coordinates of the lowest-energy conformation of every run

## Project Structure

```
hpq_lattice_model/
├── app.py                    # Main entry point
├── requirements.txt
├── core/
│   ├── simulation.py         # Runs one simulation (one run)
│   ├── config.py             # Default parameters and data path
│   └── validation.py         # Input validation
├── folding/
│   ├── energy.py             # HPQ energy calculations
│   ├── moves.py              # Monte Carlo move proposals
│   └── relax.py              # Metropolis loop, annealing and ensemble sampling
├── model/
│   ├── chain.py              # Peptide chain representation
│   ├── cube.py               # Individual residue
│   └── lattice.py            # Occupied sites on the cubic lattice
├── analytics/
│   ├── contacts.py           # Contact graphs and contact-frequency matrix
│   ├── landscape.py          # Binned contacts-vs-Q free-energy map
│   ├── statistics.py         # Energy and trajectory stats
│   └── trajectories.py       # Trajectory processing
├── ui/
│   ├── colors.py             # HPQ class colours
│   ├── state.py              # Session management
│   ├── pages/
│   │   ├── landing.py        # Input/configuration page
│   │   └── workspace.py      # Results/analysis page
│   ├── panels/
│   │   ├── toolbar.py        # Parameters, re-run and reset
│   │   ├── playback.py       # Run selector
│   │   ├── analytics.py      # Analysis tabs and statistics table
│   │   └── export.py         # Download buttons
│   └── plots/
│       ├── lattice.py        # 3D structure plot
│       ├── sequence.py       # Coloured sequence strip
│       ├── energy.py         # Energy plots
│       ├── ensemble.py       # Sampled-energy histogram
│       ├── landscape.py      # Landscape 2D map and 3D surface
│       ├── moves.py          # Move-type plots
│       └── contacts.py       # Contact heatmap and dendrogram
├── utils/
│   └── io.py                 # File I/O helpers
├── data/
│   └── residues.json         # Amino acid properties
└── screenshots/
```

## User Interface

### Landing Page
- Sequence input with validation
- Advanced options expander (seed, runs, steps)
- "Start folding" button

![Figure 1](screenshots/landing.jpg)

### Results Workspace
- Parameter toolbar with "Re-run simulation" and "Reset parameters"
- Interactive 3D structure viewer with the coloured sequence below it
- Run selector, download buttons and analysis tabs
- Summary statistics table

![Figure 2](screenshots/workspace.jpg)

## Example Workflow

1. **Input sequence**: Enter desired peptide sequence (e.g., "FSSLKKVSSLTTVASSLKKV")
2. **Configure**: 10 runs, 10000 steps, seed=42
3. **Run simulation**: View the 3D structure of each run, the best run, energy and ensemble plots, and contact patterns
4. **Download data**: Export trajectories and lowest-energy structures