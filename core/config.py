import os

# Directory paths
DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")

# Default simulation parameters
DEFAULT_PARAMS = {
    "steps": 1000,
    "T_start": 2.0,
    "T_end": 0.5,
    "alpha": 0.2,
    "eps_HH": 1.0,
    "eps_HP": 0.3,
    "eps_PP": 0.1,
    "eps_Q": 1.0,
    "pivot_p": 0.25,
    "crankshaft_p": 0.5,
    "seed": 42,
    "runs": 1,
}