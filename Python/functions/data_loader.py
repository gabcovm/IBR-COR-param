"""Read the headerless CSV frequency scans exported from MATLAB"""

from pathlib import Path

import numpy as np
import pandas as pd


def load_frequency_scans(folder, tag):
    """Return operating points (N, 3) and admittance scans (N, 4, nf)

    Prefer canonical names. The original validation names are also accepted
    during migration to the public repository
    """
    folder = Path(folder)
    candidates = [
        (f"operating_points_{tag}.csv", tag),
    ]
    for op_file, suffix in candidates:
        if (folder / op_file).is_file():
            break
    else:
        raise FileNotFoundError(f"No operating-point CSV for {tag} in {folder}.")

    X = pd.read_csv(folder / op_file, header=None).to_numpy(dtype=float)
    frames = []
    for entry in ("Ydd", "Ydq", "Yqd", "Yqq"):
        df = pd.read_csv(folder / f"{entry}_{suffix}.csv", header=None, dtype=str)
        frames.append(df.replace("i", "j", regex=True).to_numpy(dtype=complex))
    Y = np.stack(frames, axis=1)
    if X.shape != (len(Y), 3):
        raise ValueError(f"Inconsistent operating points and scans for {tag}: {X.shape}, {Y.shape}")
    return X, Y
