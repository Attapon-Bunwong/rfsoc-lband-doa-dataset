"""Quick start: read one capture and form its 16 x 16 sample covariance matrix, with numpy and h5py only.

Run in a terminal (Linux / macOS shell, PowerShell or Command Prompt) opened in the repository folder:

    python code/python/quickstart.py                          the sample data/single_source_004
    python code/python/quickstart.py data/two_source_002      another capture (folder or id)
    python code/python/quickstart.py two_source_002 100       the first 100 blocks instead of 30

The lines between the two rules below are the whole method; copy them into your own code.
"""
import sys
from pathlib import Path

import h5py
import numpy as np

capture = sys.argv[1] if len(sys.argv) > 1 else "data/single_source_004"
n_blocks = int(sys.argv[2]) if len(sys.argv) > 2 else 30          # the paper uses the first 30 blocks
path = Path(capture) / "iq.h5"
if not path.exists():                                              # a capture id, or run from another folder
    path = Path(__file__).resolve().parents[2] / "data" / Path(capture).name / "iq.h5"

# ----------------------------------------------------------------------------------------------------------------
with h5py.File(path, "r") as f:
    iq = f["iq"][:n_blocks]                # (n_blocks, 16, 32768, 2) int16; fewer blocks if the file has fewer
x = iq[..., 0] + 1j * iq[..., 1]           # (n_blocks, 16, 32768) complex
X = np.concatenate(list(x), axis=1)        # 16 x (n_blocks * 32768): one snapshot per column
R = X @ X.conj().T / X.shape[1]            # 16 x 16 sample covariance matrix
# ----------------------------------------------------------------------------------------------------------------

print(f"{path.parent.name}: {iq.shape[0]} blocks, X is {X.shape[0]} x {X.shape[1]}, R is {R.shape[0]} x {R.shape[1]}")
print("channel                 " + " ".join(f"{k:6d}" for k in range(1, 17)))
print("power (dB re 1 code^2)  " + " ".join(f"{p:6.1f}" for p in 10 * np.log10(np.real(np.diag(R)))))
print("phase vs channel 1 (deg)" + " ".join(f"{p:6.0f}" for p in np.degrees(np.angle(R[:, 0]))))
print("(uncalibrated: the phases include each channel's own offset; see calibration.json)")
