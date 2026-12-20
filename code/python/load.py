"""Load captures and metadata of the RFSoC L-Band DOA Chamber Dataset.

    from load import load_capture, read_json, covariance, steering_vectors, calibration_coefficients
    from load import calibration_from_pilots

    cap = load_capture("single_source_004")     # dict: x (16 x L complex64), block_time_s, attrs, meta
    R = covariance("single_source_004")         # 16 x 16 sample covariance of the first 30 blocks

Requires numpy and h5py. `data_dir` defaults to the data/ folder of this repository.
"""
from functools import lru_cache
import json
from pathlib import Path

import h5py
import numpy as np

DATA_DIR = Path(__file__).resolve().parents[2] / "data"
PAPER_BLOCKS = 30          # the paper uses the first 30 blocks of every capture
PAPER_LO_HZ = 20e6         # common software local oscillator of the paper, applied before the calibration
C_LIGHT = 299792458.0      # m/s; wavelength = C_LIGHT / carrier_hz (setup.json "wavelength_m" is rounded)


def _dir(data_dir):
    return Path(data_dir) if data_dir is not None else DATA_DIR


@lru_cache(maxsize=None)
def _read_json_cached(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def read_json(name, data_dir=None):
    """setup.json, captures.json or calibration.json as a dict."""
    return _read_json_cached(str(_dir(data_dir) / name))


def capture_path(capture, data_dir=None):
    """iq.h5 of a capture, given its id ("single_source_004") or its folder."""
    p = Path(capture)
    if p.suffix == ".h5":
        return p
    if p.is_dir():
        return p / "iq.h5"
    return _dir(data_dir) / str(capture) / "iq.h5"


def _attrs(f):
    out = {}
    for k, v in f.attrs.items():
        if isinstance(v, (bytes, np.bytes_)):
            v = v.decode()
        elif isinstance(v, np.ndarray) and v.size == 1:
            v = v.item()
        elif isinstance(v, np.generic):
            v = v.item()
        out[k] = v
    return out


def load_capture(capture, data_dir=None, n_blocks=None, dtype=np.complex64):
    """Read a capture.

    Returns a dict with
      id            capture id
      x             complex array [16, n_blocks * 32768]: one snapshot per column, blocks concatenated
      block_time_s  start time of each block (s)
      attrs         attributes of iq.h5
      meta          the capture's entry in captures.json (sources and their ground truth, settings, paper use)
    n_blocks: read only the first n_blocks blocks (default: all).
    """
    path = capture_path(capture, data_dir)
    with h5py.File(path, "r") as f:
        attrs = _attrs(f)
        nb = f["iq"].shape[0] if n_blocks is None else min(int(n_blocks), f["iq"].shape[0])
        iq = f["iq"][:nb]                                  # [n_blocks, 16, 32768, 2] int16
        t = f["block_time_s"][:nb]
    x = np.empty(iq.shape[:3], dtype=dtype)
    x.real, x.imag = iq[..., 0], iq[..., 1]
    x = np.concatenate(list(x), axis=1)                    # [16, n_blocks * 32768]
    cid = attrs.get("capture_id", path.parent.name)
    meta = read_json("captures.json", path.parent.parent).get(cid)
    return {"id": cid, "x": x, "block_time_s": t, "attrs": attrs, "meta": meta}


def covariance(capture, data_dir=None, n_blocks=PAPER_BLOCKS, coeff=None):
    """Sample covariance R = X X^H / L of the first n_blocks blocks (default 30, as in the paper; fewer if the file
    has fewer), accumulated block by block in double precision. coeff: per-channel calibration (16,) applied first."""
    path = capture_path(capture, data_dir)
    R = np.zeros((16, 16), complex)
    L = 0
    with h5py.File(path, "r") as f:
        ds = f["iq"]
        nb = ds.shape[0] if n_blocks is None else min(int(n_blocks), ds.shape[0])
        for b in range(nb):
            blk = ds[b].astype(float)
            xb = blk[..., 0] + 1j * blk[..., 1]           # [16, 32768]
            if coeff is not None:
                xb = coeff[:, None] * xb
            R += xb @ xb.conj().T
            L += xb.shape[1]
    return R / L


def element_positions(data_dir=None):
    """Matrix E of the paper, eq. (1): [16, 3] element positions (x, y, z) in metres, row n = channel n + 1.
    The array lies in the y-z plane, so x = 0."""
    els = read_json("setup.json", data_dir)["array"]["elements"]
    els = sorted(els, key=lambda e: e["channel"])
    return np.array([[0.0, e["y_m"], e["z_m"]] for e in els])


def unit_vector(az_deg, el_deg):
    """Unit vector xi toward the source, [..., 3] = (cos El cos Az, cos El sin Az, sin El), as in eq. (1)."""
    az, el = np.radians(az_deg), np.radians(el_deg)
    return np.stack([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)], axis=-1)


def steering_vectors(az_deg, el_deg, data_dir=None):
    """Ideal steering vectors of the paper, eq. (1): a = exp(j 2 pi / lambda E xi), element by element, with the
    element positions E (element_positions), the unit vector xi toward the source (unit_vector) and
    lambda = c / carrier frequency; shape [..., 16]."""
    setup = read_json("setup.json", data_dir)
    E = element_positions(data_dir)
    xi = unit_vector(az_deg, el_deg)
    return np.exp(1j * 2 * np.pi / (C_LIGHT / setup["carrier_hz"]) * (xi @ E.T))


def calibration_coefficients(kind="multi_pilot", fold=1, data_dir=None):
    """Per-channel gain and phase calibration of the paper, shape (16,): kind "boresight" or "multi_pilot" (needs
    fold 1-5), or "none" (all ones)."""
    if kind == "none":
        return np.ones(16, complex)
    cal = read_json("calibration.json", data_dir)
    if kind == "boresight":
        c = cal["boresight"]
    elif kind == "multi_pilot":
        c = {f["fold"]: f for f in cal["multi_pilot"]}[int(fold)]
    else:
        raise ValueError(f"unknown calibration {kind!r}")
    return np.array(c["re"]) + 1j * np.array(c["im"])


def _unit_phasor_sums(capture, data_dir=None, n_blocks=PAPER_BLOCKS):
    """Per-channel sums of the unit-modulus samples xhat_n(t) = exp(j arg x_n(t)) (paper eq. 6), after the common
    20 MHz software local oscillator, the mean of rho_n(t) = xhat_n(t) conj(xhat_1(t)) (eq. 8), and the gain
    g_n = |sum_t x_n(t) conj(x_1(t))| / sum_t |x_1(t)|^2 of every channel from the raw samples (eq. 7); block by
    block."""
    fs = read_json("setup.json", data_dir)["sample_rate_hz"]
    path = capture_path(capture, data_dir)
    if not path.exists():
        raise FileNotFoundError(f"{path}: the calibration needs all 33 pilot captures of the full dataset (Zenodo)")
    xsum = np.zeros(16, complex)
    rsum = np.zeros(16, complex)
    csum = np.zeros(16, complex)
    p1 = 0.0
    L = 0
    with h5py.File(path, "r") as f:
        ds = f["iq"]
        for b in range(min(int(n_blocks), ds.shape[0])):
            blk = ds[b].astype(float)
            xb = blk[..., 0] + 1j * blk[..., 1]                                    # [16, 32768]
            lo = np.exp(-2j * np.pi * PAPER_LO_HZ * (L + np.arange(xb.shape[1])) / fs)
            xh = np.exp(1j * np.angle(xb * lo))                                     # (6)
            xsum += xh.sum(axis=1)
            rsum += (xh * xh[0].conj()).sum(axis=1)                                 # (8)
            csum += (xb * xb[0].conj()).sum(axis=1)
            p1 += float((np.abs(xb[0]) ** 2).sum())
            L += xb.shape[1]
    return xsum, rsum / L, np.abs(csum) / p1                                       # (7)


def calibration_from_pilots(kind="multi_pilot", fold=1, data_dir=None, n_blocks=PAPER_BLOCKS):
    """Recompute the paper's gain and phase calibration from the pilot captures (needs the full dataset); reproduces
    calibration.json. The pilots are the captures with paper role "pilot and test" / "pilot only" in captures.json.
      multi_pilot (eqs. 6, 7, 11, 12): over the training pilots p of the fold (all pilots not in its test list),
          m_n = sum_t xhat_n(t) / sum_t xhat_1(t),  r_n = m_n a_1(Az_p, El_p) / a_n(Az_p, El_p),
          g_n = |sum_t x_n(t) conj(x_1(t))| / sum_t |x_1(t)|^2 (raw samples),
          c_n = exp(-mean_p ln g_n) exp(-j arg sum_p r_n)
      boresight (eqs. 8-9), from the boresight pilot: c_n = (1 / g_n) conj(mean_t rho_n(t)) / |mean_t rho_n(t)|
    Returns the 16 coefficients c (C = diag(c), applied as R_cal = C R C^H)."""
    caps = read_json("captures.json", data_dir)
    role = {cid: c.get("paper", {}).get("role") for cid, c in caps.items()}
    if kind == "boresight":
        _, rho, g = _unit_phasor_sums([cid for cid, r in role.items() if r == "pilot only"][0], data_dir, n_blocks)
        return rho.conj() / np.abs(rho) / g                                       # (9)
    if kind != "multi_pilot":
        raise ValueError(f"unknown calibration {kind!r}")
    test = {f["fold"]: f["test"] for f in read_json("calibration.json", data_dir)["multi_pilot"]}[int(fold)]
    acc = np.zeros(16, complex)
    lg = np.zeros(16)
    n = 0
    for cid, r in role.items():
        if r not in ("pilot and test", "pilot only") or cid in test:
            continue
        xsum, _, g = _unit_phasor_sums(cid, data_dir, n_blocks)
        src = caps[cid]["sources"][0]
        a = steering_vectors(src["az_deg"], src["el_deg"], data_dir)
        acc += (xsum / xsum[0]) * a[0] / a                                         # (11)
        lg += np.log(g)
        n += 1
    return np.exp(-lg / n) * np.exp(-1j * np.angle(acc))                          # (12)
