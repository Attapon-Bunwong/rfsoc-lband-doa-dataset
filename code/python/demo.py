"""DOA estimation on one capture: calibration, BF / MVDR / MUSIC spatial spectra, peak search, error against the
ground truth. Same scan grid, peak rules and calibration as the paper, so on the full captures (30 blocks) it
reproduces the errors the paper reports (captures.json, "paper").

    python code/python/demo.py data/single_source_004
    python code/python/demo.py two_source_002 --plot mvdr.png
    python code/python/demo.py single_source_040 --calibration boresight --fold 1

Options: --blocks N (default 30, or fewer if the file has fewer), --calibration multi_pilot | boresight | none,
--fold 1-5 or all (default: the capture's fold in the paper; otherwise all five, errors averaged as in the paper),
--plot FILE (BF, MVDR and MUSIC spectra with the true and estimated directions, in the style of the paper's
figures), --view azel | uv (plot axes: azimuth x elevation over the 70-degree scan cone, the default, or the U-V
plane), --recompute-calibration (recompute the calibration from the pilot captures as in the paper, paper eqs.
5-10; needs the full dataset; by default the coefficients of calibration.json, which are the same).
Requires numpy, h5py (matplotlib for --plot).
"""
import argparse
from itertools import permutations
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from load import (PAPER_BLOCKS, calibration_coefficients, calibration_from_pilots, capture_path, covariance,
                  read_json, steering_vectors)

N_THETA, N_PHI = 512, 1024          # scan grid of the paper
MIN_SEP_DEG, THRESH_DB = 2.0, -5.0  # peak rules of the paper


def scan_grid():
    """The paper's grid: theta in [-70, 70] deg from the array normal (512 rows) x phi in [0, 180] deg (1024 columns), converted to
    azimuth and elevation (az = atan2(sin th cos phi, cos th), el = asin(sin th sin phi))."""
    th = np.radians(np.linspace(-70, 70, N_THETA))[:, None]
    ph = np.radians(np.linspace(0, 180, N_PHI))[None, :]
    az = np.degrees(np.arctan2(np.sin(th) * np.cos(ph), np.cos(th)))
    el = np.degrees(np.arcsin(np.sin(th) * np.sin(ph)))
    return az, el


def spectra(R, A, n_src, normalize=True):
    """BF, MVDR and MUSIC spectra (paper eqs. 3-5) in dB on the grid (peak 0 dB, or not normalised);
    A: steering vectors [..., 16]."""
    def quad(M):                                      # real(a^H M a) for every grid point
        return np.real(np.einsum("...k,...k->...", A.conj(), A @ M.T))
    w, V = np.linalg.eigh(R)
    Un = V[:, : 16 - n_src]                           # noise subspace: the 16 - n_src smallest eigenvalues
    out = {}
    for name, p in (("BF", quad(R)), ("MVDR", 1 / quad(np.linalg.inv(R))), ("MUSIC", 1 / quad(Un @ Un.conj().T))):
        p = 10 * np.log10(np.maximum(p, np.finfo(float).eps))
        out[name] = p - p.max() if normalize else p
    return out


def find_peaks(P, az, el, n_max):
    """Local maxima (8 neighbours, 2-cell margin) above THRESH_DB, strongest first, closer than MIN_SEP_DEG to a
    stronger one removed; the first n_max. Same rules and tie order as the paper's code."""
    nr, nc = P.shape
    pad = np.pad(P, 1, constant_values=-np.inf)
    ge = np.ones_like(P, bool)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                ge &= P >= pad[1 + dr: 1 + dr + nr, 1 + dc: 1 + dc + nc]
    mask = np.zeros_like(P, bool)
    mask[2:-2, 2:-2] = True
    cand = ge & mask & (P >= THRESH_DB)
    idx = np.flatnonzero(cand.T.ravel())              # column-major, as MATLAB's find
    r, c = idx % nr, idx // nr
    order = np.argsort(-P[r, c], kind="stable")
    pa, pe = az[r[order], c[order]], el[r[order], c[order]]
    keep = np.ones(len(pa), bool)
    for i in range(len(pa)):
        if keep[i]:
            j = np.arange(i + 1, len(pa))
            keep[j[np.hypot(pa[j] - pa[i], pe[j] - pe[i]) < MIN_SEP_DEG]] = False
    pa, pe = pa[keep][:n_max], pe[keep][:n_max]
    if len(pa) == 0:
        r, c = np.unravel_index(np.argmax(P), P.shape)
        return np.array([[az[r, c], el[r, c]]])
    return np.column_stack([pa, pe])


def match(truth, peaks):
    """Assign peaks to sources (minimum total distance); with fewer peaks than sources, the nearest peak each."""
    n = len(truth)
    if len(peaks) >= n:
        best = min(permutations(range(n)),
                   key=lambda p: sum(np.hypot(*(peaks[p[s]] - truth[s])) for s in range(n)))
        return peaks[list(best)]
    return np.array([peaks[np.argmin(np.hypot(*(peaks - t).T))] for t in truth])


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("capture", help="capture id or folder, e.g. data/single_source_004")
    ap.add_argument("--data-dir", default=None, help="dataset folder (default: data/ of this repository)")
    ap.add_argument("--blocks", type=int, default=PAPER_BLOCKS)
    ap.add_argument("--calibration", default="multi_pilot", choices=["multi_pilot", "boresight", "none"])
    ap.add_argument("--fold", default=None, help="1-5 or all")
    ap.add_argument("--plot", default=None, help="save the BF, MVDR and MUSIC spectra to this image file")
    ap.add_argument("--view", default="azel", choices=["azel", "uv"],
                    help="plot axes: azimuth x elevation (default) or the U-V plane")
    ap.add_argument("--recompute-calibration", action="store_true",
                    help="recompute the calibration from the pilot captures (needs the full dataset)")
    args = ap.parse_args()

    path = capture_path(args.capture, args.data_dir)
    data_dir = args.data_dir or path.parent.parent
    cid = path.parent.name
    meta = read_json("captures.json", data_dir)[cid]
    import h5py
    with h5py.File(path, "r") as f:
        n_file = f["iq"].shape[0]
        is_sample = bool(f.attrs.get("is_sample", 0))
    n_blocks = min(args.blocks, n_file)
    truth = np.array([[s["az_deg"], s["el_deg"]] for s in meta["sources"]], float)
    n_src = len(truth)
    paper = meta.get("paper", {})

    if args.calibration == "multi_pilot":
        if args.fold in (None, "all"):
            folds = [paper["fold"]] if args.fold is None and paper.get("fold") else [1, 2, 3, 4, 5]
        else:
            folds = [int(args.fold)]
    else:
        folds = [None]

    print(f"{cid} ({meta['scenario']}): {n_blocks} of {n_file} blocks"
          f"{' (shortened sample)' if is_sample else ''}, calibration {args.calibration}"
          + (f", fold {'/'.join(map(str, folds))}" if folds[0] else ""))
    for s, t in enumerate(truth, 1):
        print(f"  source {s}: true Az {t[0]:+6.1f}  El {t[1]:+5.1f}")

    az, el = scan_grid()
    A = steering_vectors(az, el, data_dir)
    errs = {a: [] for a in ("BF", "MVDR", "MUSIC")}
    ests = {}
    for k in folds:
        if args.recompute_calibration and args.calibration != "none":
            coeff = calibration_from_pilots(args.calibration, k, data_dir)
        else:
            coeff = calibration_coefficients(args.calibration, k, data_dir)
        R = covariance(path, data_dir, n_blocks, coeff)
        P = spectra(R, A, n_src)
        for alg in errs:
            est = match(truth, find_peaks(P[alg], az, el, n_src))
            errs[alg].append(np.hypot(*(est - truth).T))
            ests[alg] = est

    ref = paper.get("error_deg") if args.calibration == "multi_pilot" else None    # the paper's errors
    full = n_blocks == PAPER_BLOCKS and (len(folds) == 5 or folds == [paper.get("fold")])
    print(f"  {'':6s} {'estimate (last fold)':>32s}   error (deg)" + ("   paper" if ref and full else ""))
    for alg, e in errs.items():
        e = np.mean(e, axis=0)
        est = "  ".join(f"({a:+6.2f}, {b:+5.2f})" for a, b in ests[alg])
        line = f"  {alg:6s} {est:>32s}   " + " ".join(f"{v:5.2f}" for v in e)
        if ref and full:
            r = ref[alg] if isinstance(ref[alg], list) else [ref[alg]]
            line += "   " + " ".join(f"{v:5.2f}" for v in r)
        print(line)

    if args.plot:
        title = (f"{cid}: {n_blocks} blocks, {args.calibration.replace('_', '-')} calibration"
                 + (f", fold {folds[-1]}" if folds[-1] else "")
                 + f"\nblack × = true source, red + = matched estimate, dashed = {THRESH_DB:g} dB peak-detection threshold")
        plot_spectra(R, P, ests, truth, az, el, data_dir, title, args.plot, args.view)
        print(f"  figure: {args.plot}")


# MATLAB's parula colormap (sampled at 9 points), the colormap of the paper's figures
PARULA = [(0.2422, 0.1504, 0.6603), (0.2813, 0.2978, 0.9391), (0.2021, 0.4788, 0.9911), (0.1300, 0.6391, 0.8918),
          (0.0704, 0.7457, 0.7258), (0.3594, 0.8018, 0.4629), (0.7858, 0.7573, 0.1598), (0.9948, 0.7922, 0.2007),
          (0.9769, 0.9839, 0.0805)]
# Colour ranges (dB below the peak of each spectrum), as in the paper's figures: BF from -25 dB (its sidelobes and
# nulls lie 14 to 25 dB below the peak); MVDR and MUSIC each from the lowest value of its map (whole dB), because
# their background is flat to within 1-2 dB at a level that differs between captures (-6 to -11 dB).
BF_FLOOR_DB = -25


def plot_spectra(R, P, ests, truth, az, el, data_dir, title, path, view="azel"):
    """BF, MVDR and MUSIC spectra with the true and matched directions and the peak-detection threshold, in the
    style of the paper's figures. view "azel": azimuth x elevation on a regular 0.5-degree grid over the paper's
    70-degree scan cone, in dB relative to the peak over the scan grid; "uv": U = cos(El) sin(Az), V = sin(El) on the
    scan grid P."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("parula", PARULA)
    if view == "azel":
        X, Y = np.meshgrid(np.arange(-70, 70.25, 0.5), np.arange(-70, 70.25, 0.5))
        inside = (np.cos(np.radians(Y)) * np.sin(np.radians(X)))**2 + np.sin(np.radians(Y))**2 \
            <= np.sin(np.radians(70))**2
        n_src = len(truth)
        S = spectra(R, steering_vectors(X, Y, data_dir), n_src, normalize=False)
        Pmax = {a: p.max() for a, p in spectra(R, steering_vectors(az, el, data_dir), n_src, normalize=False).items()}
        S = {a: np.where(inside, p - Pmax[a], np.nan) for a, p in S.items()}
        xy = lambda a, e: (a, e)
    else:
        xy = lambda a, e: (np.cos(np.radians(e)) * np.sin(np.radians(a)), np.sin(np.radians(e)))
        (X, Y), S = xy(az, el), P
    style = {"font.family": "serif", "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "DejaVu Serif"],
             "mathtext.fontset": "stix", "font.size": 8, "font.weight": "bold", "axes.labelweight": "bold",
             "axes.titleweight": "bold", "axes.labelsize": 8, "axes.titlesize": 9, "axes.linewidth": 0.9,
             "xtick.direction": "in", "ytick.direction": "in", "axes.unicode_minus": True}
    with plt.rc_context(style):
        fig, axs = plt.subplots(1, 3, figsize=(7.16, 2.95), layout="constrained")
        meshes = {}
        for ax, alg in zip(axs, ("BF", "MVDR", "MUSIC")):
            lo = BF_FLOOR_DB if alg == "BF" else min(-3, int(np.floor(np.nanmin(S[alg]))))
            meshes[alg] = ax.pcolormesh(X, Y, S[alg], shading="gouraud", cmap=cmap, vmin=lo, vmax=0, rasterized=True)
            ax.contour(X, Y, S[alg], levels=[THRESH_DB], colors="w", linewidths=1.0, linestyles="--")
            tx, ty = xy(truth[:, 0], truth[:, 1])         # true source: black x with a thin white outline
            ax.plot(tx, ty, "x", color="w", ms=8, mew=3.0)
            ax.plot(tx, ty, "x", color="k", ms=8, mew=1.5)
            ax.plot(*xy(ests[alg][:, 0], ests[alg][:, 1]), "+", color=(0.9, 0, 0), ms=8, mew=1.6)
            if view == "azel":
                ax.set(xlim=(-70, 70), ylim=(-70, 70), xticks=range(-60, 61, 30), yticks=range(-60, 61, 30),
                       xlabel="Azimuth (°)")
                ax.grid(color="w", lw=0.3, alpha=0.4)
                if alg == "BF":
                    ax.set_ylabel("Elevation (°)")
                else:
                    ax.set_yticklabels([])
            else:
                circ = np.linspace(0, 2 * np.pi, 361)
                ax.plot(np.cos(circ), np.sin(circ), "k-", lw=0.6)
                ax.set(xlim=(-1, 1), ylim=(-1, 1), xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="U = cos El sin Az")
                if alg == "BF":
                    ax.set_ylabel("V = sin El")
            ax.set_aspect("equal")
            ax.set_title(alg)
        for ax, alg in zip(axs, ("BF", "MVDR", "MUSIC")):     # a colour bar per panel, the label on the last only
            lo = meshes[alg].norm.vmin
            step = 5 if alg == "BF" else (1 if lo >= -6 else 2)
            fig.colorbar(meshes[alg], ax=ax, label="Normalized power (dB)" if alg == "MUSIC" else None,
                         ticks=np.arange(0, lo - 0.5, -step)[::-1], shrink=0.85)
        fig.suptitle(title, fontsize=9, fontweight="normal")
        fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
