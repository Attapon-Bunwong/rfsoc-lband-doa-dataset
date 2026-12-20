# RFSoC L-Band DOA Chamber Dataset

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25325171.svg)](https://doi.org/10.5281/zenodo.25325171)

Sixteen-channel complex baseband (I/Q) recordings of a 4 × 4 L-band antenna array, digitized by a single RFSoC
device in a semi-anechoic EMC test chamber, with one, two, or three transmitters at known directions. The dataset is meant for
developing and comparing array calibration and direction-of-arrival (DOA) estimation methods on real hardware data,
including its imperfections: channel phase and gain mismatch, mutual coupling, and residual chamber reflections.

It accompanies the paper *RFSoC-Based L-Band DOA Estimation With a 4 × 4 Array: Design, Pilot Calibration, and
Chamber Validation* by W. Potakum, A. Bunwong, and A. Apavatjrut (publication details to be added).

| | |
|---|---|
| Array | inner 4 × 4 of a 6 × 6 dual-polarized Vivaldi array: 16 horizontally polarized elements, 0.1 m spacing (0.474 λ) |
| Signal | near 1420 MHz (the hydrogen line); a CW tone, or one tone per transmitter in multi-source captures |
| Receiver | Xilinx Zynq UltraScale+ RFSoC (ZCU216 board), direct sampling at 2457.6 MSPS, on-chip down-conversion to complex I/Q at 245.76 MSPS |
| Captures | 117: 66 single-source, 39 two-source, 12 three-source |
| Ground truth | azimuth and elevation of every source in every capture |
| Size | 8.4 GB on Zenodo ([10.5281/zenodo.25325171](https://doi.org/10.5281/zenodo.25325171)); this repository holds the code, the metadata and two short sample captures (10 MB) |

## Hardware

<p align="center">
  <img src="images/receiver.jpg" width="32%" alt="Receiver enclosure with the ZCU216 RFSoC board, the bandpass filters and baluns, and the power supply">
  <img src="images/array_in_chamber.jpg" width="32%" alt="Rear view of the antenna array on its mobile frame in the EMC test chamber">
  <img src="images/array_front.jpg" width="32%" alt="Front view of the 6 x 6 dual-polarized Vivaldi array">
</p>
<p align="center"><em>(a) Receiver enclosure with the ZCU216 RFSoC board (center), the bandpass filters and baluns
(right), and the power supply (left). (b) Rear view of the antenna array on its mobile frame in the EMC test chamber,
with pyramidal absorbers on the floor and walls. (c) Front view of the 6 × 6 dual-polarized Vivaldi array, with only
its inner 4 × 4 elements connected. (Fig. 1 of the paper.)</em></p>

![Block diagram: the 4 x 4 antenna array, the RF front end with a bandpass filter, LNA and 180-degree balun per channel, the ZCU216 RFSoC with the RF data converter (ADC, mixer, decimation by 10), the multiplexer, two DDR4 controllers, rate conversion and buffer and the Ethernet controller, and the MATLAB host PC on 1 GbE](images/system_architecture.png)

<p align="center"><em>System block diagram with the 4 × 4 antenna array, the per-channel RF front end, the RFSoC,
and the MATLAB host. The dots and the stacked row stand for the identical channels 3 to 14. (Fig. 2 of the
paper.)</em></p>

Each of the 16 channels passes a bandpass filter (VBFZ-1400-S+, 1350–1450 MHz), a low-noise amplifier (Fairview
FMAM1000), a balun and a DC block, then an ADC of a single XCZU49DR RFSoC. The ADCs sample the L-band signal directly
in the second Nyquist zone at 2457.6 MSPS (14 bit, all tiles synchronized); on-chip digital down-conversion and
decimation by 10 give complex I/Q samples at 245.76 MSPS, which are buffered and sent to a host PC. No analog mixer
or local oscillator is used. The dataset contains these I/Q samples exactly as delivered by the RFSoC.

The balun stage was built from the parts at hand and differs between channels. Eight channels use the baluns of the
XM655 card of the ZCU216 (four Mini-Circuits TCM2-33WX+, 10–3000 MHz, and four Anaren BD1631J50100AHF, 1.6–3.1 GHz),
and eight use 180° hybrid couplers (RFHB04G18GPI, 4–18 GHz) with additional cables of unequal length and an external
DC block (the XM655 card has DC-blocking capacitors behind its baluns). Twelve of the sixteen baluns thus work
outside their rated band, which gives large gain and phase differences between the channels. The calibration of
the paper corrects these gain and phase differences. The bandpass filters, amplifiers, antennas and their cables are the same
in every channel.

Which channel has which balun was not recorded, but the data identify it (paper, Section IV-D):

| Channels | Balun | Evidence |
|---|---|---|
| 1–4, 9–12 | hybrid coupler | about 7 dB less received power and 5 dB lower receiver noise than the other eight |
| 5, 6, 13, 14 | BD1631J50100AHF | lag channels 7, 8, 15, 16 by 124°, as the vendor S-parameters predict (126°) |
| 7, 8, 15, 16 | TCM2-33WX+ | |

The antenna is a 6 × 6 array of dual-polarized Vivaldi elements. Only the horizontal polarization of the inner
4 × 4 elements is connected (16 ADC channels on one board), so the dataset contains this 4 × 4 array in one
polarization. The outer ring of elements is not connected. It gives the edge elements of the 4 × 4 array neighbors
on all sides, for more symmetric element patterns, at the cost of stronger mutual coupling.

## Measurement setup

The array stands on a turntable in a semi-anechoic EMC test chamber (not a fully anechoic antenna chamber); the transmitters are 10 m away, well in the far field
(about 2 m at this aperture).

* **Azimuth** is set by rotating the array on the turntable and, for multi-source captures, by the lateral offset of
  each transmitter: Az = turntable azimuth + atan(offset / 10 m).
* **Elevation** is set by the transmitter height h: El = atan((h − 180 cm) / 10 m). Heights 110, 180, 250, 285 and
  393 cm give −4.0°, 0°, +4.0°, +6.0° and +12.0°.
* **Transmitters.** Single-source captures: a horn antenna driven by a signal generator and a power amplifier,
  transmitting a CW tone at 1420 MHz. Multi-source captures: every source is an ADALM-Pluto software-defined radio.
  In the two-source captures each drives a single Vivaldi element of the array type; in the three-source captures the
  elevated center source drives the horn of the single-source captures and the two outer sources drive Vivaldi
  elements. Each runs at a transmit gain of -20 dB. Their tones are received about 3 MHz below the single-source tone
  (`signal_offset_hz` in `setup.json`) and 1–2 kHz apart from each other; the calibration, measured at 1420 MHz, is
  applied to them about 0.2 % away from its own frequency.
* **Incoherent sources.** The transmitters have independent oscillators. Within one 133 µs block the sources are
  partly coherent (their relative phase rotates with the 1–2 kHz offset), and their relative phases change at random
  between blocks, which are recorded about 1.4 s apart.
  Estimate the covariance over many blocks (all 100 of a multi-source capture), not from a single block: MUSIC and
  MVDR need incoherent sources.

## What is in the dataset

| Scenario | Captures | Sources | Blocks per capture |
|---|---|---|---|
| single-source | 66 = 33 directions × 2 transmit power levels | 11 azimuths (0°, ±4°, ±10°, ±20°, ±35°, ±60°) × 3 elevations (−4°, 0°, +4°) | 30 |
| two-source | 39 = 13 source pairs × turntable at −20°, 0°, +20° | separations from 5° to 40° | 100 |
| three-source | 12 = 4 source triples × turntable at −20°, 0°, +20° | two sources at El 0°, one at El +12° | 100 |

Transmit power (signal generator setting) of the single-source captures: −10 dBm (high) and −30 dBm (low); the
+4° elevation row used −7.76 dBm and −27.76 dBm. The median per-channel SNR over the full 245.76 MHz band is about
26 dB at the high and 7 dB at the low power level, before the processing gain of a capture.

### Terms used throughout

| Term | Meaning |
|---|---|
| **capture** | one recording of all 16 channels with fixed source positions, transmit settings and turntable azimuth |
| **block** | 32,768 consecutive complex samples of all 16 channels, sampled simultaneously (133 µs) |
| **snapshot** | one 16-channel complex sample, the vector **x**(t) of array processing |
| **channel** | one receive chain; channel *k* is connected to array element *k* |
| **source** | one transmitter |

Within a block the samples are contiguous. Blocks are recorded about 1.4 s apart (the first two about 4 s apart), so a
single-source capture spans about 45 s and a multi-source capture about 145 s.

## Repository structure

```
├── README.md
├── LICENSE                       MIT (code), CC BY 4.0 (data, images)
├── CITATION.cff
├── images/                       figures of this README
├── code/
│   ├── python/                   quickstart.py, load.py, demo.py, download.py, requirements.txt
│   └── matlab/                   quickstart.m, load_capture.m, demo.m, calibrate.m
└── data/
    ├── setup.json                array geometry, channel-to-element map, angle convention, receiver settings
    ├── captures.json             all 117 captures: scenario, sources and their ground truth, settings, use in the paper
    ├── calibration.json          the calibration coefficients of the paper
    ├── SHA256SUMS.txt            checksums of the Zenodo files
    ├── single_source_004/iq.h5   sample capture (first 4 blocks), included in this repository
    ├── two_source_002/iq.h5      sample capture (first 4 blocks), included in this repository
    └── …                         the other captures, same layout (download from Zenodo, see below)
```

`setup.json` and `captures.json` describe the **whole** dataset, so you can see every capture and its ground truth
before downloading the data.

## Getting the data

**Samples (in this repository).** `single_source_004` (one source at Az −10°, El −4°; the capture of the example
figure in the paper) and `two_source_002` (two sources at Az +20° and −20°). To keep the repository small, each sample
holds the first 4 blocks of its capture (131,072 snapshots, about 5 MB), which is enough to run the demo. Their format
is the same as the full data, so code written for the samples runs unchanged on the full dataset.

**Full dataset (Zenodo).** All 117 captures with all their blocks (8.4 GB) are archived openly on
Zenodo, https://doi.org/10.5281/zenodo.25325171. The record holds three archives, `single_source.zip` (2.2 GB), `two_source.zip`
(4.8 GB) and `three_source.zip` (1.5 GB), which unpack into `data/` (one folder per capture, replacing the shortened
samples); the same `setup.json`, `captures.json` and `calibration.json` as this repository; and `SHA256SUMS.txt`. To
download, check and unpack all three scenarios, or only one, run in a terminal from the repository folder (see
[Quick start](#quick-start)):

```sh
python code/python/download.py
python code/python/download.py --scenario two_source
```

## Data format

### `data/<capture_id>/iq.h5`

| HDF5 dataset | Type and shape | Content |
|---|---|---|
| `/iq` | int16 `[n_blocks, 16, 32768, 2]` | samples in ADC codes; last index: 0 = I, 1 = Q; second index: channel 1–16 |
| `/block_time_s` | float64 `[n_blocks]` | start time of each block, in seconds after the first block |

Shapes are given in C order, as h5py and numpy show them; MATLAB's `h5read` shows the reverse order
(`[2, 32768, 16, n_blocks]`). The file is compressed losslessly (HDF5 shuffle + deflate), which every HDF5 reader
decodes transparently. Attributes of the file: `dataset`, `capture_id`, `scenario`, `sample_rate_hz` (245760000),
`n_blocks`, `samples_per_block` (32768), `is_sample` (1 for the shortened samples in this repository, 0 for the full
captures).

In the complex baseband the single-source CW tone appears at +20.00 MHz and the multi-source signals at about
+16.99 MHz (`signal_offset_hz` in `setup.json`). Covariance-based methods do not need to shift them; the paper's
processing multiplies every channel by exp(−j2π · 20 MHz · n / 245.76 MHz), which leaves the covariance unchanged.

### `data/captures.json`

One entry per capture, keyed by the capture id. The single-source sample and a two-source capture:

```json
"single_source_004": {
  "scenario": "single_source",
  "signal": "CW tone",
  "turntable_az_deg": -10,
  "n_blocks": 30,
  "sources": [
    {"az_deg": -10, "el_deg": -4, "tx_height_cm": 110, "lateral_offset_cm": 0, "transmitter": "horn", "tx_power_dbm": -10}
  ],
  "ground_truth": "validated",
  "paper": {"role": "pilot and test", "fold": 5, "error_deg": {"BF": 1.329, "MVDR": 1.324, "MUSIC": 1.329}}
},
"two_source_002": {
  "scenario": "two_source",
  "signal": "tones from independent transmitters",
  "turntable_az_deg": 0,
  "n_blocks": 100,
  "sources": [
    {"az_deg": 20, "el_deg": 0, "tx_height_cm": 180, "lateral_offset_cm": 369, "transmitter": "ADALM-Pluto, Vivaldi element"},
    {"az_deg": -20, "el_deg": 0, "tx_height_cm": 180, "lateral_offset_cm": -363, "transmitter": "ADALM-Pluto, Vivaldi element"}
  ],
  "ground_truth": "nominal",
  "paper": {"role": "test only", "error_deg": {"BF": [5.016, 1.896], "MVDR": [2.073, 2.411], "MUSIC": [4.995, 4.065]}}
}
```

| Field | Meaning |
|---|---|
| `scenario` | `single_source`, `two_source` or `three_source` |
| `signal` | `CW tone` (single-source) or `tones from independent transmitters` (multi-source; see *Measurement setup*) |
| `turntable_az_deg` | azimuth setting of the turntable under the array |
| `n_blocks` | number of blocks of the full capture (the samples in this repository hold 4) |
| `sources` | one entry per transmitter: `az_deg`, `el_deg` = **ground truth**; `tx_height_cm`, `lateral_offset_cm` = transmitter position (formulas in `setup.json`, `geometry`); `transmitter` (`horn`: signal generator, power amplifier and horn; `ADALM-Pluto, Vivaldi element`; `ADALM-Pluto, horn`); single-source only: `tx_power_dbm` (signal generator setting) |
| `ground_truth` | `validated`: single-source captures, whose DOA estimates agree with it (within 3.2°); `nominal`: from the test geometry (multi-source captures, whose merged peaks allow no such check); `uncertain`: the test plan and the DOA estimates disagree, see `note` and *Known issues* |
| `note` | only where needed: a known problem with the capture's metadata |
| `paper` | only for the 72 captures used in the paper: `role` (`pilot and test`, `pilot only`, `test only`), cross-validation `fold`, and the DOA error the paper reports (`error_deg`, multi-pilot calibration; for multi-source captures one value per source, mean over the five folds) |

`az_deg` and `el_deg` are the nominal angles of the test plan, as used in the paper; the exact geometric angles
(from the turntable azimuth, the transmitter position and the 10 m range) differ by at most 0.3°. Captures are
numbered by scenario, then transmit power, elevation and azimuth (single-source: `single_source_k` and
`single_source_k+33` are the same direction at −10 and −30 dBm), or by source configuration and turntable azimuth
−20°, 0°, +20° (multi-source).

### `data/setup.json`

Carrier, sample rate, the measured signal offsets, the array (element positions), the angle convention, the chamber
geometry and the receiver. Element positions, in metres, in the frame of the angle convention below:

| ch | y | z | | ch | y | z | | ch | y | z | | ch | y | z |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | −0.15 | +0.15 | | 5 | −0.05 | +0.15 | | 9 | +0.05 | +0.15 | | 13 | +0.15 | +0.15 |
| 2 | −0.15 | +0.05 | | 6 | −0.05 | +0.05 | | 10 | +0.05 | +0.05 | | 14 | +0.15 | +0.05 |
| 3 | −0.15 | −0.05 | | 7 | −0.05 | −0.05 | | 11 | +0.05 | −0.05 | | 15 | +0.15 | −0.05 |
| 4 | −0.15 | −0.15 | | 8 | −0.05 | −0.15 | | 12 | +0.05 | −0.15 | | 16 | +0.15 | −0.15 |


### `data/calibration.json`

The gain and phase calibration of the paper: 16 complex coefficients c<sub>k</sub> = `re[k]` + j `im[k]` (channel 1
to 16), applied as x<sub>cal,k</sub>(t) = c<sub>k</sub> x<sub>k</sub>(t). |c<sub>k</sub>| is the inverse of the gain
of channel k relative to channel 1, and arg c<sub>k</sub> its phase correction. (Version 1.0.0 of the dataset held
the phase-only calibration of the first manuscript, with |c<sub>k</sub>| = 1.)

```json
{
  "boresight": {"pilot": "single_source_017", "re": [...], "im": [...]},
  "multi_pilot": [
    {"fold": 1, "test": ["single_source_00x", ...], "re": [...], "im": [...]},
    ...
  ]
}
```

* `boresight`: from the boresight capture (`single_source_017`, Az 0°, El 0°) alone;
* `multi_pilot`: one entry per cross-validation fold, fitted to all high-power single-source captures that are not
  in the fold's `test` list (the boresight capture included). The paper evaluates each single-source capture with
  the calibration of its own fold, and each multi-source capture with all five (errors averaged).

![Offline calibration and DOA evaluation pipeline: 16-channel I/Q captures, 30 blocks, cross-validation split into 5 folds, mean gain and phase of each pilot, multi-pilot gain and phase fit, calibration matrix, calibrated sample covariance, BF, MVDR and MUSIC spectra, and peak detection with source matching against the ground truth](images/calibration_pipeline.png)

<p align="center"><em>Offline calibration and DOA evaluation pipeline, repeated for each of the five cross-validation
folds (dashed frame). Numbers in parentheses are equation numbers of the paper, and the dashed bandpass filter is
optional and not applied. (Fig. 3 of the paper.)</em></p>

The coefficients follow from the pilot captures by the paper's equations (6)-(12); with the full dataset,
`calibration_from_pilots(kind, fold, data_dir)` (`code/python/load.py`) and `calibrate(kind, fold, data_dir)`
(`code/matlab/calibrate.m`) recompute them, identical to this file to within 10<sup>−12</sup>.

### Conventions

* The array lies in the y–z plane and looks along +x. Azimuth (Az) is measured from +x towards +y, elevation (El)
  from the x–y plane towards +z.
* Steering vector (eq. (1) of the paper): **a** = exp(j 2π/λ **E** **ξ**), taken element by element, where row *n*
  of the 16 × 3 matrix **E** is the position (x, y, z) of the element of channel *n* (x = 0; y and z from
  `setup.json`), **ξ** = [cos El cos Az, cos El sin Az, sin El]<sup>T</sup> is the unit vector toward the source,
  and λ = 0.2111 m (the convention of the processing code with which the ground truth was validated).
* Units: degrees, metres, seconds, hertz; transmit power in dBm is the signal generator setting, not radiated power.

## Quick start

Download or clone this repository. The paths below start from its folder (the one with this README).

**Python**, in a terminal (Linux / macOS shell, PowerShell or Command Prompt) opened in the repository folder:

```sh
pip install -r code/python/requirements.txt
python code/python/quickstart.py
```

**MATLAB**, in the Command Window, with the repository folder as the current folder (no toolboxes needed):

```matlab
cd code/matlab
quickstart
```

Both read the sample `single_source_004` (or another capture: `python code/python/quickstart.py data/two_source_002`,
`quickstart('two_source_002')`), form its 16 × 16 sample covariance matrix from the first 30 blocks (all, if fewer),
and print each channel's power and uncalibrated phase relative to channel 1:

```
single_source_004: 4 blocks, X is 16 x 131072, R is 16 x 16
channel                      1      2      3      4      5      6      7      8      9     10     11     12     13     14     15     16
power (dB re 1 code^2)    48.8   52.9   52.4   52.8   52.4   58.6   55.9   56.7   49.9   50.9   50.5   52.1   50.7   57.6   55.0   56.6
phase vs channel 1 (deg)     0     -7     93     25    149   -154     10    -81    -45    -67    -45    -21    117    104   -107   -100
(uncalibrated: the phases include each channel's own offset; see calibration.json)
```

Their core, to reuse in your own code (the helpers `load.py` and `load_capture.m` also return the metadata; `load.py`
has `covariance`, `steering_vectors` and `calibration_coefficients` too):

```python
import h5py, numpy as np

with h5py.File("data/single_source_004/iq.h5", "r") as f:
    iq = f["iq"][:30]                      # first 30 blocks (all, if fewer): (n_blocks, 16, 32768, 2) int16

x = iq[..., 0] + 1j * iq[..., 1]           # (n_blocks, 16, 32768) complex
X = np.concatenate(list(x), axis=1)        # 16 x (n_blocks * 32768): one snapshot per column
R = X @ X.conj().T / X.shape[1]            # 16 x 16 sample covariance matrix
```

```matlab
iq = h5read('data/single_source_004/iq.h5', '/iq');                    % all blocks: 2 x 32768 x 16 x n_blocks int16
x  = complex(double(iq(1,:,:,:)), double(iq(2,:,:,:)));
X  = reshape(permute(x, [3 2 4 1]), 16, []);                            % 16 x (32768 * n_blocks)
R  = (X * X') / size(X, 2);                                             % 16 x 16 sample covariance matrix
```

### Demo

Calibration, BF / MVDR / MUSIC spatial spectra, peak search and the error against the ground truth, with the scan
grid, peak rules and calibration of the paper; the second command also plots the spectra. With the full dataset,
`--recompute-calibration` (MATLAB: `'Recompute', true`) computes the calibration from the pilot captures instead of
reading `calibration.json`. Python (terminal):

```sh
python code/python/demo.py data/single_source_004
python code/python/demo.py data/two_source_002 --plot two_source_002.png
```

MATLAB (Command Window, in `code/matlab`):

```matlab
demo('single_source_004')
demo('two_source_002', 'Plot', true)
```

Output of the MATLAB demo on the samples in this repository (4 blocks each; the Python demo also prints the
estimated directions):

```
single_source_004 (single_source): 4 blocks, calibration multi_pilot
  source 1: true Az  -10.0  El  -4.0
         error (deg), mean over fold(s) 5
  BF       1.31
  MVDR     1.32
  MUSIC    1.31
two_source_002 (two_source): 4 blocks, calibration multi_pilot
  source 1: true Az  +20.0  El  +0.0
  source 2: true Az  -20.0  El  +0.0
         error (deg), mean over fold(s) [1 2 3 4 5]
  BF       7.11 34.16
  MVDR     4.38  3.40
  MUSIC    4.95  4.19
```

With only 4 blocks, the BF spectrum of `two_source_002` has one merged peak (near Az +14°) instead of two, so both
sources are matched to it; MVDR and MUSIC resolve the two sources. With the 30 blocks of the full capture, BF
resolves them too (below).

![BF, MVDR and MUSIC spectra of the two_source_002 sample over azimuth and elevation after calibration, with the true directions at Az +20 and -20 degrees as black crosses, the matched estimates as red plus signs, and the -5 dB peak-detection threshold as a dashed contour](images/demo_two_source_002.png)

*`demo('two_source_002', 'Plot', true)` (MATLAB) on the `two_source_002` sample: BF, MVDR and MUSIC spectra over azimuth and elevation, inside the
70° scan cone, in the style of the paper's figures (black × = true source, red + = matched estimate, dashed =
the −5 dB threshold of the peak search). The distance between × and + on this map is the DOA error as reported.
Colour ranges, relative to each spectrum's peak: BF −25 to 0 dB (its sidelobes and nulls); MVDR and MUSIC from the
lowest value of each map to 0 dB, since their background is nearly flat at a level that differs between captures. `--view uv` (MATLAB: `'View', 'uv'`) plots the
U-V plane (U = cos El sin Az, V = sin El) of the paper's figures instead.*

On a full capture (30 blocks) the demo reproduces the errors of the paper (the `paper` entries of `captures.json`,
which the Python demo prints alongside); with the full data, for example `two_source_002` (MATLAB):

```
two_source_002 (two_source): 30 blocks, calibration multi_pilot
  source 1: true Az  +20.0  El  +0.0
  source 2: true Az  -20.0  El  +0.0
         error (deg), mean over fold(s) [1 2 3 4 5]
  BF       4.22  2.01
  MVDR     4.38  3.40
  MUSIC    4.93  4.19
```

## Reproducing the paper

The paper uses 72 captures, each with its first 30 blocks: the 33 single-source captures at the high power level
(calibration pilots and, under 5-fold cross-validation, 32 test captures; the boresight capture is always a pilot),
and all 39 multi-source captures except the 12 with uncertain ground truth, which are never used for calibration.
`captures.json` gives each capture's role, fold and reported error, and `calibration.json` the coefficients, so
results can be compared on exactly the same split. From the released files, `demo.py` reproduces every DOA error
the paper reports (the `paper` entries of `captures.json`: 32 single-source captures with the calibration of their
fold, 39 multi-source captures averaged over the five folds) to within their printed precision, and
`calibration_from_pilots()` / `calibrate.m` reproduce `calibration.json` from the pilot captures.

## Known issues and limitations

* The chamber is a semi-anechoic chamber for EMC testing, not a fully anechoic antenna measurement chamber. Absorbers
  cover its walls and floor, but residual reflections remain; their level was not measured.
* The calibrated array still has angle-dependent errors of about 14.5° RMS in phase and 2.7 dB RMS in gain against
  the ideal steering model; see the paper.
* The ground truth of the multi-source captures is nominal (from the test geometry): their peaks often merge, so
  their DOA estimates cannot confirm it as they do for the single-source captures. Twelve of them have uncertain
  ground truth (next item).
* **Uncertain ground truth:** `two_source_028` to `_039` (4 source settings × 3 turntable positions, not used in the
  paper, `ground_truth` = `uncertain`). The test plan places the second source 20° (15° for `two_source_031` to
  `_033`) to the negative side of the turntable azimuth, and `az_deg` follows it. The MVDR and MUSIC peaks of each
  setting, however, favor the mirror position on the positive side. For `two_source_028` to `_033` the test plan's
  own lateral offset (`lateral_offset_cm`) also gives the mirror position, so `az_deg` and `lateral_offset_cm`
  disagree there. The measurement records do not settle which position is right. Leave these captures out of
  accuracy benchmarks, or use them with the mirror position as a stated assumption; `note` gives both candidates.
* A check of all 66 single-source captures with the paper's processing gives MVDR errors of at most 3.2° (median
  1.5°), at both power levels.
* The output power of the ADALM-Pluto radios (transmit gain -20 dB) was not measured, so the source powers in multi-source captures may
  be unequal.

## Citation

If you use the data, please cite both the paper and the dataset:

Dataset:

```bibtex
@dataset{potakum_rfsoc_lband_doa_2026,
  author    = {Potakum, Wijitra and Bunwong, Attapon and Apavatjrut, Anya},
  title     = {{RFSoC L-Band DOA Chamber Dataset: 16-Channel I/Q Captures of a 4 x 4 Array With One to Three Sources}},
  year      = {2026},
  publisher = {Zenodo},
  version   = {1.1.0},
  doi       = {10.5281/zenodo.25325171},
  url       = {https://doi.org/10.5281/zenodo.25325171}
}
```

The BibTeX entry of the paper will be added when it is published; until then, see `CITATION.cff`.

## License

Data (the Zenodo record, the samples and metadata here) and images: CC BY 4.0. Code: MIT. See `LICENSE`.

## Contact and acknowledgment

Questions about the dataset or the code: attapon.accelstack@gmail.com

The authors thank the National Astronomical Research Institute of Thailand (NARIT) for its support of this work. The phased array hardware was funded by the National Science, Research and Innovation Fund (NSRF)
through the Fundamental Fund of Thailand Science Research and Innovation (TSRI), allocated to NARIT, project "Prototype phased array receiver
system for the National Radio Telescope", fiscal years 2023 and 2024 (NRIIS project IDs 180532 and 198686).
