# OTFS PAPR benchmark under power-amplifier nonlinearity

Simulation code and result files for the paper

> N. Benadjina and M. Lashab, "Does PAPR Reduction Pay Off in High-Mobility OTFS? A Benchmark of
> Distortionless and Clipping-Based Schemes under Power-Amplifier Nonlinearity", submitted to
> *Physical Communication* (Elsevier), 2026.

The code compares selected mapping (SLM), partial transmit sequences (PTS), symbol interleaving and
iterative clipping and filtering (CF) for zero-padded OTFS. It measures four-times oversampled PAPR, PSD and
ACLR after a Rapp power amplifier, and BER over a nine-path EVA channel at 500 km/h with fractional
Doppler, using a delay-time MRC detector and a block-LMMSE detector.

## Repository layout

| Path | Content |
|---|---|
| `code/Paper1_OTFS_PAPR_benchmark_v3.m` | Main simulator (MATLAB). Modes: `quick`, `ccdf`, `psd`, `ber`, `ibo`, `evm`. |
| `code/run_paper_results.m` | The exact calls that produce every result of the paper. |
| `code/make_figures.py` | Builds the paper figures (vector PDF) from the `.mat` result files (Python 3, NumPy, SciPy, Matplotlib). |
| `code/legacy/` | Earlier versions of the simulator that produced some of the stored results (see below). |
| `results/ccdf/` | PAPR CCDF, 2·10^4 frames (`.mat` + summary). |
| `results/psd/` | PSD and ACLR for Rapp p = 2, 3, 10, IBO 3/5/7/9 dB, 2000 frames. |
| `results/ber_snr/` | BER versus Es/N0 at IBO = 5 dB (distortionless schemes only). |
| `results/ber_ibo/` | BER versus IBO at Es/N0 = 30 dB, PA applied on the 4x oversampled signal, 1000 frames per point, with `error_counts.csv`. |
| `results/ber_ibo_nyquist_pa_v2/` | Same as above but with the PA applied at the Nyquist rate (earlier model, kept for comparison), with `error_counts.csv`. |
| `results/evm/` | In-band EVM and mean-power change of each technique before the PA. |
| `tools/export_error_counts.py` | Exports frames, bits, errors and BER per point and per detector to CSV. |
| `logs/` | Console logs of the runs. |

## Which script produced which result

| Result | Script | Notes |
|---|---|---|
| CCDF, PSD, ACLR | `code/legacy/Paper1_OTFS_PAPR_benchmark_v2.m` | Identical to v3 for these modes. |
| BER vs Es/N0 | `code/legacy/Paper1_OTFS_PAPR_benchmark.m` (mode `ber`) | PA at the Nyquist rate; 200 frames per point (700 at 30 dB). |
| BER vs IBO, required IBO | `code/Paper1_OTFS_PAPR_benchmark_v3.m` (mode `ibo`) | PA on the 4x oversampled signal, then band-limited. |
| EVM | `code/Paper1_OTFS_PAPR_benchmark_v3.m` (mode `evm`) | 2000 frames. |

## Reproducing the results

1. Requirements:
   - MATLAB R2023a or later with the Communications Toolbox (`qammod`, `qamdemod`).
   - Optional: the Parallel Computing Toolbox, which the `parfor` loops use.
2. In MATLAB, `cd code` and run `run_paper_results`. Approximate run times on a 4-core PC:
   - CCDF: about 2 min.
   - PSD: about 0.5 min for each value of p.
   - BER versus IBO: about 30 min for each value of p.
3. Copy the files written to `code/Paper1_results/` to the matching `results/` sub-folder.
4. Run `python code/make_figures.py results <out_dir>`. The paths inside the script match the file tags.

All random numbers are seeded (`cfg.sim_seed`, `cfg.table_seed`), so a run reproduces the stored files.
Within each frame, the same data, channel and noise realisations are used for every technique.

## Main parameters

- N = 16, M = 64, zero padding L_ZP = 8, 16-QAM.
- Δf = 30 kHz, fc = 4 GHz.
- EVA channel at 500 km/h: k_max = 0.99, nine paths on five distinct delay taps {0, 1, 2, 3, 5}.
- SLM: U = 16, 4 bits of side information.
- PTS: V = 4 adjacent Doppler sub-blocks, W = 4, 6 bits.
- Interleaving: K = 16 permutations of the data symbols, 4 bits.
- CF: clipping ratio 6 dB, 4 iterations, ZP rows re-zeroed, no side information.
- Oversampling L = 4.
- Rapp PA with p ∈ {2, 3, 10}.

## Licence and citation

The code is released under the MIT licence (see `LICENSE`). Please cite the paper (see `CITATION.cff`).
