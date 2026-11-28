# 02 · Seismic Signal Denoising and Frequency Analysis

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 3 · Signal processing |
| Development priority | High: next after 01b |
| Tools | NumPy, SciPy (`signal`), PyWavelets, ObsPy, Matplotlib |

## Research question
How much signal can be recovered from noisy seismic traces, and which denoising method preserves the events that matter (first arrivals, reflections)?

## Objectives
1. Implement the DFT/FFT and short-time Fourier transform (STFT) and check them against NumPy/SciPy.
2. Design Butterworth bandpass and notch filters; study phase distortion (zero-phase `filtfilt` vs causal).
3. Implement wavelet shrinkage denoising (Donoho–Johnstone soft/hard thresholding) and compare it with Fourier filtering.
4. Quantify SNR before and after, and the effect of noise on automatic event detection (STA/LTA picker).

## Implementation plan
- [ ] DFT as a matrix product → FFT check
- [ ] Butterworth poles → `scipy.signal` comparison
- [ ] Discrete wavelet transform via filter banks (Haar first, then Daubechies)
- [ ] STA/LTA trigger

## Validation plan (known-answer tests → `tests/`)
- [ ] Parseval's theorem: energy equal in time and frequency domains
- [ ] A pure sinusoid in → a single spectral peak at the right bin
- [ ] A synthetic Ricker-wavelet trace + known Gaussian noise: SNR improvement measured against the clean truth
- [ ] Filter frequency response matches the analytic Butterworth magnitude

## Planned figures
- Spectrum and spectrogram of a noisy trace
- Denoising comparison (Butterworth vs wavelet) with SNR
- Pick-error vs SNR curve

## Folder contents
| File | Purpose |
|---|---|
| `README.md` | Research plan and validation criteria |
| `REFERENCES.md` | Papers and books for this topic |
| `DATA_SOURCES.md` | Where to get data and how to load it |
| `data/` | Local data (git-ignored) |
| `run_pipeline.py`, `THEORY.md`, `figures/` | Added when the project is built |

## Completion criteria

A completed study will include a reproducible pipeline, relevant validation cases, documented data provenance, reported results and limitations, and a method explanation supported by references.
