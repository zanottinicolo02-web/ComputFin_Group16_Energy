# Project H — Additive Bachelier Model (MATLAB Library)

**Group 16:** Carlo Cirilli, Lukas Grinsvall, Federico Boschi, Ravan Goler, Nicolò Zanotti  
**Course:** Computational Finance 2026/2027 — Politecnico di Milano  
**Reference:** R. Baviera & M. D. Massaria (2026), *"The additive Bachelier model with an application to the oil option market in the Covid period"*, *J. Comput. Appl. Math.* 487, 117741.

## Quick Start

1. Open MATLAB with `Project_H/` as the current working directory.
2. Run:
   ```matlab
   main
   ```
   `main.m` automatically calls `startup_project()` to add all library subfolders to the MATLAB path, loads `DATA_WTI.xlsx` (caching a local `.mat` file on the first run), executes all sections **i–xii**, prints all numerical diagnostics to the Command Window, and saves all figures to `./figures/`.

## Library Structure

| Folder / File | Description |
| :--- | :--- |
| `main.m` | Master script executing Points `i`–`xii` sequentially |
| `startup_project.m` | Adds all library subfolders to the MATLAB path |
| `DATA_WTI.xlsx` | CME WTI crude oil option settlement dataset (Jan–Aug 2020) |
| `bachelier/` | Bachelier call/put pricing, `erfcx`-stabilized normalized call, implied vol, closed-form time-dependent Asian call |
| `additive_model/` | Tempered-stable Laplace exponent, characteristic function, analyticity strip, single-FFT Bachelier–Lewis pricer, real-space quadrature, ATM derivatives (Eq. 14), implied vol, negative-price statistics |
| `data/` | Dataset loader with automatic `.mat` cache & Cascade calibration Steps 1–2 (`extract_market_surface`) |
| `calibration/` | Tail & ATM initial guesses (Props. 2.8–2.9), single-FFT Step 3 objective & optimizer, 91-day multi-date calibration |
| `montecarlo/` | Linear total-variance interpolation, single-FFT increment CDF (`lewis_cdf_fft`), Lewis-FFT-S path simulator, Asian MC pricer with European control variate |
| `benchmarks/` | Global Lévy Bachelier (Eq. 23) and slice-by-slice calibration benchmarks |
| `plotting/` | Modular plotting functions for Points `ii`–`xii` |
| `utils/` | CME WTI business-day calendar, figure exporter, console formatting |

## Requirements

- Base MATLAB (tested on MATLAB R2025b).
- Optimization Toolbox (`lsqnonlin`) is used automatically when available, with a built-in fallback to base MATLAB `fminsearch` otherwise; no Statistics Toolbox dependency.
