# Feedforward Digital Inverse Filtering for Capacitive Textile Pressure Sensors

Official MATLAB code and benchmark data for the manuscript:

> **Dynamic Lag and Asymmetric Recovery Compensation in Capacitive Textile Pressure Sensors via Feedforward Digital Inverse Filtering**  
> Mehmet Fatih Çelebi  
> Department of Mechatronics Engineering, Faculty of Technology, Marmara University, Istanbul, Turkey

---

## Repository Contents

- `run_sysid_benchmarks.m`: Hybrid continuous-time system identification pipeline (PCHIP resampling, Wiener power-law pre-linearization for Benchmark A2, and constrained `tfest` modeling across Benchmarks A1, A2, B, and C). Generates `identified_benchmarks.mat` and identification/validation figures.
- `design_inverse_filters.m`: Continuous-time zero-pole cancellation, roll-off regularization (`q = r` and strictly proper `q = r + 1`), Tustin discretization, causal bumpless asymmetric switching (Schmitt hysteresis + convex blending), and evaluation figures. Generates `inverse_filters.mat`.
- `timc_raw.csv`: Original raw experimental dataset for Benchmark A2 (6 inflation-deflation cycles, `fs = 10 Hz`, synchronized reference force gauge and raw textile sensor capacitance).
- `identified_benchmarks.mat`: Pre-computed continuous-time identified models and preprocessed benchmark structures.
- `inverse_filters.mat`: Synthesized discrete-time Tustin filter coefficients and validation results.

## Requirements

- MATLAB (tested on R2024b)
- System Identification Toolbox (`tfest`, `iddata`, `compare`)
- Signal Processing Toolbox (`butter`, `filtfilt`, `freqz`)
- Control System Toolbox (`tf`, `c2d`, `lsim`)

## Reproducing the Paper Results

1. Clone or download this repository and open the folder in MATLAB.
2. Run `design_inverse_filters.m` directly to reproduce all inverse-filter frequency responses, step-response speedups, and unseen multi-cycle force-tracking evaluations using `identified_benchmarks.mat`.
3. To re-run the full identification stage from scratch, run `run_sysid_benchmarks.m` (requires `timc_raw.csv` for Benchmark A2 and the digitized literature traces for Benchmarks A1, B, and C).

---

## Practical Guide: Applying This Method to Your Own Textile Sensor

If you develop textile or soft-robotic pressure sensors and want to compensate dynamic lag without modifying your sensor hardware, follow these five steps:

1. **Collect a clean calibration recording:** Record synchronized reference force/pressure `u(t)` and raw sensor output `y(t)` at a fixed sampling period `Ts`. Include either a step load/unload test or several loading-unloading cycles.
2. **Check for static saturation (optional Wiener step):** Plot loading `y` vs. `u`. If sensitivity drops strongly at higher loads, fit a monotonic power law `y - y0 = a * u^p` on the loading data and compute the statically linearized signal `v = (max(0, y - y0) / a)^(1/p)`. Otherwise, use `v = y`.
3. **Identify low-order minimum-phase models:** Using MATLAB's `tfest` (enforcing stability and free initial states), fit a low-order continuous-time model (`1p0z`, `1p1z`, or `2p1z`) with all poles and finite zeros strictly in the left-half plane. If loading and unloading speeds differ noticeably, identify separate models `G_load(s)` and `G_unload(s)`.
4. **Synthesize and discretize the inverse filter:** Form `H(s) = G(s)^(-1) / (tau_f * s + 1)^q` and convert to discrete time via `c2d(H, Ts, 'tustin')`.
   - Use `q = r` (minimal biproper) for clean/smooth signals.
   - Use `q = r + 1` (strictly proper biquad) for noisy raw measurements to get an automatic Nyquist null without an external pre-filter.
   - Tune `tau_f` so the high-frequency peak gain stays moderate (typically `2x` to `5x`).
5. **Deploy causally on an MCU or PC:** Implement the resulting 1st- or 2nd-order Tustin difference equation (`filter(bd, ad, v)`). If loading and unloading dynamics are asymmetric, run both branches in parallel and blend their outputs smoothly using the causal rate estimator, Schmitt deadband, and first-order blend filter provided in `design_inverse_filters.m`.

## License

This repository is released under the GNU General Public License v3.0 (`LICENSE`).
