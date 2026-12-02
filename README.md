# gs-07-multiband-fast-slow-decomposition

## Executive Summary

This benchmark evaluates joint slow-arousal and lagged fast-transient signal decomposition (`Joint_Multiband_Reg`) against `Mean_GSR` and `SingleBand_Lag_Reg` across four thermal noise levels (`noise_std` in `0.20, 0.50, 0.80, 1.20`) averaged over four random seeds (`11, 22, 33, 44`) in Julia (`src/multiband_decomposition.jl`) and Python (`scripts/run_gs07_multiband.py`).

`Joint_Multiband_Reg` retains substantially higher arousal variance (`arousal_r2 = 0.4243` at `noise_std = 0.20` and `0.1987` at `noise_std = 1.20`) than `SingleBand_Lag_Reg` (`0.0099` to `0.0048`) and `Mean_GSR` (`0.0025`), while keeping residual vascular leakage lower (`0.0279` at `0.20` noise and `0.0144` at `1.20` noise vs. `0.0478`–`0.0207` for `SingleBand_Lag_Reg` and `0.0973`–`0.0413` for `Mean_GSR`). Increasing thermal noise attenuates arousal retention from `0.4243` to `0.1987` and lowers `Joint_Multiband_Reg` selectivity from `15.31` to `13.84`.

## Method & Verification

- **Julia multiband & lag engine (`src/multiband_decomposition.jl`)**: Simulates `T = 240` time points (`TR = 2.0 s`) across `N = 60` parcels with slow arousal (`0.018 Hz` + `0.023 Hz`), fast/vascular waves (`0.078 Hz` + `0.105 Hz`) with transit lags (`-2.0 s` to `+2.0 s`), network fluctuations, and additive Gaussian noise; compares `Mean_GSR`, `SingleBand_Lag_Reg`, and `Joint_Multiband_Reg`.
- **Python runner & figure (`scripts/run_gs07_multiband.py`)**: Saves `results/multiband_decomposition.csv` and renders `figures/gs07_multiband_sweep.png`.
- **Verification gate (`tests/verify_gs07.py`)**: Confirms `Joint_Multiband_Reg` outperforms `Mean_GSR` and `SingleBand_Lag_Reg` on `arousal_r2` across all noise levels and shows higher selectivity at `0.20` noise than at `1.20` noise.

## Key Results Across Thermal Noise

- **Low noise (`noise_std = 0.20`)**: `Joint_Multiband_Reg` reaches `arousal_r2 = 0.4243`, `vasc_leakage_r2 = 0.0279`, and `selectivity = 15.31` (vs. `SingleBand_Lag_Reg` `arousal_r2 = 0.0099`, `selectivity = 0.21`; `Mean_GSR` `arousal_r2 = 0.0025`, `selectivity = 0.03`).
- **High noise (`noise_std = 1.20`)**: `Joint_Multiband_Reg` records `arousal_r2 = 0.1987`, `vasc_leakage_r2 = 0.0144`, and `selectivity = 13.84` (vs. `SingleBand_Lag_Reg` `arousal_r2 = 0.0048`, `selectivity = 0.23`; `Mean_GSR` `arousal_r2 = 0.0025`, `selectivity = 0.06`).

## Reproducibility

```bash
python3 scripts/run_gs07_multiband.py
python3 tests/verify_gs07.py
```

![gs-07 Multiband Sweep](figures/gs07_multiband_sweep.png)
