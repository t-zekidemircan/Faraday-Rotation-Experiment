# Faraday Rotation Experiment

PHYS 211 project, Bilkent University, Fall 2026. Kerem Danış, Serhan Şahin, Toygar Zeki Demircan.

We measured the Verdet constant of Schott LLF1 glass at 520 nm with a home-built polarimeter. The setup consists of a 3D-printed 7-layer solenoid, a stepper-motor-driven analyzer and a BPW34 photodiode read by an Arduino.

| Method | Verdet constant (rad T⁻¹ m⁻¹) |
|---|---|
| Fixed analyzer at 45° | 12.46 ± 0.35 (stat) ± 0.14 (sys) |
| Malus phase shift | 11.76 ± 0.48 (stat) ± 0.14 (sys) |
| Becquerel estimate | 13.7 ± 0.6 |

## Repository layout

| Folder | Content |
|---|---|
| [`final_analysis/`](final_analysis/) | Final measurement: raw data, field integral of the coil, Becquerel estimate, fits, figures and the Excel workbook. See its README. |
| [`design/glass_selection/`](design/glass_selection/) | `verdet_glasses.py`: Becquerel Verdet constants of the Schott glasses available to us. LLF1 was chosen from this comparison. Its expected rotations assume the old olive-oil coil. |
| [`design/olive_oil_setup/`](design/olive_oil_setup/) | `biot_savart_field.py`, `faraday_coil_optimizer_stl.py`: coil design for the earlier olive-oil setup described in the progress report. |

## Quick start

```
cd final_analysis
pip install -r requirements.txt
python field_integral.py
python becquerel_llf1.py
python analysis.py
```
