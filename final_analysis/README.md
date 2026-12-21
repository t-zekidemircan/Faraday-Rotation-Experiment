# Final analysis: Verdet constant of LLF1 glass at 520 nm

Code and data for the PHYS 211 final report *"Measurement of the Verdet Constant of LLF1 Flint Glass at 520 nm with a Motorized Polarimeter"* (T. Z. Demircan; group: K. Danış, S. Şahin, T. Z. Demircan, Bilkent University, December 2026).

This folder contains the final LLF1 measurement. The design scripts of the earlier stages are in `../design/`.

## Results

| Method | Slope (deg/A) | Verdet constant (rad T⁻¹ m⁻¹) |
|---|---|---|
| Fixed analyzer at 45° | 0.754 ± 0.021 | 12.46 ± 0.35 (stat) ± 0.14 (sys) |
| Malus phase shift | 0.712 ± 0.029 | 11.76 ± 0.48 (stat) ± 0.14 (sys) |
| Becquerel estimate | 0.83 ± 0.04 | 13.7 ± 0.6 (laser λ = 520 ± 10 nm) |

The systematic error (1.2 %) comes from the number of turns, N = 960 ± 10 (counted), and the layer radii (± 1 mm).

## Scripts

| File | What it does |
|---|---|
| `field_integral.py` | Field integral of the coil over the glass, ∫B dz = 1.056 mT m/A. It uses the closed-form integral of the finite-solenoid on-axis field, summed over 7 layers, and checks it against a direct sum over all turns. It also prints the sensitivity to the layer radii and to N, and plots the field profile (`figures/field_profile.png`). |
| `becquerel_llf1.py` | Becquerel Verdet constant from the Schott LLF1 Sellmeier coefficients, at 510, 520 and 530 nm. It first checks n_d and n_e against the datasheet. |
| `analysis.py` | Does the full analysis: Malus fit, Malus-phase method with a time-interpolated zero reference, fixed-analyzer method, weighted linear fits, Verdet constants, drift test, and the 0–3 A runs. It writes the figures to `output/figures/` and the numbers to `output/results.json`. |
| `make_xlsx.py` | Collects all data and fits into one Excel workbook in which the fits are written as formulas. |

Run them in order:

```
pip install -r requirements.txt
python field_integral.py
python becquerel_llf1.py
python analysis.py
python make_xlsx.py
```

## Data (`data/`)

Every file is a CSV written by the acquisition scripts during the measurements. Column names are partly in Turkish:

| Turkish | English |
|---|---|
| `aci_derece` | analyzer angle (deg) |
| `adim_no` | step / scan number |
| `deger` | fitted θ₀ (deg) |
| `hata_derece` | error (deg) |
| `tarama_no` | scan number |

| File | Content |
|---|---|
| `faraday_faz_20261216_173916*.csv` | Malus-phase method, ±1.5 A: 9 full scans in 2° steps (`_ham` = raw data) |
| `faraday_sirali_20261216_181956*.csv`, `faraday_repeat_20261216_184653*.csv` | Fixed-analyzer method, ±1.5 A (30 s per current, 5 Hz) |
| `faraday_sirali_20261216_164152*.csv`, `faraday_faz_20261216_160439*.csv` | Runs from 0 to 3 A (supplementary) |
| `faraday_kayma_*.csv` | Drift tests: 10 consecutive scans at I = 0, without and with the idler bearing |
| `sifir_20261216_171500.csv` | 30 s photodiode record at I = 0, used for the noise estimate |

## Coil geometry used in `field_integral.py`

- 3D-printed PETG barrel: 28 mm bore, 34 mm outer diameter, 190 mm winding length.
- One layer of paper (~0.1 mm) under the winding and between every two layers.
- 7 layers of enamelled copper wire: 1.15 mm bare conductor, about 1.23 mm with enamel (IEC 60317, grade 2).
- N = 960 ± 10 turns in total (counted), 135 of them in the outer layer; radial spacing between layers 1.33 mm (wire + paper).
- LLF1 glass: 184 mm long, centred in the coil.
