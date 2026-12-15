# echemkit

[![tests](https://github.com/Shpinyuan/echemkit/actions/workflows/tests.yml/badge.svg)](https://github.com/Shpinyuan/echemkit/actions/workflows/tests.yml)

Small, tested Python helpers for the calculations every electrocatalysis paper repeats:
reference-electrode conversion to RHE, iR compensation, Faradaic efficiency, Tafel
slopes and double-layer capacitance / ECSA.

These are usually redone by hand in spreadsheets, where a wrong sign, a missing
factor of 1000 or a stale reference offset is easy to miss. echemkit keeps each formula in
one documented function with explicit units and a test that checks it against a
hand-calculated value.

## Install

```powershell
pip install git+https://github.com/Shpinyuan/echemkit
```

Only depends on NumPy. Python 3.10+.

## Usage

```python
import numpy as np
import echemkit as ek

# Potential scale: Ag/AgCl (sat. KCl) in 1 M KOH (pH 14) -> RHE, with 85 % iR compensation
E = ek.ir_correct(E_meas, current_A, resistance_ohm=4.2, fraction=0.85)
E_rhe = ek.to_rhe(E, "Ag/AgCl (sat. KCl)", pH=14)
E_rhe = ek.to_rhe(E, 0.203, pH=14)          # or your own calibrated offset (V vs SHE)

# Faradaic efficiency from a chronoamperometry run and a product concentration
Q = ek.charge(t_s, i_A)                                 # C
mol = ek.moles_from_concentration(4.8, volume_mL=30)    # 4.8 mM in 30 mL
fe = ek.faradaic_efficiency(n_electrons=2, moles=mol, charge_C=Q)

# Tafel slope from the linear region, with exchange current density
res = ek.tafel_fit(E_rhe, j_mA_cm2, j_range=(0.1, 5), E_eq=1.23)
print(res.slope_mV_dec, res.exchange_current, res.r2)

# Double-layer capacitance and ECSA from CVs at several scan rates
cdl = ek.double_layer_capacitance(scan_rates_V_s, j_anodic, j_cathodic,
                                  specific_capacitance=0.040, geometric_area=1.0)
print(cdl.cdl, "mF cm-2;", cdl.roughness, "x roughness")
```

## Formulas and units

| Function | Formula | Units |
|---|---|---|
| `to_rhe` | E_RHE = E + E_ref(SHE) + (ln10·RT/F)·pH | V; T in K (default 298.15) |
| `ir_correct` | E_corr = E − f·i·R | V, A, Ω; anodic current positive |
| `charge` | Q = ∫ i dt (trapezoidal) | C from s and A |
| `faradaic_efficiency` | FE = n·F·N / \|Q\| | fraction; N in mol |
| `tafel_fit` | E (or η) = a + b·log10\|j\|; j0 = 10^(−a/b) | b in mV dec⁻¹; j0 in the unit of j |
| `double_layer_capacitance` | Cdl = d[(j_a − j_c)/2] / dv; RF = Cdl / Cs | mA cm⁻² and V s⁻¹ → mF cm⁻² |

Built-in reference potentials (V vs SHE, 25 °C) are nominal values. Reference electrodes
drift, so calibrate against a reversible hydrogen electrode and pass the measured
offset as a number when accuracy matters.

| Reference | V vs SHE |
|---|---|
| Ag/AgCl (sat. KCl) | 0.197 |
| Ag/AgCl (3.5 M KCl) | 0.205 |
| Ag/AgCl (3 M KCl) | 0.210 |
| SCE (sat. KCl) | 0.241 |
| Hg/HgO (1 M KOH) | 0.098 |
| Hg/Hg2SO4 (sat. K2SO4) | 0.640 |

## Development

```powershell
pip install -e .[test]
pytest
```

## License

MIT
