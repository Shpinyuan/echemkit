"""Reference-electrode conversion and iR compensation."""

import math

import numpy as np

F = 96485.33212        # C mol-1
R_GAS = 8.314462618    # J mol-1 K-1

# Nominal potentials vs SHE at 25 degC (V). Real electrodes drift by several mV:
# calibrate yours against a reversible hydrogen electrode and pass the measured
# offset instead when accuracy matters.
REFERENCES = {
    "SHE": 0.000,
    "Ag/AgCl (sat. KCl)": 0.197,
    "Ag/AgCl (3.5 M KCl)": 0.205,
    "Ag/AgCl (3 M KCl)": 0.210,
    "SCE (sat. KCl)": 0.241,
    "Hg/HgO (1 M KOH)": 0.098,
    "Hg/Hg2SO4 (sat. K2SO4)": 0.640,
}


def nernst_slope(temperature_K: float = 298.15) -> float:
    """ln(10) RT/F in V per pH unit (0.05916 V at 25 degC)."""
    return math.log(10) * R_GAS * temperature_K / F


def _offset(reference) -> float:
    if isinstance(reference, str):
        try:
            return REFERENCES[reference]
        except KeyError:
            raise KeyError(f"Unknown reference {reference!r}; choose from "
                           f"{list(REFERENCES)} or pass a number (V vs SHE).") from None
    return float(reference)


def to_rhe(E, reference, pH: float, temperature_K: float = 298.15):
    """Convert potentials measured vs ``reference`` to the RHE scale.

    E_RHE = E_ref + E_ref(vs SHE) + ln(10) RT/F * pH

    reference: a key of :data:`REFERENCES` or a number, the reference
    potential vs SHE in volts.
    """
    return np.asarray(E, dtype=float) + _offset(reference) + nernst_slope(temperature_K) * pH


def from_rhe(E_rhe, reference, pH: float, temperature_K: float = 298.15):
    """Inverse of :func:`to_rhe`: potentials to apply vs ``reference``."""
    return np.asarray(E_rhe, dtype=float) - _offset(reference) - nernst_slope(temperature_K) * pH


def ir_correct(E, current_A, resistance_ohm: float, fraction: float = 1.0):
    """Remove the ohmic drop: E_corr = E - fraction * i * R.

    current_A: signed current (anodic positive), in amperes.
    fraction: share of R to compensate, e.g. 0.85 for 85 % compensation.
    """
    return (np.asarray(E, dtype=float)
            - fraction * np.asarray(current_A, dtype=float) * resistance_ohm)
