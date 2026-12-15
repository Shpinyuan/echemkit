"""Tafel analysis and double-layer capacitance / ECSA."""

from dataclasses import dataclass

import numpy as np


def _linear_fit(x, y):
    slope, intercept = np.polyfit(x, y, 1)
    resid = y - (slope * x + intercept)
    ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1 - np.sum(resid ** 2) / ss_tot if ss_tot > 0 else 1.0
    return float(slope), float(intercept), float(r2)


@dataclass
class TafelResult:
    slope_mV_dec: float       # Tafel slope b, mV per decade
    intercept_V: float        # potential (or overpotential) at |j| = 1
    r2: float
    exchange_current: float | None  # j0, same units as j; only if E_eq given
    n_points: int


def tafel_fit(E_V, j, j_range=None, E_eq: float | None = None) -> TafelResult:
    """Fit E = a + b log10|j| over the Tafel region.

    E_V: potentials (V), ideally iR-corrected.
    j: current or current density (any unit; j0 comes back in the same unit).
    j_range: (j_min, j_max) on |j| to restrict the fit to the linear region.
    E_eq: equilibrium potential (V). If given, the fit uses the overpotential
        eta = E - E_eq and the exchange current j0 = 10**(-a/b) is returned.
    """
    E = np.asarray(E_V, dtype=float)
    aj = np.abs(np.asarray(j, dtype=float))
    mask = aj > 0
    if j_range is not None:
        lo, hi = sorted(j_range)
        mask &= (aj >= lo) & (aj <= hi)
    if mask.sum() < 3:
        raise ValueError("Need at least 3 points with non-zero current in the fit window.")
    y = E[mask] - (E_eq if E_eq is not None else 0.0)
    b, a, r2 = _linear_fit(np.log10(aj[mask]), y)
    j0 = 10 ** (-a / b) if E_eq is not None and b != 0 else None
    return TafelResult(abs(b) * 1000, a, r2, j0, int(mask.sum()))


@dataclass
class CdlResult:
    cdl: float          # capacitance per area, units of j / (V s-1); mA cm-2 -> mF cm-2
    r2: float
    roughness: float    # Cdl / Cs (electrochemical surface area per geometric area)
    ecsa: float         # roughness * geometric area


def double_layer_capacitance(scan_rates_V_s, j_anodic, j_cathodic=None,
                             specific_capacitance: float = 0.040,
                             geometric_area: float = 1.0) -> CdlResult:
    """Cdl from non-Faradaic CVs at several scan rates.

    With both branches: Cdl = slope of (j_a - j_c)/2 vs scan rate.
    With only j_anodic: Cdl = slope of j_a vs scan rate.

    Units: j in mA cm-2 and scan rate in V s-1 give Cdl in mF cm-2.
    specific_capacitance: Cs of a flat surface in the same units as Cdl
        (0.040 mF cm-2 is a common choice; use the value for your system).
    """
    v = np.asarray(scan_rates_V_s, dtype=float)
    ja = np.asarray(j_anodic, dtype=float)
    y = ja if j_cathodic is None else (ja - np.asarray(j_cathodic, dtype=float)) / 2
    slope, _, r2 = _linear_fit(v, y)
    rf = slope / specific_capacitance
    return CdlResult(slope, r2, rf, rf * geometric_area)
