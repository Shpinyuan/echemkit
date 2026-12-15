"""Charge, Faradaic efficiency and production rates."""

import numpy as np

from .potential import F


def charge(time_s, current_A) -> float:
    """Charge passed (C), by trapezoidal integration of a current trace."""
    t = np.asarray(time_s, dtype=float)
    i = np.asarray(current_A, dtype=float)
    return float(np.sum((i[1:] + i[:-1]) * np.diff(t)) / 2)


def moles_from_concentration(concentration_mM: float, volume_mL: float) -> float:
    """Amount of product (mol) from a concentration (mM) and volume (mL)."""
    return concentration_mM * 1e-3 * volume_mL * 1e-3


def faradaic_efficiency(n_electrons: float, moles: float, charge_C: float) -> float:
    """FE = n F N / Q, returned as a fraction (multiply by 100 for %).

    n_electrons: electrons transferred per product molecule.
    moles: product formed (mol).
    charge_C: total charge passed (C), sign ignored.
    """
    return n_electrons * F * moles / abs(charge_C)


def partial_current_density(fe: float, total_current_density):
    """Current density going to one product: j_x = FE_x * j_total."""
    return fe * np.asarray(total_current_density, dtype=float)


def production_rate(moles: float, time_h: float, area_cm2: float = 1.0) -> float:
    """Yield rate in mol h-1 cm-2 (pass area_cm2=1 for mol h-1)."""
    return moles / time_h / area_cm2
