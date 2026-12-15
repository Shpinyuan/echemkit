"""echemkit: small, tested helpers for routine electrochemistry data analysis."""

from .potential import F, REFERENCES, nernst_slope, to_rhe, from_rhe, ir_correct
from .faradaic import (charge, moles_from_concentration, faradaic_efficiency,
                       partial_current_density, production_rate)
from .analysis import tafel_fit, TafelResult, double_layer_capacitance, CdlResult

__version__ = "0.1.0"

__all__ = [
    "F", "REFERENCES", "nernst_slope", "to_rhe", "from_rhe", "ir_correct",
    "charge", "moles_from_concentration", "faradaic_efficiency",
    "partial_current_density", "production_rate",
    "tafel_fit", "TafelResult", "double_layer_capacitance", "CdlResult",
]
