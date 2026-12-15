import numpy as np
import pytest

import echemkit as ek


def test_nernst_slope_25C():
    assert ek.nernst_slope() == pytest.approx(0.059159, abs=1e-6)


def test_to_rhe_named_reference():
    # 0 V vs Ag/AgCl (sat. KCl) at pH 14 -> 0.197 + 14 * 0.059159
    assert ek.to_rhe(0.0, "Ag/AgCl (sat. KCl)", pH=14) == pytest.approx(1.025236, abs=1e-5)


def test_to_rhe_numeric_offset_and_roundtrip():
    E = np.array([-0.5, 0.0, 0.6])
    rhe = ek.to_rhe(E, 0.1, pH=7)
    assert np.allclose(ek.from_rhe(rhe, 0.1, pH=7), E)


def test_unknown_reference():
    with pytest.raises(KeyError):
        ek.to_rhe(0.0, "Ag wire", pH=7)


def test_ir_correct():
    assert ek.ir_correct(1.5, 0.01, 5.0) == pytest.approx(1.45)
    assert ek.ir_correct(1.5, 0.01, 5.0, fraction=0.85) == pytest.approx(1.4575)


def test_charge_constant_current():
    t = np.linspace(0, 100, 11)
    assert ek.charge(t, np.full_like(t, 0.01)) == pytest.approx(1.0)


def test_faradaic_efficiency_unity():
    mol = 10e-6
    q = 2 * ek.F * mol
    assert ek.faradaic_efficiency(2, mol, q) == pytest.approx(1.0)
    assert ek.faradaic_efficiency(2, mol, -q) == pytest.approx(1.0)


def test_moles_and_rate():
    mol = ek.moles_from_concentration(5.0, 20.0)  # 5 mM in 20 mL
    assert mol == pytest.approx(1e-4)
    assert ek.production_rate(mol, 2.0, 0.5) == pytest.approx(1e-4)


def test_partial_current_density():
    assert np.allclose(ek.partial_current_density(0.8, [10, 20]), [8, 16])


def test_tafel_fit_recovers_slope_and_j0():
    j = np.logspace(-3, 1, 40)               # mA cm-2
    eta = 0.3 + 0.060 * np.log10(j)          # b = 60 mV/dec, a = 0.3 V
    res = ek.tafel_fit(eta + 1.23, j, E_eq=1.23)
    assert res.slope_mV_dec == pytest.approx(60.0)
    assert res.exchange_current == pytest.approx(1e-5, rel=1e-6)
    assert res.r2 == pytest.approx(1.0)


def test_tafel_fit_window():
    j = np.logspace(-3, 1, 41)
    E = np.where(j < 1, 0.3 + 0.06 * np.log10(j), 0.3 + 0.12 * np.log10(j))
    assert ek.tafel_fit(E, j, j_range=(1e-3, 0.5)).slope_mV_dec == pytest.approx(60.0)


def test_tafel_needs_points():
    with pytest.raises(ValueError):
        ek.tafel_fit([0.1, 0.2], [1, 2])


def test_double_layer_capacitance():
    v = np.array([0.02, 0.04, 0.06, 0.08, 0.10])   # V s-1
    cdl = 2.0                                       # mF cm-2
    ja, jc = cdl * v, -cdl * v                      # mA cm-2
    res = ek.double_layer_capacitance(v, ja, jc, specific_capacitance=0.04,
                                      geometric_area=0.5)
    assert res.cdl == pytest.approx(2.0)
    assert res.roughness == pytest.approx(50.0)
    assert res.ecsa == pytest.approx(25.0)
