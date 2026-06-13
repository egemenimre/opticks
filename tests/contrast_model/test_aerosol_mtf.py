# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""Tests for the aerosol MTF backend and validator."""

import numpy as np
import pytest
from astropy.units import Quantity
from numpy.testing import assert_allclose

from opticks import u, u_cy_count
from opticks.contrast_model.aerosol_mtf import (
    aerosol_kopeika_mtf,
    validate_aerosol_params,
)

# ---------------------------------------------------------------------------
# Backend: aerosol Kopeika MTF
# ---------------------------------------------------------------------------


class TestAerosolKopeika:
    tau: float = 0.15
    nu_c: Quantity = 3e4 * u_cy_count / u.rad  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]

    def test_aerosol_at_zero_freq(self):
        """MTF(f=0) == 1 for Kopeika aerosol."""
        val = aerosol_kopeika_mtf(0 * u_cy_count / u.mm, self.tau, self.nu_c, self.F)
        assert val == pytest.approx(1.0, abs=1e-9)

    def test_aerosol_asymptote_above_cutoff(self):
        """For ν ≫ ν_c: MTF → exp(-τ_sc)."""
        f_high = 1e6 * u_cy_count / u.mm
        val = aerosol_kopeika_mtf(f_high, self.tau, self.nu_c, self.F)
        assert val == pytest.approx(np.exp(-self.tau), rel=1e-9)

    def test_aerosol_piecewise_boundary(self):
        """Values just below and above ν_c are consistent."""
        nu_c_val = self.nu_c.to_value(u_cy_count / u.rad)
        F_mm = self.F.to_value(u.mm)
        f_at_cutoff_mm = float(nu_c_val / F_mm)  # type: ignore[operator, arg-type]
        below = aerosol_kopeika_mtf(
            f_at_cutoff_mm * 0.999 * u_cy_count / u.mm, self.tau, self.nu_c, self.F
        )
        above = aerosol_kopeika_mtf(
            f_at_cutoff_mm * 1.001 * u_cy_count / u.mm, self.tau, self.nu_c, self.F
        )
        floor = np.exp(-self.tau)
        assert below == pytest.approx(floor, rel=0.01)
        assert above == pytest.approx(floor, rel=1e-9)

    def test_aerosol_below_unity(self):
        """Kopeika aerosol MTF is always in [0, 1]."""
        freqs = np.linspace(0, 100, 201) * u_cy_count / u.mm
        vals = aerosol_kopeika_mtf(freqs, self.tau, self.nu_c, self.F)
        assert np.all(vals <= 1.0 + 1e-12)
        assert np.all(vals >= 0.0)

    def test_aerosol_higher_tau_lower_mtf(self):
        """Higher τ_sc → lower MTF at fixed mid-frequency."""
        f = 10 * u_cy_count / u.mm
        low = aerosol_kopeika_mtf(f, 0.05, self.nu_c, self.F)
        high = aerosol_kopeika_mtf(f, 1.0, self.nu_c, self.F)
        assert high < low

    def test_aerosol_zero_tau(self):
        """With τ_sc = 0, MTF = 1 everywhere."""
        freqs = np.linspace(0, 100, 201) * u_cy_count / u.mm
        vals = aerosol_kopeika_mtf(freqs, 0.0, self.nu_c, self.F)
        assert_allclose(vals, 1.0, atol=1e-9)


# ---------------------------------------------------------------------------
# Aerosol validator
# ---------------------------------------------------------------------------


class TestAerosolValidation:
    def test_validate_aerosol_negative_tau_raises(self):
        with pytest.raises(ValueError, match="scattering_optical_thickness"):
            validate_aerosol_params(-0.1, 3e4 * u_cy_count / u.rad)

    def test_validate_aerosol_zero_cutoff_raises(self):
        with pytest.raises(ValueError, match="cutoff_freq"):
            validate_aerosol_params(0.1, 0 * u_cy_count / u.rad)
