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
    aerosol_mtf_from_model,
    validate_aerosol_params,
)
from opticks.contrast_model.atmospheric_model import (
    AtmosphericConditions,
    AtmosphericGeometryPreset,
    AtmosphericModel,
)
from opticks.contrast_model.mtf import MTF_Model_1D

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

    def test_validate_aerosol_nan_tau_raises(self):
        with pytest.raises(ValueError, match="scattering_optical_thickness"):
            validate_aerosol_params(float("nan"), 3e4 * u_cy_count / u.rad)

    def test_validate_aerosol_accepts_zero_tau(self):
        validate_aerosol_params(0.0, 3e4 * u_cy_count / u.rad)


class TestAerosolValidationRoutes:
    """Every route to the aerosol MTF checks its parameters."""

    nu_c: Quantity = 3e4 * u_cy_count / u.rad  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]
    f: Quantity = 10 * u_cy_count / u.mm  # type: ignore[assignment]

    def test_backend_negative_tau_raises(self):
        with pytest.raises(ValueError, match="scattering_optical_thickness"):
            aerosol_kopeika_mtf(self.f, -0.1, self.nu_c, self.F)

    def test_backend_zero_cutoff_raises(self):
        with pytest.raises(ValueError, match="cutoff_freq"):
            aerosol_kopeika_mtf(self.f, 0.1, 0 * u_cy_count / u.rad, self.F)

    def test_backend_negative_cutoff_raises(self):
        with pytest.raises(ValueError, match="cutoff_freq"):
            aerosol_kopeika_mtf(self.f, 0.1, -3e4 * u_cy_count / u.rad, self.F)

    def test_mtf_model_raises_on_construction(self):
        """The wrapper raises when built, before any frequency is evaluated."""
        with pytest.raises(ValueError, match="scattering_optical_thickness"):
            MTF_Model_1D.aerosol_kopeika(-0.1, self.nu_c, self.F)
        with pytest.raises(ValueError, match="cutoff_freq"):
            MTF_Model_1D.aerosol_kopeika(0.1, 0 * u_cy_count / u.rad, self.F)

    def test_from_model_negative_tau_raises(self):
        model = AtmosphericModel(
            cn2_ground=1.7e-14 * u.m ** (-2 / 3),
            hv_wind=21 * u.m / u.s,
            tau_sc_at_550nm=-0.15,
            nu_c=self.nu_c,
        )
        geometry = AtmosphericGeometryPreset.DRONE_LONG_RANGE.geometry
        with pytest.raises(ValueError, match="scattering_optical_thickness"):
            aerosol_mtf_from_model(model, geometry, 550 * u.nm, self.F)

    def test_from_model_zero_cutoff_raises(self):
        model = AtmosphericModel(
            cn2_ground=1.7e-14 * u.m ** (-2 / 3),
            hv_wind=21 * u.m / u.s,
            tau_sc_at_550nm=0.15,
            nu_c=0 * u_cy_count / u.rad,
        )
        geometry = AtmosphericGeometryPreset.DRONE_LONG_RANGE.geometry
        with pytest.raises(ValueError, match="cutoff_freq"):
            aerosol_mtf_from_model(model, geometry, 550 * u.nm, self.F)

    def test_presets_pass_validation(self):
        """Every conditions preset still builds an aerosol MTF."""
        geometry = AtmosphericGeometryPreset.DRONE_LONG_RANGE.geometry
        for cond in AtmosphericConditions:
            mtf = aerosol_mtf_from_model(cond.model, geometry, 550 * u.nm, self.F)
            assert mtf.mtf_value(self.f) == pytest.approx(
                aerosol_kopeika_mtf(
                    self.f,
                    cond.model.tau_sc(geometry, 550 * u.nm),
                    cond.model.nu_c,
                    self.F,
                ),
                rel=1e-12,
            )


class TestAerosolLowCutoff:
    """A low ``ν_c`` gives the flat ``exp(-τ_sc)`` of the radiative-transfer view."""

    def test_low_cutoff_is_flat_across_image_frequencies(self):
        tau = 0.3
        freqs = np.linspace(1, 100, 100) * u_cy_count / u.mm
        vals = aerosol_kopeika_mtf(freqs, tau, 100 * u_cy_count / u.rad, 1.5 * u.m)
        assert_allclose(vals, np.exp(-tau), rtol=1e-12)


class TestAerosolFrequencyUnits:
    """The frequency and the cutoff refuse astropy's u.cy (2π rad), and plain 1/mm
    and 1/rad stay accepted."""

    tau = 0.3
    nu_c: Quantity = 3e4 * u_cy_count / u.rad  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]
    freqs = np.array([5.0, 15.0, 30.0])

    def test_astropy_cy_refused_in_frequency(self):
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            aerosol_kopeika_mtf(30 * u.cy / u.mm, self.tau, self.nu_c, self.F)

    def test_astropy_cy_refused_in_cutoff(self):
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            aerosol_kopeika_mtf(
                30 * u_cy_count / u.mm, self.tau, 3e4 * u.cy / u.rad, self.F
            )

    def test_plain_inverse_units_agree(self):
        assert_allclose(
            aerosol_kopeika_mtf(self.freqs / u.mm, self.tau, 3e4 / u.rad, self.F),
            aerosol_kopeika_mtf(
                self.freqs * u_cy_count / u.mm, self.tau, self.nu_c, self.F
            ),
            rtol=1e-12,
        )

    def test_model_route_refuses_astropy_cy_cutoff(self):
        model = AtmosphericModel(
            cn2_ground=1.7e-14 * u.m ** (-2 / 3),
            hv_wind=21 * u.m / u.s,
            tau_sc_at_550nm=0.15,
            nu_c=3e4 * u.cy / u.rad,
        )
        geometry = AtmosphericGeometryPreset.DRONE_LONG_RANGE.geometry
        mtf_model = aerosol_mtf_from_model(model, geometry, 550 * u.nm, self.F)
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            mtf_model.mtf_value(30 * u_cy_count / u.mm)
