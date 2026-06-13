# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""Tests for the turbulence MTF backend and validator."""

import numpy as np
import pytest
from astropy.units import Quantity

from opticks import u, u_cy_count
from opticks.contrast_model.atmospheric_model import ExposureType
from opticks.contrast_model.turbulence_mtf import (
    long_exposure_turbulence_mtf,
    short_exposure_turbulence_mtf,
    validate_turbulence_params,
)

# ---------------------------------------------------------------------------
# Backend: long-exposure turbulence MTF
# ---------------------------------------------------------------------------


class TestLongExposureTurbulence:
    r0: Quantity = 0.05 * u.m  # type: ignore[assignment]
    wl: Quantity = 550 * u.nm  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]

    def test_le_turb_at_zero_freq(self):
        """MTF(f=0) == 1 for long-exposure turbulence."""
        val = long_exposure_turbulence_mtf(
            0 * u_cy_count / u.mm, self.r0, self.wl, self.F
        )
        assert val == pytest.approx(1.0, abs=1e-9)

    def test_le_turb_known_value(self):
        """Cross-check against closed-form at f=30 cy/mm."""
        f = 30 * u_cy_count / u.mm
        x = float((self.wl * f * self.F / self.r0).to_value(u_cy_count))  # type: ignore[operator]
        expected = float(np.exp(-3.44 * x ** (5.0 / 3.0)))
        val = long_exposure_turbulence_mtf(f, self.r0, self.wl, self.F)
        assert val == pytest.approx(expected, rel=1e-12)

    def test_le_turb_monotonically_decreasing(self):
        """Long-exposure turbulence MTF is monotonically non-increasing."""
        freqs = np.linspace(0, 60, 61) * u_cy_count / u.mm
        vals = long_exposure_turbulence_mtf(freqs, self.r0, self.wl, self.F)
        diffs = np.diff(vals)
        assert np.all(diffs <= 1e-15)

    def test_le_turb_below_unity(self):
        """Long-exposure turbulence MTF is always <= 1."""
        freqs = np.linspace(0, 100, 201) * u_cy_count / u.mm
        vals = long_exposure_turbulence_mtf(freqs, self.r0, self.wl, self.F)
        assert np.all(vals <= 1.0 + 1e-12)

    def test_le_turb_larger_r0_gives_higher_mtf(self):
        """Larger r0 (better seeing) → higher MTF at fixed frequency."""
        f = 30 * u_cy_count / u.mm
        val_good = long_exposure_turbulence_mtf(f, 0.20 * u.m, self.wl, self.F)
        val_bad = long_exposure_turbulence_mtf(f, 0.02 * u.m, self.wl, self.F)
        assert val_good > val_bad

    def test_le_turb_array_vs_scalar(self):
        """Array and scalar calls produce identical results."""
        f_scalar = 30 * u_cy_count / u.mm
        f_array = np.array([30]) * u_cy_count / u.mm
        val_s = long_exposure_turbulence_mtf(f_scalar, self.r0, self.wl, self.F)
        val_a = long_exposure_turbulence_mtf(f_array, self.r0, self.wl, self.F)
        assert float(val_s) == pytest.approx(float(val_a[0]), rel=1e-12)  # type: ignore[index]

    def test_le_turb_unit_agnostic(self):
        """Same dimensionless product in different units gives same MTF."""
        val_mm = long_exposure_turbulence_mtf(
            30 * u_cy_count / u.mm, 50 * u.mm, self.wl, 1500 * u.mm
        )
        val_m = long_exposure_turbulence_mtf(
            30 * u_cy_count / u.mm, self.r0, self.wl, self.F
        )
        assert val_mm == pytest.approx(val_m, rel=1e-12)


# ---------------------------------------------------------------------------
# Backend: short-exposure turbulence MTF
# ---------------------------------------------------------------------------


class TestShortExposureTurbulence:
    r0: Quantity = 0.05 * u.m  # type: ignore[assignment]
    wl: Quantity = 550 * u.nm  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]
    D: Quantity = 0.3 * u.m  # type: ignore[assignment]

    def test_se_turb_at_zero_freq(self):
        """MTF(f=0) == 1 for short-exposure turbulence."""
        val = short_exposure_turbulence_mtf(
            0 * u_cy_count / u.mm, self.r0, self.wl, self.F, self.D
        )
        assert val == pytest.approx(1.0, abs=1e-9)

    def test_se_turb_known_value_near_field(self):
        """Cross-check against closed-form at f=30 cy/mm, α=1."""
        f = 30 * u_cy_count / u.mm
        x = float((self.wl * f * self.F / self.r0).to_value(u_cy_count))  # type: ignore[operator]
        y = float((self.wl * f * self.F / self.D).to_value(u_cy_count))  # type: ignore[operator]
        expected = float(np.exp(-3.44 * x ** (5.0 / 3.0) * (1.0 - y ** (1.0 / 3.0))))
        val = short_exposure_turbulence_mtf(f, self.r0, self.wl, self.F, self.D)
        assert val == pytest.approx(expected, rel=1e-12)

    def test_se_ge_le_at_nonzero_freq(self):
        """Short-exposure MTF >= long-exposure MTF (tilt removed)."""
        f = 30 * u_cy_count / u.mm
        le = long_exposure_turbulence_mtf(f, self.r0, self.wl, self.F)
        se = short_exposure_turbulence_mtf(f, self.r0, self.wl, self.F, self.D)
        assert se >= le

    def test_se_nonneg(self):
        """Short-exposure turbulence MTF is always >= 0."""
        freqs = np.linspace(0, 100, 201) * u_cy_count / u.mm
        vals = short_exposure_turbulence_mtf(freqs, self.r0, self.wl, self.F, self.D)
        assert np.all(vals >= 0.0)

    def test_se_far_field_alpha_lowers_correction(self):
        """α=0.5 (far-field) gives lower MTF than α=1.0 at mid freq."""
        f = 30 * u_cy_count / u.mm
        near = short_exposure_turbulence_mtf(
            f, self.r0, self.wl, self.F, self.D, tilt_correction=1.0
        )
        far = short_exposure_turbulence_mtf(
            f, self.r0, self.wl, self.F, self.D, tilt_correction=0.5
        )
        assert far <= near


# ---------------------------------------------------------------------------
# Turbulence validator
# ---------------------------------------------------------------------------


class TestTurbulenceValidation:
    def test_validate_le_forbids_aperture(self):
        """LE exposure must not receive aperture_diameter."""
        with pytest.raises(ValueError, match="not used by"):
            validate_turbulence_params(
                ExposureType.LONG,
                aperture_diameter=0.3 * u.m,
                tilt_correction=None,
            )

    def test_validate_se_requires_aperture(self):
        """SE exposure without aperture_diameter raises."""
        with pytest.raises(ValueError, match="aperture_diameter"):
            validate_turbulence_params(
                ExposureType.SHORT,
                aperture_diameter=None,
                tilt_correction=1.0,
            )

    def test_validate_tilt_correction_out_of_range(self):
        with pytest.raises(ValueError, match="tilt_correction"):
            validate_turbulence_params(
                ExposureType.SHORT,
                aperture_diameter=0.3 * u.m,
                tilt_correction=1.5,
            )

    def test_validate_le_no_params_passes(self):
        """LE with no overrides is valid."""
        validate_turbulence_params(ExposureType.LONG, None, None)

    def test_validate_se_with_aperture_passes(self):
        """SE with aperture_diameter and default tilt_correction is valid."""
        validate_turbulence_params(ExposureType.SHORT, 0.3 * u.m, 1.0)
