# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""Tests for the turbulence MTF backend and validator."""

import warnings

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


class TestShortExposureCutoff:
    """Fried's short exposure ends at the optics cutoff D/λ."""

    wl: Quantity = 500 * u.nm  # type: ignore[assignment]
    F: Quantity = 5 * u.m  # type: ignore[assignment]
    D: Quantity = 0.5 * u.m  # type: ignore[assignment]
    # Image-plane cutoff D/(λ·F), in cy/mm
    f_cut_mm: float = 200.0

    def _freqs(self, ratio) -> Quantity:
        """Image-plane frequencies at ``ratio`` times the cutoff."""
        return np.asarray(ratio) * self.f_cut_mm * u_cy_count / u.mm  # type: ignore[return-value]

    @pytest.mark.parametrize("d_over_r0", [1.0, 5.0, 10.0])
    @pytest.mark.parametrize("alpha", [1.0, 0.5])
    def test_se_regression_below_cutoff(self, d_over_r0, alpha):
        """Below the cutoff, the values are Fried's formula, as before."""
        r0 = self.D / d_over_r0
        ratio = np.linspace(0.0, 0.99, 100)
        vals = short_exposure_turbulence_mtf(
            self._freqs(ratio), r0, self.wl, self.F, self.D, tilt_correction=alpha
        )
        x = ratio * d_over_r0  # λ·ν/r0, with λ·ν/D = ratio
        expected = np.exp(-3.44 * x ** (5 / 3) * (1 - alpha * ratio ** (1 / 3)))
        np.testing.assert_allclose(vals, expected, rtol=1e-10, atol=0)

    @pytest.mark.parametrize("alpha", [1.0, 0.5])
    def test_se_zero_above_cutoff(self, alpha):
        """Above the cutoff the optics pass nothing: the MTF is 0, for either α."""
        r0 = self.D / 5
        ratio = np.array([1.0001, 1.5, 2.0, 10.0])
        vals = short_exposure_turbulence_mtf(
            self._freqs(ratio), r0, self.wl, self.F, self.D, tilt_correction=alpha
        )
        np.testing.assert_array_equal(vals, 0.0)

    def test_se_zero_above_cutoff_scalar(self):
        val = short_exposure_turbulence_mtf(
            self._freqs(1.5), self.D / 5, self.wl, self.F, self.D
        )
        assert isinstance(val, float)
        assert val == 0.0

    @pytest.mark.parametrize("d_over_r0", [1.0, 5.0, 10.0])
    @pytest.mark.parametrize("alpha", [1.0, 0.5])
    def test_se_never_above_unity(self, d_over_r0, alpha):
        """On a dense grid up to 3 times the cutoff, the MTF stays in [0, 1] and
        raises no warning (before the fix it grew without bound past the cutoff)."""
        freqs = self._freqs(np.linspace(0.0, 3.0, 3001))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            vals = short_exposure_turbulence_mtf(
                freqs,
                self.D / d_over_r0,
                self.wl,
                self.F,
                self.D,
                tilt_correction=alpha,
            )
        assert np.all(vals >= 0.0)
        assert np.all(vals <= 1.0)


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


# ---------------------------------------------------------------------------
# Frequency units
# ---------------------------------------------------------------------------


class TestTurbulenceFrequencyUnits:
    """The backends refuse astropy's u.cy (2π rad) and take plain 1/mm."""

    r0: Quantity = 0.05 * u.m  # type: ignore[assignment]
    wl: Quantity = 550 * u.nm  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]
    D: Quantity = 0.2 * u.m  # type: ignore[assignment]

    def _both(self, freq):
        return (
            long_exposure_turbulence_mtf(freq, self.r0, self.wl, self.F),
            short_exposure_turbulence_mtf(freq, self.r0, self.wl, self.F, self.D),
        )

    def test_astropy_cy_refused(self):
        freq = 30 * u.cy / u.mm
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            long_exposure_turbulence_mtf(freq, self.r0, self.wl, self.F)
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            short_exposure_turbulence_mtf(freq, self.r0, self.wl, self.F, self.D)

    def test_plain_inverse_mm_agrees(self):
        freqs = np.array([5.0, 30.0, 80.0])
        for val_plain, val_cy in zip(
            self._both(freqs / u.mm), self._both(freqs * u_cy_count / u.mm), strict=True
        ):
            np.testing.assert_allclose(val_plain, val_cy, rtol=1e-12)
