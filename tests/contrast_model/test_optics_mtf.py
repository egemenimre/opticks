# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.

import warnings

import numpy as np
import pytest
from astropy.units import Quantity
from astropy.units import isclose as qty_isclose
from scipy.integrate import dblquad

from opticks import u, u_cy_count
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.contrast_model.optics_mtf import (
    FieldAberrationModel,
    aberrated_optical_mtf,
    ideal_optical_mtf,
)
from opticks.imaging_model.aperture import Aperture
from opticks.imaging_model.optics import Optics
from opticks.utils.prysm_utils import OptPathDiff


class TestOpticsMTF:
    ref_wavelength: Quantity = 650 * u.nm
    input_line_freq: Quantity = 30 * u_cy_count / u.mm

    @pytest.fixture(scope="class")
    def optics(self, pushbroom_yaml) -> Optics:
        return Optics.from_yaml_file(pushbroom_yaml("optics.yaml"))

    def test_mtf_ideal_optics(self, optics: Optics):
        """Tests the ideal optics MTF."""
        truth = 0.5196720931409163

        spatial_cutoff_freq = optics.spatial_cutoff_freq(self.ref_wavelength)
        mtf_model = MTF_Model_1D.ideal_optics(spatial_cutoff_freq, self.ref_wavelength)

        assert mtf_model.mtf_value(self.input_line_freq) == pytest.approx(truth, 1e-9)

    def test_mtf_aberrated_optics(self, optics: Optics):
        """Tests the aberrated optics MTF."""
        truth = 0.4816165574868274

        w_rms = 0.05
        spatial_cutoff_freq = optics.spatial_cutoff_freq(self.ref_wavelength)
        mtf_model = MTF_Model_1D.emp_model_aberrated_optics(
            spatial_cutoff_freq, w_rms, self.ref_wavelength
        )

        assert mtf_model.mtf_value(self.input_line_freq) == pytest.approx(truth, 1e-9)


class TestFieldAberrationModel:
    """Tests for the Seidel field-dependent aberration model."""

    ref_wvl: Quantity = 550 * u.nm

    # A representative coefficient set (in waves)
    w040 = 0.05
    w131 = 0.10
    w222 = 0.08
    w220 = 0.06

    @pytest.fixture(scope="class")
    def model_waves(self) -> FieldAberrationModel:
        return FieldAberrationModel.from_waves(
            self.w040, self.w131, self.w222, self.w220, self.ref_wvl
        )

    @pytest.fixture(scope="class")
    def model_quantity(self) -> FieldAberrationModel:
        ref = self.ref_wvl.to(u.nm)
        return FieldAberrationModel.from_quantity(
            self.w040 * ref,
            self.w131 * ref,
            self.w222 * ref,
            self.w220 * ref,
            self.ref_wvl,
        )

    # ---- Dual constructors produce identical state ----

    def test_dual_constructors_match(self, model_waves, model_quantity):
        """from_waves and from_quantity produce identical internal state."""
        assert qty_isclose(model_waves.w040, model_quantity.w040)
        assert qty_isclose(model_waves.w131_edge, model_quantity.w131_edge)
        assert qty_isclose(model_waves.w222_edge, model_quantity.w222_edge)
        assert qty_isclose(model_waves.w220_edge, model_quantity.w220_edge)
        assert qty_isclose(
            model_waves.reference_wavelength, model_quantity.reference_wavelength
        )

    # ---- w_rms behaviour ----

    def test_w_rms_at_zero_is_spherical_only(self, model_waves):
        """At h=0, only spherical aberration contributes."""
        from opticks.contrast_model.optics_mtf import _RMS_COEFF_SPHERICAL

        expected = abs(_RMS_COEFF_SPHERICAL * model_waves.w040)
        result = model_waves.w_rms(0.0)

        assert qty_isclose(result, expected, rtol=1e-12)

    def test_w_rms_at_edge_uses_all_terms(self, model_waves):
        """At h=1, all four terms contribute."""
        from opticks.contrast_model.optics_mtf import (
            _RMS_COEFF_ASTIGMATISM,
            _RMS_COEFF_COMA,
            _RMS_COEFF_FIELD_CURVATURE,
            _RMS_COEFF_SPHERICAL,
        )

        var = (
            (_RMS_COEFF_SPHERICAL * model_waves.w040) ** 2
            + (_RMS_COEFF_COMA * model_waves.w131_edge) ** 2
            + (_RMS_COEFF_ASTIGMATISM * model_waves.w222_edge) ** 2
            + (_RMS_COEFF_FIELD_CURVATURE * model_waves.w220_edge) ** 2
        )
        expected = np.sqrt(var).to(u.nm)
        result = model_waves.w_rms(1.0)

        assert qty_isclose(result, expected, rtol=1e-12)

    def test_w_rms_monotonically_nondecreasing(self, model_waves):
        """w_rms is monotonically non-decreasing with h."""
        h_values = np.linspace(0, 1, 50)
        rms_values = model_waves.w_rms(h_values).value

        diffs = np.diff(rms_values)
        assert np.all(diffs >= -1e-15), "w_rms is not monotonically non-decreasing"

    # ---- w_rms_waves ----

    def test_w_rms_waves_consistent(self, model_waves):
        """w_rms_waves equals w_rms / reference_wavelength."""
        h = 0.7
        expected = (
            (model_waves.w_rms(h) / model_waves.reference_wavelength).decompose().value
        )
        result = model_waves.w_rms_waves(h)

        assert result == pytest.approx(expected, rel=1e-12)

    def test_w_rms_waves_custom_wavelength(self, model_waves):
        """w_rms_waves with explicit wavelength differs from default."""
        h = 0.5
        default = model_waves.w_rms_waves(h)
        custom = model_waves.w_rms_waves(h, wavelength=700 * u.nm)

        # Different wavelengths should give different results
        assert default != pytest.approx(custom, rel=1e-6)

    # ---- to_zernikes ----

    def test_zernikes_on_axis_only_spherical(self, model_waves):
        """At (0, 0), only balanced spherical aberration (ANSI j = 12) is set."""
        z = model_waves.to_zernikes(0.0, 0.0)

        expected = model_waves.w040 / (6 * np.sqrt(5))
        assert qty_isclose(z[12], expected, rtol=1e-12)

        others = np.delete(z.to_value(u.nm), 12)
        assert np.all(others == 0)

    def test_zernikes_azimuth_rotation(self, model_waves):
        """Coma and astigmatism follow the field azimuth, in ANSI order."""
        h = 0.6
        z_x = model_waves.to_zernikes(h, 0.0)
        z_y = model_waves.to_zernikes(0.0, h)
        z_45 = model_waves.to_zernikes(h / np.sqrt(2), h / np.sqrt(2))

        coma = model_waves.w131_edge * h / (6 * np.sqrt(2))
        astig = model_waves.w222_edge * h**2 / (2 * np.sqrt(6))

        # coma: (3, 1) along x, (3, -1) along y
        assert qty_isclose(z_x[8], coma, rtol=1e-12)
        assert qty_isclose(z_x[7], 0 * u.nm, atol=1e-12 * u.nm)
        assert qty_isclose(z_y[7], coma, rtol=1e-12)
        assert qty_isclose(z_y[8], 0 * u.nm, atol=1e-12 * u.nm)

        # astigmatism: (2, 2) with cos 2φ, (2, -2) with sin 2φ
        assert qty_isclose(z_x[5], astig, rtol=1e-12)
        assert qty_isclose(z_y[5], -astig, rtol=1e-12)
        assert qty_isclose(z_45[3], astig, rtol=1e-12)
        assert qty_isclose(z_45[5], 0 * u.nm, atol=1e-12 * u.nm)

    @pytest.mark.parametrize("h_x, h_y", [(0.0, 0.0), (1.0, 0.0), (0.3, -0.7)])
    def test_zernikes_rms_is_w_rms(self, model_waves, h_x, h_y):
        """The coefficients are RMS values, so the vector's RMS is w_rms."""
        z = model_waves.to_zernikes(h_x, h_y)
        rms = np.sqrt(np.sum(z**2))

        assert qty_isclose(rms, model_waves.w_rms(np.hypot(h_x, h_y)), rtol=1e-12)

    @pytest.mark.parametrize("h_x, h_y", [(1.0, 0.0), (0.0, 1.0), (-0.5, 0.6)])
    def test_zernikes_rebuild_seidel_wavefront(self, model_waves, h_x, h_y):
        """from_zernike rebuilds the balanced Seidel wavefront point by point."""
        diameter = 100 * u.mm
        grid = Aperture.circle_aperture(diameter, 64).grid

        z = model_waves.to_zernikes(h_x, h_y)
        opd = Quantity(OptPathDiff.from_zernike(z, diameter, grid).data, u.nm).value

        # the Seidel wavefront, balanced as in w_rms, with piston and tilt removed
        r, t = grid.polar()
        rho = Quantity(r / (diameter / 2), u.dimensionless_unscaled).value
        theta = Quantity(t, u.rad).value
        h, phi = np.hypot(h_x, h_y), np.arctan2(h_y, h_x)
        w040, w131, w222, w220 = (
            w.to_value(u.nm)
            for w in (
                model_waves.w040,
                model_waves.w131_edge,
                model_waves.w222_edge,
                model_waves.w220_edge,
            )
        )
        seidel = (
            w040 * (rho**4 - rho**2 + 1 / 6)
            + w131 * h * (rho**3 - 2 * rho / 3) * np.cos(theta - phi)
            + w222 * h**2 * rho**2 / 2 * np.cos(2 * (theta - phi))
            + w220 * h**2 * (rho**2 - 1 / 2)
        )

        inside = rho <= 1
        np.testing.assert_allclose(opd[inside], seidel[inside], atol=1e-9)

    @pytest.mark.parametrize(
        ("name", "balanced"),
        [
            ("_RMS_COEFF_SPHERICAL", lambda rho, th: rho**4 - rho**2),
            ("_RMS_COEFF_COMA", lambda rho, th: (rho**3 - 2 * rho / 3) * np.cos(th)),
            ("_RMS_COEFF_ASTIGMATISM", lambda rho, th: rho**2 * np.cos(2 * th) / 2),
            ("_RMS_COEFF_FIELD_CURVATURE", lambda rho, th: rho**2),
        ],
    )
    def test_rms_coefficients_by_integration(self, name, balanced):
        """Each RMS coefficient is its balanced form's RMS over the unit disk."""
        from opticks.contrast_model import optics_mtf

        def disk_mean(f):
            # mean over the unit disk, area π
            value = dblquad(
                lambda th, rho: f(rho, th) * rho, 0, 1, 0, 2 * np.pi, epsabs=1e-13
            )[0]
            return value / np.pi

        mean = disk_mean(balanced)
        rms = np.sqrt(disk_mean(lambda rho, th: balanced(rho, th) ** 2) - mean**2)

        assert rms == pytest.approx(getattr(optics_mtf, name), rel=1e-9)

    def test_zernikes_length(self, model_waves):
        """Returned vector has the requested number of terms."""
        z = model_waves.to_zernikes(0.5, 0.3, n_terms=20)
        assert len(z) == 20

    def test_zernikes_too_few_terms(self, model_waves):
        """Fewer than 13 terms cannot hold spherical aberration at ANSI j = 12."""
        with pytest.raises(ValueError, match="at least 13"):
            model_waves.to_zernikes(0.5, 0.3, n_terms=12)

    # ---- Integration: Optics.field_mtf_model_1d ----

    @pytest.fixture(scope="class")
    def optics(self, pushbroom_yaml) -> Optics:
        return Optics.from_yaml_file(pushbroom_yaml("optics.yaml"))

    def test_field_mtf_zero_coeffs_is_ideal(self, optics):
        """With all Seidel coefficients = 0, field MTF equals ideal optics."""
        wvl = 650 * u.nm
        zero_model = FieldAberrationModel.from_waves(0, 0, 0, 0, wvl)

        field_mtf = optics.field_mtf_model_1d(zero_model, h=1.0, wavelength=wvl)
        ideal_mtf = MTF_Model_1D.ideal_optics(optics.spatial_cutoff_freq(wvl), wvl)

        freq = 30 * u_cy_count / u.mm
        assert field_mtf.mtf_value(freq) == pytest.approx(
            ideal_mtf.mtf_value(freq), rel=1e-9
        )

    def test_field_mtf_on_axis_is_spherical_only(self, optics):
        """At h=0, the result should match emp_model with spherical-only w_rms."""
        wvl = 650 * u.nm
        model = FieldAberrationModel.from_waves(
            self.w040, self.w131, self.w222, self.w220, wvl
        )

        field_mtf = optics.field_mtf_model_1d(model, h=0.0, wavelength=wvl)
        w_rms_waves = model.w_rms_waves(0.0, wvl)
        direct_mtf = MTF_Model_1D.emp_model_aberrated_optics(
            optics.spatial_cutoff_freq(wvl), w_rms=w_rms_waves, wavelength=wvl
        )

        freq = 30 * u_cy_count / u.mm
        assert field_mtf.mtf_value(freq) == pytest.approx(
            direct_mtf.mtf_value(freq), rel=1e-12
        )

    def test_field_mtf_monotonically_nonincreasing_in_h(self, optics):
        """MTF at a fixed frequency is monotonically non-increasing in h."""
        wvl = 650 * u.nm
        model = FieldAberrationModel.from_waves(
            self.w040, self.w131, self.w222, self.w220, wvl
        )

        freq = 30 * u_cy_count / u.mm
        h_values = [0.0, 0.5, 1.0]
        mtf_values = [
            optics.field_mtf_model_1d(model, h=h, wavelength=wvl).mtf_value(freq)
            for h in h_values
        ]

        for i in range(len(mtf_values) - 1):
            assert mtf_values[i] >= mtf_values[i + 1] - 1e-15, (
                f"MTF not non-increasing: h={h_values[i]}: {mtf_values[i]}, "
                f"h={h_values[i + 1]}: {mtf_values[i + 1]}"
            )

    # ---- Field-coordinate helpers ----

    def test_normalised_field_from_angle_axis_is_zero(self, optics):
        """A zero-angle field point maps to (0, 0)."""
        h_x, h_y = optics.normalised_field_from_angle(0 * u.deg, 0 * u.deg)
        assert h_x == pytest.approx(0.0, abs=1e-15)
        assert h_y == pytest.approx(0.0, abs=1e-15)

    def test_normalised_field_from_angle_edge_is_unity(self, optics):
        """The half-FoV angle maps to H = 1 along that axis."""
        half_fov = optics.full_optical_fov / 2.0
        h_x, h_y = optics.normalised_field_from_angle(half_fov, 0 * u.deg)
        assert h_x == pytest.approx(1.0, rel=1e-12)
        assert h_y == pytest.approx(0.0, abs=1e-15)

    def test_normalised_field_from_angle_signed(self, optics):
        """Negative angles produce negative normalised coordinates."""
        half_fov = optics.full_optical_fov / 2.0
        h_x, h_y = optics.normalised_field_from_angle(-half_fov / 2, half_fov / 2)
        assert h_x == pytest.approx(-0.5, rel=1e-12)
        assert h_y == pytest.approx(0.5, rel=1e-12)

    def test_normalised_field_from_focal_plane_xy_axis_is_zero(self, optics):
        """The optical-axis intercept maps to (0, 0)."""
        h_x, h_y = optics.normalised_field_from_focal_plane_xy(0 * u.mm, 0 * u.mm)
        assert h_x == pytest.approx(0.0, abs=1e-15)
        assert h_y == pytest.approx(0.0, abs=1e-15)

    def test_normalised_field_from_focal_plane_xy_edge_is_unity(self, optics):
        """The image radius on the focal plane maps to H = 1."""
        r_max = optics.image_diam_on_focal_plane / 2.0
        h_x, h_y = optics.normalised_field_from_focal_plane_xy(r_max, 0 * u.mm)
        assert h_x == pytest.approx(1.0, rel=1e-12)
        assert h_y == pytest.approx(0.0, abs=1e-15)

    def test_normalised_field_from_focal_plane_xy_signed(self, optics):
        """Negative coordinates produce negative normalised values."""
        r_max = optics.image_diam_on_focal_plane / 2.0
        h_x, h_y = optics.normalised_field_from_focal_plane_xy(-r_max / 2, r_max / 2)
        assert h_x == pytest.approx(-0.5, rel=1e-12)
        assert h_y == pytest.approx(0.5, rel=1e-12)


class TestOpticsFrequencyUnits:
    """The ideal and aberrated optics refuse astropy's u.cy (2π rad), in the
    frequency or the cutoff, and take plain 1/mm."""

    cutoff: Quantity = 100 * u_cy_count / u.mm  # type: ignore[assignment]
    freqs = np.array([5.0, 30.0, 80.0])

    @staticmethod
    def _both(freq, cutoff):
        return (
            ideal_optical_mtf(freq, cutoff),
            aberrated_optical_mtf(freq, cutoff, 0.05),
        )

    def test_astropy_cy_refused_in_frequency(self):
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            ideal_optical_mtf(30 * u.cy / u.mm, self.cutoff)
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            aberrated_optical_mtf(30 * u.cy / u.mm, self.cutoff, 0.05)

    def test_astropy_cy_refused_in_cutoff(self):
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            ideal_optical_mtf(30 * u_cy_count / u.mm, 100 * u.cy / u.mm)
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            aberrated_optical_mtf(30 * u_cy_count / u.mm, 100 * u.cy / u.mm, 0.05)

    def test_plain_inverse_mm_agrees(self):
        """Plain 1/mm agrees; the aberrated MTF used to refuse it."""
        for val_plain, val_cy in zip(
            self._both(self.freqs / u.mm, 100 / u.mm),
            self._both(self.freqs * u_cy_count / u.mm, self.cutoff),
            strict=True,
        ):
            np.testing.assert_allclose(val_plain, val_cy, rtol=1e-12)


class TestIdealOpticsCutoff:
    """The ideal MTF is 0 at and above the cutoff, with no NaN or warning, and is
    even in frequency; the aberrated MTF, ideal × ATF, follows."""

    cutoff: Quantity = 100 * u_cy_count / u.mm  # type: ignore[assignment]
    # 0, 0.5, 1, 1.5 and 3 times the cutoff
    freqs = Quantity([0.0, 50.0, 100.0, 150.0, 300.0], u_cy_count / u.mm)
    # 2/π (arccos ν - ν √(1 - ν²)), with 0 at and past ν = 1
    expected = np.array([1.0, 2 / np.pi * (np.pi / 3 - 0.5 * np.sqrt(0.75)), 0, 0, 0])

    def test_ideal_values(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            vals = np.asarray(ideal_optical_mtf(self.freqs, self.cutoff))
        np.testing.assert_allclose(vals, self.expected, rtol=0, atol=1e-15)
        assert vals[1] == pytest.approx(0.391, abs=5e-4)

    def test_ideal_scalar_above_cutoff(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            val = ideal_optical_mtf(1.5 * self.cutoff, self.cutoff)
        assert val == 0.0

    def test_builder_above_cutoff(self):
        mtf_model = MTF_Model_1D.ideal_optics(self.cutoff)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            vals = mtf_model.mtf_value(self.freqs)
        np.testing.assert_allclose(vals, self.expected, rtol=0, atol=1e-15)

    def test_aberrated_zero_above_cutoff(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            vals = np.asarray(aberrated_optical_mtf(self.freqs, self.cutoff, 0.05))
        assert np.all(np.isfinite(vals))
        np.testing.assert_array_equal(vals[2:], 0.0)

    def test_even_in_frequency(self):
        """A negative frequency gives the same value as its magnitude (it gave
        1.61 at -0.5 times the cutoff)."""
        freqs = Quantity([20.0, 50.0, 90.0, 150.0], u_cy_count / u.mm)
        np.testing.assert_allclose(
            ideal_optical_mtf(-freqs, self.cutoff),
            ideal_optical_mtf(freqs, self.cutoff),
            rtol=1e-15,
        )
        np.testing.assert_allclose(
            aberrated_optical_mtf(-freqs, self.cutoff, 0.05),
            aberrated_optical_mtf(freqs, self.cutoff, 0.05),
            rtol=1e-15,
        )


class TestAberrationFactorRange:
    """Shannon's aberration transfer factor warns past 0.18 waves RMS."""

    cutoff = Quantity(100.0, u_cy_count / u.mm)
    freqs = Quantity(np.linspace(0.0, 100.0, 11), u_cy_count / u.mm)

    def test_warns_above_limit(self):
        """0.19 waves warns, and the values are returned as computed."""
        with pytest.warns(UserWarning, match="above 0.18 waves"):
            mtf = np.asarray(aberrated_optical_mtf(self.freqs, self.cutoff, 0.19))

        # at half the cutoff the factor is 1 - (0.19 / 0.18)², below 0
        ideal_half = ideal_optical_mtf(Quantity(50.0, u_cy_count / u.mm), self.cutoff)
        assert mtf[5] == pytest.approx(ideal_half * (1 - (0.19 / 0.18) ** 2), 1e-12)
        assert mtf[5] < 0

    @pytest.mark.parametrize("w_rms", [0.0, 0.05, 0.15, 0.18])
    def test_silent_up_to_limit(self, w_rms):
        """Up to 0.18 waves no warning, and the MTF stays in [0, 1]."""
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            mtf = np.asarray(aberrated_optical_mtf(self.freqs, self.cutoff, w_rms))

        assert np.all((mtf >= 0) & (mtf <= 1))

    def test_array_warns_on_any(self):
        """An array of W_rms warns if any value is above 0.18 waves."""
        freq = Quantity(50.0, u_cy_count / u.mm)
        with pytest.warns(UserWarning, match="W_rms of 0.2 waves"):
            aberrated_optical_mtf(freq, self.cutoff, np.array([0.05, 0.2]))

    def test_builder_warns_on_evaluation(self):
        """The builder stays silent; evaluating its model warns."""
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            model = MTF_Model_1D.emp_model_aberrated_optics(self.cutoff, 0.19)

        with pytest.warns(UserWarning, match="above 0.18 waves"):
            model.mtf_value(self.freqs)
