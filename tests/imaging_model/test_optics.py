# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.

import warnings
from pathlib import Path

import numpy as np
import pytest
from astropy.units import Quantity
from prysm import _richdata, coordinates, geometry, polynomials, propagation
from prysm.coordinates import cart_to_polar, make_xy_grid
from prysm.fttools import pad2d
from prysm.geometry import circle
from prysm.propagation import focus

from opticks import u, u_cy_count
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.imaging_model.optics import Aperture, Optics
from opticks.utils.prysm_utils import OptPathDiff
from tests import process_paths


class TestOptics:
    @pytest.fixture(scope="class")
    def optics(self) -> Optics:

        file_directory = Path("sat_pushbroom_data")
        alt_file_directory = Path("tests", "imaging_model", "sat_pushbroom_data")
        file_path = Path("optics.yaml")

        # different test environments work with different paths
        file_path = process_paths(file_path, file_directory, alt_file_directory)

        return Optics.from_yaml_file(file_path)

    def test_fov(self, optics):
        """Tests the full optical FoV."""

        truth = 1.7757828128191897 * u.deg
        fov = optics.full_optical_fov

        np.testing.assert_allclose(fov, truth, atol=0.001 * u.mdeg)

    def test_spatial_cutoff(self, optics):
        """Tests the spatial cutoff frequency."""

        # set up
        ref_wavelength = 640 * u.nm

        truth = 78.70011623401781 * u_cy_count / u.mm

        # computation
        cutoff_freq = optics.spatial_cutoff_freq(ref_wavelength)

        # verification
        np.testing.assert_allclose(cutoff_freq, truth, atol=0.00001 * u_cy_count / u.mm)

    def test_circle_aperture(self, optics):
        """Tests the circle aperture."""
        diameter = optics.aperture_diameter.to_value(u.mm)

        samples = 256

        # prysm definition
        xi, eta = make_xy_grid(samples, diameter=diameter)
        r, t = cart_to_polar(xi, eta)

        aperture_prysm = circle(diameter / 2, r)

        # computation
        aperture = Aperture.circle_aperture(
            optics.aperture_diameter, samples, with_units=True
        )

        # verification
        np.testing.assert_array_equal(aperture.data, aperture_prysm, strict=True)

    def test_circle_aperture_with_obscuration(self, optics):
        """Tests the circle aperture."""
        diameter = optics.aperture_diameter.to_value(u.mm)

        samples = 256
        obscuration_ratio = 0.3

        # prysm definition
        xi, eta = make_xy_grid(samples, diameter=diameter)
        r, t = cart_to_polar(xi, eta)

        pm_od = circle(diameter / 2, r)
        pm_id = circle(diameter / 2 * obscuration_ratio, r)
        aperture_prysm = pm_od ^ pm_id  # or pm_od & ~pm_id

        # computation
        aperture = Aperture.circle_aperture_with_obscuration(
            optics.aperture_diameter, obscuration_ratio, samples, with_units=True
        )

        # verification
        np.testing.assert_array_equal(aperture.data, aperture_prysm, strict=True)

    def test_aperture_scaling(self):
        """Replicate the 'Radiometrically Correct Modeling' example
        in prysm."""

        # prysm definition
        x, y = make_xy_grid(256, diameter=2)
        r, t = cart_to_polar(x, y)
        aperture = circle(1, r)
        inc_psf = abs(focus(aperture, Q=2)) ** 2

        # unity sum
        aperture2 = aperture / np.sqrt(aperture.sum())
        inc_psf_norm_sum = abs(focus(aperture2, Q=2)) ** 2

        # unity peak
        aperture3 = pad2d(aperture, Q=2)
        aperture3 = aperture3 * (2 * np.sqrt(aperture.size) / aperture.sum())
        inc_psf_norm_peak = abs(focus(aperture3, Q=1)) ** 2
        _ = inc_psf_norm_peak.sum(), inc_psf_norm_peak.max()

        # computation
        yaml_text = """
        name: PTest
        focal_length: 2000 mm
        aperture_diameter: 500 mm
        image_diam_on_focal_plane: 50 mm   # not used"""

        optics = Optics.from_yaml_text(yaml_text)

        pup_samples = 256

        aperture = Aperture.circle_aperture(optics.aperture_diameter, pup_samples)

        optics.set_aperture_model(aperture)

        ref_wvl = 500 * u.nm

        optics.add_mono_pupil_function("test", ref_wvl)

        Q = 2
        psf_dx: Quantity = ref_wvl.to(u.um) * optics.f_number / Q  # type: ignore[operator]

        psf_samples = pup_samples * Q
        psf = optics.compute_psf("test", psf_dx, psf_samples=psf_samples)

        # unity sum
        optics_psf_unity_sum = Optics.from_yaml_text(yaml_text)

        aperture_unity_sum = aperture.scale_for_norm_sum_psf()
        optics_psf_unity_sum.set_aperture_model(aperture_unity_sum)

        optics_psf_unity_sum.add_mono_pupil_function("test", ref_wvl)

        psf_unity_sum = optics_psf_unity_sum.compute_psf(
            "test", psf_dx, psf_samples=psf_samples
        )

        # unity peak
        optics_psf_unity_peak = Optics.from_yaml_text(yaml_text)

        Q_pad = 1
        aperture_unity_peak = aperture.scale_for_norm_peak_psf(Q, Q_pad)
        optics_psf_unity_peak.set_aperture_model(aperture_unity_peak)

        optics_psf_unity_peak.add_mono_pupil_function("test", ref_wvl)

        psf_unity_peak = optics_psf_unity_peak.compute_psf(
            "test", psf_dx, psf_samples=psf_samples
        )

        # # verification
        assert psf.data is not None
        assert psf_unity_sum.data is not None
        assert psf_unity_peak.data is not None
        np.testing.assert_allclose(
            [psf.data.sum(), psf.data.max()], [inc_psf.sum(), inc_psf.max()], rtol=1e-9
        )
        np.testing.assert_allclose(
            [psf_unity_sum.data.sum(), psf_unity_sum.data.max()],
            [inc_psf_norm_sum.sum(), inc_psf_norm_sum.max()],
            rtol=1e-9,
        )
        np.testing.assert_allclose(
            [psf_unity_peak.data.sum(), psf_unity_peak.data.max()],
            [inc_psf_norm_peak.sum(), inc_psf_norm_peak.max()],
            rtol=1e-9,
        )

    def test_psf(self):
        """Replicate the 'polychromatic propagation'
        example in prysm docs (but with fixed sampling)."""

        # prysm
        # ------
        # prysm set up
        ap_samples = 256
        res = 512  # psf_samples
        fno = 4  # F number
        efl = 150  # effective focal length
        epd = efl / fno  # aperture diameter
        r_aper = epd / 2  # aperture radius
        wvl0 = 0.550  # wavelength in microns

        # sample size in microns
        res_el = wvl0 * fno * 1.22 / 4  # 4 pixels per airy radius

        xi, eta = coordinates.make_xy_grid(ap_samples, diameter=epd)  # type: ignore[arg-type]
        r, t = coordinates.cart_to_polar(xi, eta)
        dx = xi[0, 1] - xi[0, 0]

        r_aber = r / r_aper

        coef = wvl0 * 1e3 * 15  # 15 waves of defocus
        phs = polynomials.hopkins(0, 2, 0, r_aber, t, 1) * coef

        amp = geometry.circle(r_aper, r)

        # monochromatic psf
        wf = propagation.Wavefront.from_amp_and_phase(amp, phs, wvl0, dx)
        mdft = wf.prepare_executor(efl, res_el, res)
        psf_mono_prysm = wf.focus_dft(mdft).intensity

        # polychromatic psf
        halfbw = 0.2
        wvls = np.linspace(
            wvl0 * (1 - halfbw), wvl0 * (1 + halfbw), 11
        )  # 11 discrete wavelengths
        spectral_weights = np.ones_like(wvls)

        components = []
        for wvl in wvls:
            wf = propagation.Wavefront.from_amp_and_phase(amp, phs, wvl, dx)
            mdft = wf.prepare_executor(efl, res_el, res)
            focused = wf.focus_dft(mdft)  # 512 samples in the output domain
            components.append(
                focused.intensity.data
            )  # sum of intensities, wvls are incoherent to each other

        # psf is just an array
        psf_poly_prysm = polynomials.sum_of_2d_modes(
            np.asarray(components), spectral_weights
        )
        # until we enrich it
        psf_poly_prysm = _richdata.RichData(psf_poly_prysm, res_el, wvl0)

        # opticks
        # -------
        # opticks set up
        yaml_text = """
        name: Prysm Test data
        focal_length: 150 mm
        aperture_diameter: 37.5 mm
        image_diam_on_focal_plane: 10 mm # unknown"""

        optics = Optics.from_yaml_text(yaml_text)

        aperture = Aperture.circle_aperture(
            optics.aperture_diameter, ap_samples, with_units=True
        )
        optics.set_aperture_model(aperture)

        # compute opd
        opd = OptPathDiff(phs * u.nm)

        # generate and add the Wavefront or Pupil function (mono)
        optics.add_mono_pupil_function("mono", wvl0 * u.um, opd)

        # compute monochromatic PSF
        psf_mono = optics.compute_psf("mono", res_el * u.um, res, with_units=True)

        # polychromatic psf
        optics.add_poly_pupil_function(
            "poly",
            Quantity([wvl * u.um for wvl in wvls]),
            [opd] * len(wvls),
        )

        # compute polychromatic PSF
        psf_poly = optics.compute_psf("poly", res_el * u.um, res, with_units=True)

        # verification
        assert psf_mono.data is not None and psf_mono_prysm.data is not None
        assert psf_poly.data is not None and psf_poly_prysm.data is not None
        np.testing.assert_allclose(psf_mono.data, psf_mono_prysm.data, rtol=1e-10)
        np.testing.assert_allclose(psf_mono.dx, psf_mono_prysm.dx * u.um, rtol=1e-10)
        np.testing.assert_allclose(psf_poly.data, psf_poly_prysm.data, rtol=1e-10)
        np.testing.assert_allclose(psf_poly.dx, psf_poly_prysm.dx * u.um, rtol=1e-10)

    def test_to_MTF_Model_1D(self):
        """Test to_MTF_Model_1D on PupilFunction and Optics."""

        # set up optics with aperture and pupil function
        yaml_text = """
        name: MTF 1D Test
        focal_length: 150 mm
        aperture_diameter: 37.5 mm
        image_diam_on_focal_plane: 10 mm"""

        optics = Optics.from_yaml_text(yaml_text)
        aperture = Aperture.circle_aperture(
            optics.aperture_diameter, 128, with_units=True
        )
        optics.set_aperture_model(aperture)
        optics.add_mono_pupil_function("mono", 0.55 * u.um, None)

        # should raise before PSF is computed
        with pytest.raises(ValueError):
            optics.pupil_functs["mono"].to_MTF_Model_1D("x")

        # compute PSF; 1 µm keeps the grid within λF#/2 = 1.1 µm and its 256 µm field
        # of view within the PSF plane's period, 128 λF# = 281.6 µm
        optics.compute_psf("mono", 1.0 * u.um, 256, with_units=True)

        # PupilFunction.to_MTF_Model_1D
        mtf_1d = optics.pupil_functs["mono"].to_MTF_Model_1D("x")
        assert isinstance(mtf_1d, MTF_Model_1D)

        # Optics.to_MTF_Model_1D
        mtf_1d_optics = optics.to_MTF_Model_1D("mono", "x")
        assert isinstance(mtf_1d_optics, MTF_Model_1D)

        # both should produce the same MTF values
        test_freq = np.linspace(0, 50, 10) * u_cy_count / u.mm
        np.testing.assert_array_equal(
            mtf_1d.mtf_value(test_freq), mtf_1d_optics.mtf_value(test_freq)
        )


class TestPSFSamplingGuard:
    """compute_psf warns when the PSF grid aliases."""

    # Pléiades-like optics, F/19.85: λF# is 12.9 µm at 650 nm
    yaml_text = """
    name: PSF sampling guard
    focal_length: 12905 mm
    aperture_diameter: 650 mm
    image_diam_on_focal_plane: 400 mm"""

    wvl = Quantity(0.65, u.um)

    def _optics(self, aperture_samples: int, wvls: Quantity | None = None) -> Optics:
        optics = Optics.from_yaml_text(self.yaml_text)
        optics.set_aperture_model(
            Aperture.circle_aperture(optics.aperture_diameter, aperture_samples)
        )
        if wvls is None:
            optics.add_mono_pupil_function("p", self.wvl)
        else:
            optics.add_poly_pupil_function("p", wvls, [None] * len(wvls))
        return optics

    def _psf_dx(
        self, optics: Optics, q: float, wvl: Quantity | None = None
    ) -> Quantity:
        """PSF sample distance λF#/Q."""
        wvl_psf: Quantity = self.wvl if wvl is None else wvl
        return Quantity(wvl_psf * optics.f_number / q, u.um)

    @pytest.mark.parametrize("aperture_samples", [64, 128])
    def test_replicas_warn(self, aperture_samples):
        """The assessment's case: a 1024-sample PSF at Q = 4 on a small pupil grid."""
        optics = self._optics(aperture_samples)
        with pytest.warns(UserWarning, match="overlaps its own copies"):
            optics.compute_psf("p", self._psf_dx(optics, 4), psf_samples=1024)

    @pytest.mark.parametrize(
        ("aperture_samples", "q", "psf_samples"),
        [
            (512, 4, 1024),  # field of view half the period
            (256, 4, 1024),  # field of view exactly the period
            (256, 2, 512),  # the psf_scaling tutorial: both limits exactly
            (512, 2.5, 256),  # spacing finer than λF#/2
        ],
    )
    def test_within_limits_silent(self, aperture_samples, q, psf_samples):
        """Grids within both limits, or exactly at them, stay silent."""
        optics = self._optics(aperture_samples)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            optics.compute_psf("p", self._psf_dx(optics, q), psf_samples=psf_samples)

    @pytest.mark.parametrize("q", [1, 1.5])
    def test_undersampled_warns(self, q):
        """A spacing coarser than λF#/2 warns; the field of view is within the period."""
        optics = self._optics(512)
        with pytest.warns(UserWarning, match="coarser than λF#/2") as record:
            optics.compute_psf("p", self._psf_dx(optics, q), psf_samples=256)

        assert not any("overlaps" in str(w.message) for w in record)

    def test_polychromatic_uses_shortest_wavelength(self):
        """Nyquist at the longest wavelength is undersampled at the shortest."""
        wvl_short, wvl_long = Quantity(0.5, u.um), Quantity(0.8, u.um)
        optics = self._optics(512, Quantity([wvl_short, wvl_long]))

        with pytest.warns(UserWarning, match=r"at 0.5 um"):
            optics.compute_psf("p", self._psf_dx(optics, 2, wvl_long), psf_samples=256)

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            optics.compute_psf("p", self._psf_dx(optics, 2, wvl_short), psf_samples=256)
