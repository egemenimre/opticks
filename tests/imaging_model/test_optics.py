# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.

import warnings
from pathlib import Path
from typing import NamedTuple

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


class _DefocusExample(NamedTuple):
    """The 'polychromatic propagation' example in prysm docs, with fixed sampling."""

    wvl0: float  # wavelength in microns
    efl: float  # effective focal length in mm
    res: int  # PSF samples
    res_el: float  # PSF sample size in microns
    dx: float  # pupil sample size in mm
    amp: np.ndarray  # pupil amplitude
    phs: np.ndarray  # pupil phase in nm
    optics: Optics  # the same aperture in opticks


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

    @pytest.mark.parametrize("norm", [None, "unity sum", "unity peak"])
    def test_aperture_scaling(self, norm):
        """Replicate the 'Radiometrically Correct Modeling' example
        in prysm."""
        Q = 2

        # prysm definition
        x, y = make_xy_grid(256, diameter=2)
        r, t = cart_to_polar(x, y)
        aperture_prysm = circle(1, r)
        if norm == "unity sum":
            field = focus(aperture_prysm / np.sqrt(aperture_prysm.sum()), Q=Q)
        elif norm == "unity peak":
            scale = 2 * np.sqrt(aperture_prysm.size) / aperture_prysm.sum()
            field = focus(pad2d(aperture_prysm, Q=Q) * scale, Q=1)
        else:
            field = focus(aperture_prysm, Q=Q)
        inc_psf = abs(field) ** 2

        # computation
        yaml_text = """
        name: PTest
        focal_length: 2000 mm
        aperture_diameter: 500 mm
        image_diam_on_focal_plane: 50 mm   # not used"""

        optics = Optics.from_yaml_text(yaml_text)

        pup_samples = 256

        aperture = Aperture.circle_aperture(optics.aperture_diameter, pup_samples)
        if norm == "unity sum":
            aperture = aperture.scale_for_norm_sum_psf()
        elif norm == "unity peak":
            aperture = aperture.scale_for_norm_peak_psf(Q, Q_pad=1)

        optics.set_aperture_model(aperture)

        ref_wvl = 500 * u.nm

        optics.add_mono_pupil_function("test", ref_wvl)

        psf_dx: Quantity = ref_wvl.to(u.um) * optics.f_number / Q  # type: ignore[operator]

        psf = optics.compute_psf("test", psf_dx, psf_samples=pup_samples * Q)

        # verification
        assert psf.data is not None
        np.testing.assert_allclose(
            [psf.data.sum(), psf.data.max()], [inc_psf.sum(), inc_psf.max()], rtol=1e-9
        )

    @pytest.fixture(scope="class")
    def defocus(self) -> _DefocusExample:
        """Set-up of the 'polychromatic propagation' example in prysm docs (but with
        fixed sampling): 15 waves of defocus."""
        ap_samples = 256
        fno = 4  # F number
        efl = 150  # effective focal length
        epd = efl / fno  # aperture diameter
        r_aper = epd / 2  # aperture radius
        wvl0 = 0.550  # wavelength in microns

        xi, eta = coordinates.make_xy_grid(ap_samples, diameter=epd)  # type: ignore[arg-type]
        r, t = coordinates.cart_to_polar(xi, eta)

        coef = wvl0 * 1e3 * 15  # 15 waves of defocus
        phs = polynomials.hopkins(0, 2, 0, r / r_aper, t, 1) * coef

        # opticks set up
        yaml_text = """
        name: Prysm Test data
        focal_length: 150 mm
        aperture_diameter: 37.5 mm
        image_diam_on_focal_plane: 10 mm # unknown"""

        optics = Optics.from_yaml_text(yaml_text)
        optics.set_aperture_model(
            Aperture.circle_aperture(
                optics.aperture_diameter, ap_samples, with_units=True
            )
        )

        return _DefocusExample(
            wvl0=wvl0,
            efl=efl,
            res=512,
            res_el=wvl0 * fno * 1.22 / 4,  # 4 pixels per airy radius
            dx=xi[0, 1] - xi[0, 0],
            amp=geometry.circle(r_aper, r),
            phs=phs,
            optics=optics,
        )

    def _prysm_psf(self, ex: _DefocusExample, wvl: float) -> _richdata.RichData:
        """prysm's monochromatic PSF of the defocus example at `wvl` (in microns)."""
        wf = propagation.Wavefront.from_amp_and_phase(ex.amp, ex.phs, wvl, ex.dx)
        mdft = wf.prepare_executor(ex.efl, ex.res_el, ex.res)
        return wf.focus_dft(mdft).intensity  # 512 samples in the output domain

    def test_psf_mono(self, defocus):
        """Monochromatic PSF of the 'polychromatic propagation' example in prysm."""
        ex = defocus
        psf_mono_prysm = self._prysm_psf(ex, ex.wvl0)

        # opticks: generate and add the Wavefront or Pupil function (mono)
        opd = OptPathDiff(ex.phs * u.nm)
        ex.optics.add_mono_pupil_function("mono", ex.wvl0 * u.um, opd)
        psf_mono = ex.optics.compute_psf(
            "mono", ex.res_el * u.um, ex.res, with_units=True
        )

        # verification
        assert psf_mono.data is not None and psf_mono_prysm.data is not None
        np.testing.assert_allclose(psf_mono.data, psf_mono_prysm.data, rtol=1e-10)
        np.testing.assert_allclose(psf_mono.dx, psf_mono_prysm.dx * u.um, rtol=1e-10)

    def test_psf_poly(self, defocus):
        """Polychromatic PSF of the 'polychromatic propagation' example in prysm."""
        ex = defocus
        halfbw = 0.2
        wvls = np.linspace(
            ex.wvl0 * (1 - halfbw), ex.wvl0 * (1 + halfbw), 11
        )  # 11 discrete wavelengths
        spectral_weights = np.ones_like(wvls)

        # sum of intensities, wvls are incoherent to each other
        components = [self._prysm_psf(ex, wvl).data for wvl in wvls]

        # psf is just an array
        psf_poly_prysm = polynomials.sum_of_2d_modes(
            np.asarray(components), spectral_weights
        )
        # until we enrich it
        psf_poly_prysm = _richdata.RichData(psf_poly_prysm, ex.res_el, ex.wvl0)

        # opticks: polychromatic pupil function
        opd = OptPathDiff(ex.phs * u.nm)
        ex.optics.add_poly_pupil_function(
            "poly",
            Quantity([wvl * u.um for wvl in wvls]),
            [opd] * len(wvls),
        )
        psf_poly = ex.optics.compute_psf(
            "poly", ex.res_el * u.um, ex.res, with_units=True
        )

        # verification
        assert psf_poly.data is not None and psf_poly_prysm.data is not None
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
