# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.

from pathlib import Path
from typing import cast

import numpy as np
import pytest
from astropy.units import Quantity
from numpy.testing import assert_allclose
from prysm._richdata import RichData
from prysm.coordinates import cart_to_polar, make_xy_grid
from prysm.geometry import regular_polygon
from prysm.otf import mtf_from_psf
from prysm.polynomials import zernike_nm
from prysm.propagation import Wavefront

from opticks import u, u_cy_count
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.imaging_model.detector import Channel, Detector
from opticks.imaging_model.optics import Optics
from tests import process_paths


class TestMTF:
    perf_model_file_dir = Path("data")
    perf_model_alt_file_dir = Path("tests", "contrast_model", "data")

    ref_wavelength: Quantity = 650 * u.nm
    input_line_freq: Quantity = 30 * u_cy_count / u.mm

    @pytest.fixture(scope="class")
    def optics(self, pushbroom_yaml) -> Optics:
        return Optics.from_yaml_file(pushbroom_yaml("optics.yaml"))

    @pytest.fixture(scope="class")
    def detector(self, pushbroom_yaml) -> Detector:
        return Detector.from_yaml_file(pushbroom_yaml("pan_detector.yaml"))

    def test_mtf_ext_data(self):
        """Tests the external MTF data."""

        file_path = Path("mtf.txt")

        # different test environments work with different paths
        file_path = process_paths(
            file_path, self.perf_model_file_dir, self.perf_model_alt_file_dir
        )

        input_line_freq = 32.456 * u_cy_count / u.mm

        # load external data file
        freq_data, mtf_data = np.loadtxt(file_path, unpack=True)

        # check values
        truth = 0.4464741702660115

        # Generate the MTF model and values
        mtf_model = MTF_Model_1D.external_data(freq_data * u_cy_count / u.mm, mtf_data)

        mtf_value = mtf_model.mtf_value(input_line_freq)

        # verification
        assert mtf_value == pytest.approx(truth, 1e-9)

    def test_mtf_fixed_value(self):
        """Tests the fixed value MTF."""

        # check values
        truth = 0.85

        mtf_value = 0.85
        # Generate the MTF model and values
        mtf_model = MTF_Model_1D.fixed(mtf_value)

        mtf_value = mtf_model.mtf_value(self.input_line_freq)

        # verification
        assert mtf_value == pytest.approx(truth, 1e-9)

    def test_mtf_fixed_value_err_neg(self):
        with pytest.raises(ValueError):
            mtf_value = -0.5
            # Generate the MTF model and values
            MTF_Model_1D.fixed(mtf_value)

    def test_mtf_jitter(self, detector: Detector):
        """Tests the jitter MTF."""

        # check values
        truth = 0.9704228869250533

        # select the pan channel
        channel: Channel = detector.channels["pan"]

        # Generate the MTF model and values
        stdev_jitter = 0.1  # 10% of the pix
        mtf_model = MTF_Model_1D.jitter(channel.pixel_pitch(), stdev_jitter)

        mtf_value = mtf_model.mtf_value(self.input_line_freq)

        # verification
        assert mtf_value == pytest.approx(truth, 1e-9)

    def test_mtf_smear(self, detector: Detector):
        """Tests the drift/smear MTF."""

        # check values
        truth = 0.9776341205410619

        # select the pan channel
        channel: Channel = detector.channels["pan"]

        # Generate the MTF model and values
        blur_extent = 0.3  # 30% of the pix
        mtf_model = MTF_Model_1D.smear(channel.pixel_pitch(), blur_extent)

        mtf_value = mtf_model.mtf_value(self.input_line_freq)

        # verification
        assert mtf_value == pytest.approx(truth, 1e-9)

    def test_mtf_combined(self, optics: Optics, detector: Detector):
        """Tests the combined MTF."""

        # check values
        truth = 0.3990703920059105

        # select the pan channel
        channel: Channel = detector.channels["pan"]

        # Generate the MTF model and values
        spatial_cutoff_freq = optics.spatial_cutoff_freq(self.ref_wavelength)
        mtf_model_1 = MTF_Model_1D.ideal_optics(
            spatial_cutoff_freq, self.ref_wavelength
        )
        mtf_model_2 = MTF_Model_1D.detector_sampling(channel.pixel_pitch())

        mtf_model = MTF_Model_1D.combined(mtf_model_1, mtf_model_2)

        # mtf_value_1 = mtf_model_1.mtf_value(self.input_line_freq)
        # mtf_value_2 = mtf_model_2.mtf_value(self.input_line_freq)

        mtf_value = mtf_model.mtf_value(self.input_line_freq)

        # verification
        assert mtf_value == pytest.approx(truth, 1e-9)

    def test_mtf_from_2d(self):
        """Tests the prysm based 2D MTF."""

        # prysm mtf computation
        efl = 50
        fno = 8

        ap_samples = 256

        x, y = make_xy_grid(ap_samples, diameter=efl / fno)  # type: ignore[arg-type]
        dx = x[0, 1] - x[0, 0]
        r, t = cart_to_polar(x, y)

        radius = efl / fno / 2
        rho = r / radius
        n_sides = 14

        poly_aperture = regular_polygon(n_sides, radius, x, y)

        wvl = 0.55  # mid visible band, um

        # spherical aberration
        wfe_nm_rms = wvl / 14 * 1e3  # nm, 1/14 of a wave, 1e3 = um to nm
        mode_1 = zernike_nm(4, 0, rho, t)
        opd_1 = mode_1 * wfe_nm_rms
        pup_1 = Wavefront.from_amp_and_phase(poly_aperture, opd_1, wvl, dx)
        coherent_psf = pup_1.focus(efl, Q=2)

        psf = coherent_psf.intensity
        # mtf_from_psf returns a tuple only with return_more=True
        mtf_1 = cast(RichData, mtf_from_psf(psf))

        fx_1, mtf_2d_x_1 = mtf_1.slices(twosided=False).x

        # coma
        mode_2 = zernike_nm(3, 1, rho, t)  # only this line changed
        opd_2 = mode_2 * wfe_nm_rms
        pup_2 = Wavefront.from_amp_and_phase(poly_aperture, opd_2, wvl, dx)
        coherent_psf = pup_2.focus(efl, Q=2)
        psf = coherent_psf.intensity
        mtf_2 = cast(RichData, mtf_from_psf(psf, psf.dx))

        fx_2, mtf_2d_x_2 = mtf_2.slices(twosided=False).x

        # opticks computation
        mtf_opt_1 = MTF_Model_1D.from_mtf_2d(mtf_1, "x")
        mtf_opt_2 = MTF_Model_1D.from_mtf_2d(mtf_2, "x")

        # verification
        assert_allclose(
            mtf_opt_1.mtf_value(fx_1 * u_cy_count / u.mm), mtf_2d_x_1, rtol=1e-10
        )
        assert_allclose(
            mtf_opt_2.mtf_value(fx_2 * u_cy_count / u.mm), mtf_2d_x_2, rtol=1e-10
        )


# --- Frequency units: astropy's u.cy is refused, cycles/mm and 1/mm agree ---

_CY_MM = u_cy_count / u.mm

# Each builder whose kernel strips the frequency's unit
_FREQ_UNIT_BUILDERS = {
    "ideal_optics": lambda: MTF_Model_1D.ideal_optics(100 * _CY_MM),
    "emp_model_aberrated_optics": lambda: MTF_Model_1D.emp_model_aberrated_optics(
        100 * _CY_MM, 0.05
    ),
    "detector_sampling": lambda: MTF_Model_1D.detector_sampling(10 * u.um),
    "motion_blur": lambda: MTF_Model_1D.motion_blur(10 * u.um, 0.5),
    "smear": lambda: MTF_Model_1D.smear(10 * u.um, 0.5),
    "jitter": lambda: MTF_Model_1D.jitter(10 * u.um, 0.3),
    "long_exposure_turbulence": lambda: MTF_Model_1D.long_exposure_turbulence(
        10 * u.cm, 550 * u.nm, 1 * u.m
    ),
    "short_exposure_turbulence": lambda: MTF_Model_1D.short_exposure_turbulence(
        10 * u.cm, 550 * u.nm, 1 * u.m, 10 * u.cm
    ),
    "aerosol_kopeika": lambda: MTF_Model_1D.aerosol_kopeika(
        0.3, 5e4 * u_cy_count / u.rad, 1 * u.m
    ),
    "combined": lambda: MTF_Model_1D.combined(
        MTF_Model_1D.detector_sampling(10 * u.um),
        MTF_Model_1D.ideal_optics(100 * _CY_MM),
    ),
}

# Values at 5, 30 and 80 cycles/mm from the code before the frequency-unit guard
_FREQ_UNIT_TRUTH = {
    "ideal_optics": [0.9363645585431668, 0.623837664781073, 0.10408803866182784],
    "emp_model_aberrated_optics": [
        0.9226369917126729,
        0.5834037420637812,
        0.09894788860445362,
    ],
    "detector_sampling": [0.9958927352435614, 0.8583936913341398, 0.23387232094715982],
    "motion_blur": [0.9989722332485385, 0.9633977620041159, 0.756826728640657],
    "smear": [0.9989722332485385, 0.9633977620041159, 0.756826728640657],
    "jitter": [0.9955685261050763, 0.852239582727672, 0.3207868397657029],
    "long_exposure_turbulence": [
        0.9914182459529391,
        0.8430308786607302,
        0.4166059714333726,
    ],
    "short_exposure_turbulence": [
        0.9940007782922204,
        0.9257994058445486,
        0.8108838798794579,
    ],
    "aerosol_kopeika": [0.997004495503373, 0.8976275964304349, 0.7408182206817179],
    "combined": [0.9325186613926842, 0.535498315864695, 0.02434331118467938],
}


@pytest.mark.parametrize("name", list(_FREQ_UNIT_BUILDERS))
class TestFrequencyUnits:
    freqs = np.array([5.0, 30.0, 80.0])

    def test_cycles_per_mm_unchanged(self, name):
        mtf_model = _FREQ_UNIT_BUILDERS[name]()
        assert_allclose(
            mtf_model.mtf_value(Quantity(self.freqs, _CY_MM)),
            _FREQ_UNIT_TRUTH[name],
            rtol=1e-12,
        )

    def test_plain_inverse_mm_agrees(self, name):
        mtf_model = _FREQ_UNIT_BUILDERS[name]()
        assert_allclose(
            mtf_model.mtf_value(Quantity(self.freqs, 1 / u.mm)),
            mtf_model.mtf_value(Quantity(self.freqs, _CY_MM)),
            rtol=1e-12,
        )

    def test_astropy_cy_refused(self, name):
        """astropy's u.cy is 2π rad: it used to give silently wrong values."""
        mtf_model = _FREQ_UNIT_BUILDERS[name]()
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            mtf_model.mtf_value(self.freqs * u.cy / u.mm)


@pytest.mark.parametrize(
    "mtf_model",
    [
        MTF_Model_1D.ideal_optics(100 * u.cy / u.mm),
        MTF_Model_1D.emp_model_aberrated_optics(100 * u.cy / u.mm, 0.05),
        MTF_Model_1D.aerosol_kopeika(0.3, 5e4 * u.cy / u.rad, 1 * u.m),
    ],
    ids=["ideal_optics", "emp_model_aberrated_optics", "aerosol_kopeika"],
)
def test_cutoff_in_astropy_cy_refused(mtf_model):
    """A cutoff frequency in astropy's u.cy is refused too."""
    with pytest.raises(u.UnitConversionError, match="u_cy_count"):
        mtf_model.mtf_value(30 * _CY_MM)


class TestModelIds:
    """The model ids read as sentences."""

    pitch = Quantity(6.0, u.um)

    def test_motion_blur_id(self):
        model = MTF_Model_1D.motion_blur(self.pitch, 0.1)
        assert model.id == (
            "Motion Blur MTF with pixel pitch 6.0 um and blur extent 0.100000"
        )

    def test_jitter_id(self):
        model = MTF_Model_1D.jitter(self.pitch, 0.1)
        assert model.id == (
            "Jitter MTF with pixel pitch 6.0 um and jitter standard deviation 0.100000"
        )
