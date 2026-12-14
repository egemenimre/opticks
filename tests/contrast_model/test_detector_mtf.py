# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.

from pathlib import Path

import numpy as np
import pytest
from astropy.units import Quantity
from numpy.testing import assert_allclose
from scipy.linalg import solve_banded

from opticks import u, u_cy_count
from opticks.contrast_model.detector_mtf import (
    DetectorDiffusionModel,
    DetectorDiffusionPreset,
)
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.imaging_model.detector import Channel, Detector


class TestDetectorMTF:
    input_line_freq: Quantity = 30 * u_cy_count / u.mm

    @pytest.fixture(scope="class")
    def detector(self, pushbroom_yaml) -> Detector:
        return Detector.from_yaml_file(pushbroom_yaml("pan_detector.yaml"))

    def test_mtf_detector_sampling(self, detector: Detector):
        """Tests the detector sampling MTF."""
        truth = 0.7679273089188128

        channel: Channel = detector.channels["pan"]
        mtf_model = MTF_Model_1D.detector_sampling(channel.pixel_pitch())

        assert mtf_model.mtf_value(self.input_line_freq) == pytest.approx(truth, 1e-9)

    # --- Detector diffusion MTF tests ---

    def test_mtf_diffusion_bsi_1(self):
        """Tests the BSI-1 diffusion MTF (dead back surface)."""
        # matches the finite-difference solution of TestBSIDiffusionDepth to 2e-10
        truth = 0.49681907043726276

        mtf_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.BSI_1,
            absorption_coeff=0.19 / u.um,
            diffusion_length=200 * u.um,
            field_free_depth=17 * u.um,
            depletion_depth=15 * u.um,
        )

        assert mtf_model.mtf_value(30 * u_cy_count / u.mm) == pytest.approx(truth, 1e-9)

    def test_mtf_diffusion_bsi_2(self):
        """Tests the BSI-2 diffusion MTF (passivated back surface)."""
        # matches the finite-difference solution of TestBSIDiffusionDepth to 3e-9
        truth = 0.7949683948558751

        mtf_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.BSI_2,
            absorption_coeff=0.19 / u.um,
            diffusion_length=20 * u.um,
            field_free_depth=5 * u.um,
            depletion_depth=1.5 * u.um,
        )

        assert mtf_model.mtf_value(30 * u_cy_count / u.mm) == pytest.approx(truth, 1e-9)

    def test_mtf_diffusion_bsi_3(self):
        """Tests the BSI-3 diffusion MTF (thick substrate, general S)."""
        truth = 0.833220434894560

        mtf_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.BSI_3,
            absorption_coeff=0.8 / u.um,
            diffusion_length=25 * u.um,
            field_free_depth=7 * u.um,
            surface_recomb_velocity=500 * u.cm / u.s,
            diffusion_coeff=15 * u.cm**2 / u.s,
        )

        assert mtf_model.mtf_value(15 * u_cy_count / u.mm) == pytest.approx(truth, 1e-9)

    def test_mtf_diffusion_fsi_1(self):
        """Tests the FSI-1 diffusion MTF (finite field-free bulk)."""
        truth = 0.991929258182161

        mtf_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.FSI_1,
            absorption_coeff=0.19 / u.um,
            diffusion_length=15 * u.um,
            field_free_depth=3 * u.um,
            depletion_depth=2 * u.um,
        )

        assert mtf_model.mtf_value(30 * u_cy_count / u.mm) == pytest.approx(truth, 1e-9)

    def test_mtf_diffusion_fsi_2(self):
        """Tests the FSI-2 diffusion MTF (semi-infinite bulk)."""
        truth = 0.758417884013905

        mtf_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.FSI_2,
            absorption_coeff=0.19 / u.um,
            diffusion_length=50 * u.um,
            depletion_depth=3 * u.um,
        )

        assert mtf_model.mtf_value(30 * u_cy_count / u.mm) == pytest.approx(truth, 1e-9)

    def test_mtf_diffusion_at_zero(self):
        """Tests that diffusion MTF approaches 1 at near-zero frequency."""
        mtf_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.BSI_1,
            absorption_coeff=0.19 / u.um,
            diffusion_length=200 * u.um,
            field_free_depth=17 * u.um,
            depletion_depth=15 * u.um,
        )

        assert mtf_model.mtf_value(0.001 * u_cy_count / u.mm) == pytest.approx(
            1.0, abs=1e-6
        )

    def test_mtf_diffusion_in_range(self):
        """Tests that all presets produce MTF in [0, 1] at a typical spatial frequency."""
        alpha = 0.19 / u.um  # silicon at ~700 nm

        for preset in DetectorDiffusionPreset:
            mtf_model = MTF_Model_1D.detector_diffusion_preset(
                preset=preset,
                absorption_coeff=alpha,
            )
            val = mtf_model.mtf_value(30 * u_cy_count / u.mm)
            assert 0 <= val <= 1, f"MTF out of range for preset {preset}: {val}"

    def test_mtf_diffusion_preset_matches_direct(self):
        """Tests that the SCIENTIFIC_CCD preset matches a direct parameter call."""
        alpha = 0.19 / u.um

        preset_model = MTF_Model_1D.detector_diffusion_preset(
            preset=DetectorDiffusionPreset.SCIENTIFIC_CCD,
            absorption_coeff=alpha,
        )
        direct_model = MTF_Model_1D.detector_diffusion(
            model=DetectorDiffusionModel.BSI_1,
            absorption_coeff=alpha,
            diffusion_length=200 * u.um,
            field_free_depth=17 * u.um,
            depletion_depth=15 * u.um,
        )

        freq = 30 * u_cy_count / u.mm
        assert preset_model.mtf_value(freq) == pytest.approx(
            direct_model.mtf_value(freq), 1e-9
        )

    def test_mtf_diffusion_preset_override(self):
        """Tests that overriding a preset parameter changes the result."""
        alpha = 0.19 / u.um
        freq = 30 * u_cy_count / u.mm

        default_model = MTF_Model_1D.detector_diffusion_preset(
            preset=DetectorDiffusionPreset.SCIENTIFIC_CCD,
            absorption_coeff=alpha,
        )
        override_model = MTF_Model_1D.detector_diffusion_preset(
            preset=DetectorDiffusionPreset.SCIENTIFIC_CCD,
            absorption_coeff=alpha,
            diffusion_length=150 * u.um,
        )

        assert default_model.mtf_value(freq) != override_model.mtf_value(freq)

    def test_mtf_diffusion_missing_params(self):
        """Tests that omitting a required parameter raises ValueError."""
        with pytest.raises(ValueError):
            MTF_Model_1D.detector_diffusion(
                model=DetectorDiffusionModel.BSI_3,
                absorption_coeff=0.8 / u.um,
                diffusion_length=25 * u.um,
                field_free_depth=7 * u.um,
                # surface_recomb_velocity omitted — required for BSI_3
                diffusion_coeff=15 * u.cm**2 / u.s,
            )

    def test_mtf_diffusion_forbidden_params(self):
        """Tests that supplying a forbidden parameter raises ValueError."""
        with pytest.raises(ValueError):
            MTF_Model_1D.detector_diffusion(
                model=DetectorDiffusionModel.BSI_1,
                absorption_coeff=0.19 / u.um,
                diffusion_length=200 * u.um,
                field_free_depth=17 * u.um,
                depletion_depth=15 * u.um,
                surface_recomb_velocity=500 * u.cm / u.s,  # forbidden for BSI_1
            )

    def test_mtf_diffusion_preset_model_mismatch(self):
        """Tests that a forbidden override for the preset's model raises ValueError."""
        with pytest.raises(ValueError):
            MTF_Model_1D.detector_diffusion_preset(
                preset=DetectorDiffusionPreset.SCIENTIFIC_CCD,  # BSI-1
                absorption_coeff=0.19 / u.um,
                surface_recomb_velocity=500 * u.cm / u.s,  # forbidden for BSI_1
            )

    def test_mtf_diffusion_range_check(self):
        """Tests that a physically unrealistic parameter set raises ValueError."""
        # A negative depletion depth puts the depletion layer's far edge at
        # L_a + W = 0.001 µm, in front of its near edge at L_a = 17 µm. Then eta0 < 0,
        # making MTF > 1 after normalisation.
        with pytest.raises(ValueError):
            mtf_model = MTF_Model_1D.detector_diffusion(
                model=DetectorDiffusionModel.BSI_2,
                absorption_coeff=0.19 / u.um,
                diffusion_length=200 * u.um,
                field_free_depth=17 * u.um,
                depletion_depth=-16.999 * u.um,  # unphysical → eta0 < 0
            )
            mtf_model.mtf_value(100 * u_cy_count / u.mm)

    # --- Detector crosstalk MTF tests ---

    def test_mtf_crosstalk_center(self):
        """Tests center-pixel crosstalk MTF with side and diagonal coupling."""
        # Analytic 1D formula: 1 - 2*(Xs + 2*Xd)*(1 - cos(2*pi*f*p))
        # evaluated at Xs=0.03, Xd=0.005, p=13 um, f=30 cy/mm.
        truth = 0.858358940577937

        mtf_model = MTF_Model_1D.detector_crosstalk(
            pixel_pitch=13 * u.um,
            crosstalk_xs=0.03,
            crosstalk_xd=0.005,
        )

        assert mtf_model.mtf_value(30 * u_cy_count / u.mm) == pytest.approx(truth, 1e-9)

    def test_mtf_crosstalk_xd_zero_matches_1d(self):
        """When xd=0, the model matches 1 - 2*Xs*(1 - cos(2*pi*f*p))."""
        xs = 0.03
        pitch = 13 * u.um
        p_mm = pitch.to(u.mm).value  # pyright: ignore[reportAttributeAccessIssue]
        freqs = np.array([10, 20, 30, 38.46]) * u_cy_count / u.mm

        mtf_model = MTF_Model_1D.detector_crosstalk(
            pixel_pitch=pitch,
            crosstalk_xs=xs,
        )

        expected = 1 - 2 * xs * (1 - np.cos(2 * np.pi * freqs.value * p_mm))
        result = mtf_model.mtf_value(freqs)
        assert_allclose(result, expected, rtol=1e-12)

    def test_mtf_crosstalk_at_zero_freq(self):
        """Crosstalk MTF is 1.0 at zero frequency (signal conserved)."""
        mtf_model = MTF_Model_1D.detector_crosstalk(
            pixel_pitch=13 * u.um,
            crosstalk_xs=0.03,
            crosstalk_xd=0.005,
        )

        assert mtf_model.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0)

    def test_mtf_crosstalk_at_nyquist(self):
        """At Nyquist (f=1/2p), MTF = 1 - 4*(Xs + 2*Xd)."""
        xs, xd = 0.03, 0.005
        pitch = 13 * u.um
        f_ny = 1 / (2 * pitch.to(u.mm).value) * u_cy_count / u.mm  # pyright: ignore[reportAttributeAccessIssue]

        mtf_model = MTF_Model_1D.detector_crosstalk(
            pixel_pitch=pitch,
            crosstalk_xs=xs,
            crosstalk_xd=xd,
        )

        expected = 1 - 4 * (xs + 2 * xd)
        assert mtf_model.mtf_value(f_ny) == pytest.approx(expected, 1e-12)

    def test_mtf_crosstalk_in_range(self):
        """Crosstalk MTF stays in [0, 1] for typical detector parameters."""
        freqs = np.linspace(0, 40, 100) * u_cy_count / u.mm

        mtf_model = MTF_Model_1D.detector_crosstalk(
            pixel_pitch=13 * u.um,
            crosstalk_xs=0.04,
            crosstalk_xd=0.01,
        )

        result = mtf_model.mtf_value(freqs)
        assert np.all(result >= 0)
        assert np.all(result <= 1)

    def test_mtf_crosstalk_invalid_negative_xs(self):
        """Negative xs raises ValueError."""
        with pytest.raises(ValueError):
            MTF_Model_1D.detector_crosstalk(
                pixel_pitch=13 * u.um,
                crosstalk_xs=-0.01,
            )

    def test_mtf_crosstalk_invalid_negative_xd(self):
        """Negative xd raises ValueError."""
        with pytest.raises(ValueError):
            MTF_Model_1D.detector_crosstalk(
                pixel_pitch=13 * u.um,
                crosstalk_xs=0.03,
                crosstalk_xd=-0.01,
            )

    def test_mtf_crosstalk_excessive_coupling(self):
        """Excessive coupling (4*xs + 4*xd >= 1) raises ValueError."""
        with pytest.raises(ValueError):
            MTF_Model_1D.detector_crosstalk(
                pixel_pitch=13 * u.um,
                crosstalk_xs=0.2,
                crosstalk_xd=0.1,
            )


# --- BSI depletion depth: checks against an independent solution ---

_SILICON_300K = (
    Path(__file__).resolve().parents[2] / "data" / "absorption" / "silicon_300k.txt"
)


def _silicon_alpha_per_um(wavelength_nm: float) -> float:
    """Silicon's absorption coefficient in 1/µm at 300 K (Green 2008), from opticks'
    data file, at one of its tabulated wavelengths."""
    for line in _SILICON_300K.read_text().splitlines():
        fields = line.split()
        if fields and fields[0] == f"{wavelength_nm:g}":
            return float(fields[1])
    raise KeyError(wavelength_nm)


def _fd_bsi_eta(freq_cy_um, alpha, L_o, L_a, W, dead_surface, n=2000):
    """BSI collection efficiency from a finite-difference solution, independent of the
    closed forms.

    The lateral Fourier transform of the diffusion equation leaves, with D = 1,
    p'' - p / L² = -α exp(-αz) on the field-free layer 0 <= z <= L_a, where
    L = L_o / sqrt(1 + (2π f L_o)²). The depletion edge collects every carrier,
    p(L_a) = 0. The illuminated surface is dead, p(0) = 0, or passivated, p'(0) = 0.
    η is the flux into the depletion edge, -p'(L_a), plus the photons absorbed in the
    depletion layer itself, from L_a to L_a + W. Second-order differences, with
    Richardson extrapolation from n and 2n intervals.
    """
    L = L_o / np.sqrt(1 + (2 * np.pi * freq_cy_um * L_o) ** 2)

    def flux(m):
        z = np.linspace(0.0, L_a, m + 1)
        h = z[1] - z[0]
        bands = np.zeros((3, m))  # unknowns p_0 .. p_(m-1); p_m = 0
        bands[0, 1:] = 1 / h**2
        bands[1, :] = -2 / h**2 - 1 / L**2
        bands[2, :-1] = 1 / h**2
        rhs = -alpha * np.exp(-alpha * z[:m])
        if dead_surface:
            bands[1, 0], bands[0, 1], rhs[0] = 1.0, 0.0, 0.0
        else:  # ghost node p_(-1) = p_1
            bands[0, 1] = 2 / h**2
        p = np.append(solve_banded((1, 1), bands, rhs), 0.0)
        return -(3 * p[-1] - 4 * p[-2] + p[-3]) / (2 * h)

    depletion = np.exp(-alpha * L_a) - np.exp(-alpha * (L_a + W))
    return (4 * flux(2 * n) - flux(n)) / 3 + depletion


class TestBSIDiffusionDepth:
    """BSI-1 and BSI-2 take the depletion depth W, and Crowell and Labuda's L_b, the
    depth of the depletion layer's far edge, is L_a + W."""

    freqs = np.array([25.0, 50.0, 100.0])  # cy/mm

    @pytest.mark.parametrize(
        ("model", "dead_surface"),
        [(DetectorDiffusionModel.BSI_1, True), (DetectorDiffusionModel.BSI_2, False)],
    )
    @pytest.mark.parametrize("wavelength_nm", [450, 700, 850])
    @pytest.mark.parametrize(
        ("L_o", "L_a", "W"),
        [
            (200.0, 17.0, 15.0),  # SCIENTIFIC_CCD's layers
            (20.0, 5.0, 1.5),  # SCIENTIFIC_CMOS's layers
            (200.0, 17.0, 0.001),  # a very thin depletion layer
        ],
    )
    def test_matches_finite_difference(
        self, model, dead_surface, wavelength_nm, L_o, L_a, W
    ):
        """The MTF matches the finite-difference solution of the same depth
        problem."""
        alpha = _silicon_alpha_per_um(wavelength_nm)
        mtf_model = MTF_Model_1D.detector_diffusion(
            model=model,
            absorption_coeff=alpha / u.um,
            diffusion_length=L_o * u.um,
            field_free_depth=L_a * u.um,
            depletion_depth=W * u.um,
        )
        eta0 = _fd_bsi_eta(1e-13, alpha, L_o, L_a, W, dead_surface)
        expected = [
            _fd_bsi_eta(f / 1000, alpha, L_o, L_a, W, dead_surface) / eta0
            for f in self.freqs
        ]

        assert_allclose(
            mtf_model.mtf_value(self.freqs * u_cy_count / u.mm),
            expected,
            rtol=0,
            atol=1e-6,
        )

    def test_scientific_cmos_700nm(self):
        """SCIENTIFIC_CMOS at 700 nm gives the opticks2 review's 0.85, 0.61 and 0.37
        at 25, 50 and 100 cy/mm (it gave 0.54, -0.16 and -0.89, and raised)."""
        mtf_model = MTF_Model_1D.detector_diffusion_preset(
            preset=DetectorDiffusionPreset.SCIENTIFIC_CMOS,
            absorption_coeff=_silicon_alpha_per_um(700) / u.um,
        )

        assert_allclose(
            mtf_model.mtf_value(self.freqs * u_cy_count / u.mm),
            [0.85, 0.61, 0.37],
            rtol=0,
            atol=0.005,
        )

    @pytest.mark.parametrize(
        "preset",
        [
            DetectorDiffusionPreset.SCIENTIFIC_CCD,
            DetectorDiffusionPreset.SCIENTIFIC_CMOS,
        ],
    )
    @pytest.mark.parametrize("wavelength_nm", range(450, 851, 50))
    def test_presets_across_visible(self, preset, wavelength_nm):
        """Both BSI presets run from 450 to 850 nm: the MTF starts at 1, stays in
        [0, 1] and falls with frequency, up to 150 cy/mm."""
        mtf_model = MTF_Model_1D.detector_diffusion_preset(
            preset=preset,
            absorption_coeff=_silicon_alpha_per_um(wavelength_nm) / u.um,
        )
        freqs = np.linspace(0.0, 150.0, 301) * u_cy_count / u.mm

        mtf = np.asarray(mtf_model.mtf_value(freqs))

        assert mtf[0] == pytest.approx(1.0, abs=1e-9)
        assert np.all((mtf >= 0) & (mtf <= 1))
        assert np.all(np.diff(mtf) <= 0)
