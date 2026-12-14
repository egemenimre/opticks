# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.

import numpy as np
import pytest
from numpy.testing import assert_allclose

from opticks import u, u_cy_count
from opticks.contrast_model.mtf_utils import img_freq_to_angular, strip_freq_unit


class TestStripFreqUnit:
    """A frequency becomes a plain number of cycles per mm or per rad, and astropy's
    u.cy, an angle of 2π rad, is refused."""

    def test_cycles_per_mm(self):
        assert strip_freq_unit(30 * u_cy_count / u.mm, u.mm) == pytest.approx(30)

    def test_scaled_units(self):
        """Other scales of the same unit are converted."""
        assert strip_freq_unit(0.03 * u_cy_count / u.um, u.mm) == pytest.approx(30)
        assert strip_freq_unit(5 * u_cy_count / u.mrad, u.rad) == pytest.approx(5000)

    def test_plain_inverse_unit(self):
        """Plain 1/mm and 1/rad stay accepted, as before."""
        assert strip_freq_unit(30 / u.mm, u.mm) == pytest.approx(30)
        assert strip_freq_unit(2e4 / u.rad, u.rad) == pytest.approx(2e4)

    def test_array(self):
        freqs = np.array([0.0, 10.0, 75.5])
        assert_allclose(strip_freq_unit(freqs * u_cy_count / u.mm, u.mm), freqs)

    @pytest.mark.parametrize(
        ("freq", "per"),
        [
            (30 * u.cy / u.mm, u.mm),  # astropy's cycle, 2π rad
            (3e4 * u.cy / u.rad, u.rad),  # dimensionless, but 2π times too large
            (30 * u_cy_count / u.rad, u.mm),  # angular where spatial is expected
            (30 * u_cy_count / u.mm, u.rad),  # spatial where angular is expected
            (30 * u.mm, u.mm),  # a length
            (30 * u.one, u.mm),  # a bare number
        ],
    )
    def test_refused(self, freq, per):
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            strip_freq_unit(freq, per)

    def test_refusal_is_a_value_error(self):
        with pytest.raises(ValueError):
            strip_freq_unit(30 * u.cy / u.mm, u.mm)


class TestImgFreqToAngular:
    def test_cycles_per_mm(self):
        nu = img_freq_to_angular(30 * u_cy_count / u.mm, 1 * u.m)
        assert u.isclose(nu, 3e4 * u_cy_count / u.rad)

    def test_plain_inverse_mm_gives_cycles_per_rad(self):
        nu = img_freq_to_angular(30 / u.mm, 1 * u.m)
        assert u.isclose(nu, 3e4 * u_cy_count / u.rad)

    def test_astropy_cy_refused(self):
        """It used to give 1.9e5, 2π times too large, with no unit."""
        with pytest.raises(u.UnitConversionError, match="u_cy_count"):
            img_freq_to_angular(30 * u.cy / u.mm, 1 * u.m)
