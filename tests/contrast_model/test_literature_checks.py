# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""Checks of the MTF models against published satellite values.

- Gaofen-2 PAN: Li et al., "Atmospheric Modulation Transfer Function Calculation and
  Error Evaluation for the Panchromatic Band of the Gaofen-2 Satellite", Remote
  Sensing 16, 4676 (2024), doi:10.3390/rs16244676. Its Table 2 gives the instrument,
  its Table 1 the AERONET aerosol optical depth and the view zenith angle. It quotes
  0.95 for turbulence and 0.85 for aerosol at Nyquist as statistics, from Li et al.,
  Int. J. Remote Sens. 31, 4995 (2010).
- Pléiades-HR PAN: Latry, Fourest and Thiébaut, "Restoration technique for
  Pleiades-HR panchromatic images", ISPRS Archives XXXIX-B1, 555 (2012). Its MTF at
  Nyquist, about 0.16, is measured on stars from orbit, without the atmosphere, and
  its restoration filter, set from it, is applied to Earth images. That needs a
  turbulence MTF near 1 at Nyquist.

The orbits (631 km for Gaofen-2, 694 km for Pléiades) and Pléiades' instrument (D
0.65 m, F 12.905 m, 13 µm pixels) are public values, not from these papers.

What these can check: that turbulence is small at Nyquist for a satellite looking
down, that the instrument formulas match the Gaofen-2 paper's, and that the aerosol
floor matches the quoted statistic. What they cannot: the turbulence value itself,
which the papers do not model, or the aerosol level against the Gaofen-2 paper's
own radiative-transfer simulation, which gives about 0.69 at the same aerosol
optical depth.
"""

import pytest

from opticks import u, u_cy_count
from opticks.contrast_model.aerosol_mtf import aerosol_mtf_from_model
from opticks.contrast_model.atmospheric_model import (
    AtmosphericConditions,
    AtmosphericGeometryPreset,
    AtmosphericModel,
)
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.contrast_model.turbulence_mtf import turbulence_mtf_from_model

# Gaofen-2 PAN, from the paper's Tables 1 and 2, and its 631 km orbit
GF2_WAVELENGTH = 650 * u.nm
GF2_PIXEL = 10 * u.um
GF2_FOCAL_LENGTH = 7.8 * u.m
GF2_APERTURE = 530 * u.mm
GF2_WFE_RMS = 0.13  # waves
GF2_AOD = 0.1943  # AERONET, Baotou, 24 October 2021
GF2_VIEW_ZENITH = 2.37 * u.deg
GF2_ALTITUDE = 631 * u.km
GF2_NYQUIST = 50 * u_cy_count / u.mm  # 1 / (2 × 10 µm)

# Pléiades-HR PAN, public values
PHR_WAVELENGTH = 650 * u.nm
PHR_FOCAL_LENGTH = 12.905 * u.m
PHR_APERTURE = 0.65 * u.m
PHR_ALTITUDE = 694 * u.km
PHR_NYQUIST = 1 / (2 * 13e-3) * u_cy_count / u.mm  # 1 / (2 × 13 µm)


def test_gf2_instrument_mtf_at_nyquist():
    """The Gaofen-2 paper's static MTF, diffraction × Shannon's aberration factor ×
    the pixel sinc (its Eqs. 1 to 3), is 0.1283 at Nyquist, consistent with the
    laboratory value. With F/D from its focal length and aperture (14.72; its table
    rounds to F/15), opticks is within 2% of it (0.1267)."""
    cutoff = (GF2_APERTURE / (GF2_WAVELENGTH * GF2_FOCAL_LENGTH)).to(
        1 / u.mm
    ) * u_cy_count
    optics = MTF_Model_1D.emp_model_aberrated_optics(
        cutoff, GF2_WFE_RMS, GF2_WAVELENGTH
    )
    detector = MTF_Model_1D.detector_sampling(GF2_PIXEL)
    instrument = MTF_Model_1D.combined(optics, detector)

    assert instrument.mtf_value(GF2_NYQUIST) == pytest.approx(0.1283, rel=0.02)


@pytest.mark.parametrize(
    ("preset", "aperture"),
    [
        (AtmosphericGeometryPreset.SATELLITE_LEO_LORES, None),
        (AtmosphericGeometryPreset.SATELLITE_LEO_HIRES, "D"),
    ],
)
@pytest.mark.parametrize(
    ("wavelength", "focal_length", "diameter", "altitude", "zenith", "nyquist"),
    [
        (
            GF2_WAVELENGTH,
            GF2_FOCAL_LENGTH,
            GF2_APERTURE,
            GF2_ALTITUDE,
            GF2_VIEW_ZENITH,
            GF2_NYQUIST,
        ),
        (
            PHR_WAVELENGTH,
            PHR_FOCAL_LENGTH,
            PHR_APERTURE,
            PHR_ALTITUDE,
            0 * u.deg,
            PHR_NYQUIST,
        ),
    ],
    ids=["gaofen2", "pleiades"],
)
def test_satellite_turbulence_at_nyquist_is_small(
    preset, aperture, wavelength, focal_length, diameter, altitude, zenith, nyquist
):
    """Looking down, the turbulence MTF at Nyquist is at least the 0.95 that the
    Gaofen-2 paper quotes, for the long and the short exposure (STANDARD, HV 5/7).
    Weighting the path as for a telescope looking up at a star, it would be 0.004 or
    less for both satellites."""
    mtf = turbulence_mtf_from_model(
        AtmosphericConditions.STANDARD.model,
        preset.geometry,
        wavelength,
        focal_length,
        aperture_diameter=diameter if aperture == "D" else None,
        max_altitude=altitude,
        zenith_angle=zenith,
    )
    assert mtf.mtf_value(nyquist) >= 0.95


def test_gf2_aerosol_at_nyquist_matches_statistic():
    """At the Gaofen-2 image's AERONET aerosol optical depth, taken at 550 nm with
    opticks' default single-scatter albedo (0.95) and Ångström exponent (1.3), the
    Kopeika aerosol MTF at Nyquist is its floor exp(−τ_sc), 0.862: within 0.02 of
    the 0.85 that the paper quotes."""
    standard = AtmosphericConditions.STANDARD.model
    atm = AtmosphericModel(
        cn2_ground=standard.cn2_ground,
        hv_wind=standard.hv_wind,
        tau_sc_at_550nm=GF2_AOD * 0.95,
        nu_c=standard.nu_c,
    )
    mtf = aerosol_mtf_from_model(
        atm,
        AtmosphericGeometryPreset.SATELLITE_LEO_HIRES.geometry,
        GF2_WAVELENGTH,
        GF2_FOCAL_LENGTH,
        max_altitude=GF2_ALTITUDE,
        zenith_angle=GF2_VIEW_ZENITH,
    )
    assert mtf.mtf_value(GF2_NYQUIST) == pytest.approx(0.85, abs=0.02)
