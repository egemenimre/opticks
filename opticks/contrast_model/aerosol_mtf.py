# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""
Atmospheric aerosol MTF model — Kopeika's practical piecewise backend, the
aerosol validator, and the builder from an ``AtmosphericModel``.

Aerosol pure-attenuation (``exp(-A_a · L)``) is **stripped** because it
belongs in radiometry/SNR, not the MTF chain.

Rayleigh (molecular) scattering is **not** modelled here either. Air
molecules are small compared to the wavelength and scatter
isotropically, so molecular scattering contributes pure veiling glare
(frequency-flat attenuation, ∝ λ⁻⁴) — same DC-only signature as aerosol
absorption. Both belong in the radiometry tier; the Kopeika ν²-rolloff
here captures only the forward-peaked aerosol component.

Unit-handling note
------------------
Image-plane frequency ``f`` (cycles/mm) and focal length ``F`` (length)
multiply to give the angular frequency in cycles/rad. ``u_cy_count`` is a
pure dimensionless counting unit (1 cycle = 1, not 2π rad). The frequency
and ``cutoff_freq`` (in cycles/rad) are turned into plain numbers by
``strip_freq_unit``, which also takes plain ``1/mm`` and ``1/rad`` and
refuses astropy's ``u.cy`` (2π rad), so no 2π artefact can slip in.
"""

from typing import Optional

import numpy as np
from astropy.units import Quantity
from numpy.typing import NDArray

from opticks import u
from opticks.contrast_model.atmospheric_model import (
    AtmosphericGeometry,
    AtmosphericModel,
)
from opticks.contrast_model.mtf_utils import (
    check_mtf_below_unity,
    check_mtf_nonneg,
    img_freq_to_angular,
    strip_freq_unit,
)

# ---------------------------------------------------------------------------
# Backend MTF function
# ---------------------------------------------------------------------------


def aerosol_kopeika_mtf(
    input_line_freq: Quantity,
    scattering_optical_thickness: float,
    cutoff_freq: Quantity,
    focal_length: Quantity,
) -> float | NDArray[np.float64]:
    """Kopeika's practical, instrumentation-based aerosol MTF.

    ``MTF(f) = exp[-τ_sc · (ν/ν_c)²]   for  ν ≤ ν_c``
    ``MTF(f) = exp[-τ_sc]              for  ν >  ν_c``

    where ``ν = f · F`` is the angular frequency in cycles/rad (Kopeika, *A System
    Engineering Approach to Imaging*, Eq. 17.2.1; Sadot and Kopeika, JOSA A 10, 172,
    1993).

    ``ν_c`` is Kopeika's practical cutoff ``f*``: about the reciprocal of the largest
    scatter angle the image records, set by the instrument's field of view and
    dynamic range. He reports measured values of thousands to tens of thousands of
    cycles/rad (book, p. 501). It is not the classical cutoff ``a/λ`` (``a`` the
    aerosol radius, Eq. 17.1.1), which is only a few tens of cycles/rad. Kopeika's
    ``S*·L``, slightly below the scattering optical thickness, is taken here as
    ``τ_sc``, so the floor is slightly low.

    The form is debated. Radiative-transfer studies put the drop at far lower
    frequencies, about 1 to 100 cycles/rad, so that across an image's frequencies
    the aerosol acts as the flat factor ``exp(-τ_sc)`` (Bissonnette, comment on
    Sadot and Kopeika, JOSA A 11, 1175, 1994; Guo et al., Remote Sensing 16, 3998,
    2024, who say Kopeika applied Lutomirski's small-angle model, valid only at
    certain frequencies, to all of them). For that view, pass a low ``ν_c``, such as
    100 cycles/rad.

    DC-normalised — pure attenuation ``exp(-A_a · L)`` is **not**
    modelled here; it belongs in the radiometry/SNR pipeline.

    Temporally static — the aerosol MTF does not depend on integration
    time, TDI configuration, or LE/SE exposure regime; aerosols evolve on
    minute scales, not millisecond ones.

    Parameters
    ----------
    input_line_freq : Quantity
        Image-plane spatial frequency (e.g. cycles/mm)
    scattering_optical_thickness : float
        ``τ_sc`` along the path (dimensionless), ``≥ 0``.
    cutoff_freq : Quantity
        Kopeika's practical aerosol cutoff ``f*`` (cycles/rad), ``> 0``.
    focal_length : Quantity
        System focal length.

    Returns
    -------
    float | NDArray[np.float64]
        MTF value in [exp(-τ_sc), 1].

    Raises
    ------
    ValueError
        If ``τ_sc`` is negative or not finite, or ``ν_c`` is not positive.
    """
    validate_aerosol_params(scattering_optical_thickness, cutoff_freq)

    nu = img_freq_to_angular(input_line_freq, focal_length)
    nu_norm = strip_freq_unit(nu, u.rad) / strip_freq_unit(cutoff_freq, u.rad)

    mtf = np.where(
        nu_norm <= 1.0,
        np.exp(-scattering_optical_thickness * nu_norm**2),
        np.exp(-scattering_optical_thickness),
    )

    check_mtf_below_unity(mtf, "aerosol Kopeika")
    check_mtf_nonneg(mtf, "aerosol Kopeika")

    scalar_input = np.ndim(input_line_freq) == 0
    return float(mtf) if scalar_input else mtf


# ---------------------------------------------------------------------------
# Validator
# ---------------------------------------------------------------------------


def validate_aerosol_params(
    scattering_optical_thickness: float,
    cutoff_freq: Quantity,
) -> None:
    """Validate Kopeika aerosol parameters: ``τ_sc`` finite and ``≥ 0``, ``ν_c > 0``.

    Called by ``aerosol_kopeika_mtf`` and ``MTF_Model_1D.aerosol_kopeika``, so every
    route to the aerosol MTF checks them.
    """
    tau = scattering_optical_thickness
    if not (np.isfinite(tau) and tau >= 0):
        raise ValueError(
            f"scattering_optical_thickness must be finite and >= 0, "
            f"got {scattering_optical_thickness}."
        )
    if not (cutoff_freq > 0):
        raise ValueError("cutoff_freq must be > 0.")


# ---------------------------------------------------------------------------
# High-level builder — assembles MTF from AtmosphericModel + geometry
# ---------------------------------------------------------------------------


def aerosol_mtf_from_model(
    model: AtmosphericModel,
    geometry: AtmosphericGeometry,
    wavelength: Quantity,
    focal_length: Quantity,
    *,
    path_length: Optional[Quantity] = None,
    max_altitude: Optional[Quantity] = None,
    zenith_angle: Optional[Quantity] = None,
):
    """Build the Kopeika aerosol MTF for ``model`` + ``geometry``."""
    from opticks.contrast_model.mtf import MTF_Model_1D

    tau = model.tau_sc(
        geometry,
        wavelength,
        path_length=path_length,
        max_altitude=max_altitude,
        zenith_angle=zenith_angle,
    )
    return MTF_Model_1D.aerosol_kopeika(tau, model.nu_c, focal_length)
