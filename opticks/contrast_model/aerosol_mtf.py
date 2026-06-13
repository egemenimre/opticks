# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""
Atmospheric aerosol MTF model — Kopeika piecewise backend, the
visibility-to-tau helper, and the aerosol validator.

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
multiply to give the angular frequency in cycles/rad. ``u.cy_count`` is a
pure dimensionless counting unit (1 cycle = 1, not 2π rad), so
``(f · F).decompose()`` yields the correct numerical value without any
2π artefact. Division by ``cutoff_freq`` (also in cycles/rad) produces
a clean dimensionless ratio.
"""

from typing import Optional

import numpy as np
from astropy.units import Quantity
from numpy.typing import NDArray

from opticks.contrast_model.atmospheric_model import (
    AtmosphericGeometry,
    AtmosphericModel,
)
from opticks.contrast_model.mtf_utils import (
    check_mtf_below_unity,
    check_mtf_nonneg,
    img_freq_to_angular,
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
    """Kopeika aerosol scattering MTF — classical piecewise form.

    ``MTF(f) = exp[-τ_sc · (ν/ν_c)²]   for  ν ≤ ν_c``
    ``MTF(f) = exp[-τ_sc]              for  ν >  ν_c``

    where ``ν = f · F`` is the angular frequency in cycles/rad.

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
        ``τ_sc`` along the path (dimensionless).
    cutoff_freq : Quantity
        Aerosol angular cutoff frequency (cycles/rad).
        Roughly ``ν_c ≈ a / λ`` where ``a`` is the dominant aerosol radius.
    focal_length : Quantity
        System focal length.

    Returns
    -------
    float | NDArray[np.float64]
        MTF value in [exp(-τ_sc), 1].
    """
    nu = img_freq_to_angular(input_line_freq, focal_length)
    nu_norm = (nu / cutoff_freq).decompose().value  # type: ignore[operator]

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
    """Validate Kopeika aerosol parameters."""
    if scattering_optical_thickness < 0:
        raise ValueError(
            f"scattering_optical_thickness must be >= 0, "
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
