# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""
Atmospheric turbulence MTF models — Kolmogorov long/short-exposure backends,
Fried-parameter helpers, and the turbulence validator.

Long-exposure vs short-exposure (practical guidance)
----------------------------------------------------
Pick LE if the imager integration time ``T`` is much greater than the
atmospheric coherence time τ₀, otherwise SE. **τ₀ is wavelength-dependent**
(τ₀ ∝ λ^(6/5)) — there is no fixed millisecond cutoff. Rough guidance:

- Visible / VNIR  (~0.5 µm): τ₀ ≈ 5 ms → LE for almost any sensible dwell.
- SWIR            (~1.5 µm): τ₀ ≈ 20 ms.
- MWIR            (~4 µm):   τ₀ ≈ 60 ms — the genuine grey zone.
- LWIR            (~10 µm):  τ₀ ≈ 180 ms → SE for typical TDI dwells.

See the user docs for the full table and the τ₀ ∝ λ^(6/5) derivation.

Unit-handling note
------------------
Image-plane frequency ``f`` (cycles/mm) and focal length ``F`` (length)
multiply to give the angular frequency in cycles/rad. ``u_cy_count`` is a
pure dimensionless counting unit (1 cycle = 1, not 2π rad). Frequencies are
turned into plain numbers by ``strip_freq_unit``, which also takes plain
``1/mm`` and refuses astropy's ``u.cy`` (2π rad), so no 2π artefact can
slip in.
"""

from typing import Optional

import numpy as np
from astropy.units import Quantity
from numpy.typing import NDArray

from opticks import u
from opticks.contrast_model.atmospheric_model import (
    AtmosphericGeometry,
    AtmosphericModel,
    ExposureType,
)
from opticks.contrast_model.mtf_utils import (
    check_mtf_below_unity,
    check_mtf_nonneg,
    img_freq_to_angular,
    reject_unused_params,
    strip_freq_unit,
)

# ---------------------------------------------------------------------------
# Backend MTF functions
# ---------------------------------------------------------------------------


def long_exposure_turbulence_mtf(
    input_line_freq: Quantity,
    r0: Quantity,
    wavelength: Quantity,
    focal_length: Quantity,
) -> float | NDArray[np.float64]:
    """Long-exposure Kolmogorov turbulence MTF (Fried 1966).

    ``MTF(f) = exp[-3.44 · (λ · f · F / r0)^(5/3)]``

    The argument ``λ · f · F`` converts image-plane spatial frequency
    (cycles/mm) into angular frequency (cycles/rad) via the focal length.

    **When to use the long-exposure form**: integration time
    ``T ≫ τ₀`` (atmospheric coherence time). τ₀ is wavelength-dependent
    (∝ λ^(6/5)) — see module docstring; safe LE territory typically means
    ``T ≳ 10 ms`` in the visible, but ``T ≳ 0.5 s`` in LWIR. The image is
    a time-average over many turbulence realisations and captures both
    blur and image-wander.

    Parameters
    ----------
    input_line_freq : Quantity
        Image-plane spatial frequency (cycles/mm or equivalent).
    r0 : Quantity
        Fried's coherence length (length).
    wavelength : Quantity
        Wavelength (length).
    focal_length : Quantity
        System focal length (length).

    Returns
    -------
    float | NDArray[np.float64]
        MTF value in [0, 1].
    """
    nu = strip_freq_unit(img_freq_to_angular(input_line_freq, focal_length), u.rad)
    x = nu * (wavelength / r0).to(u.one).value

    mtf = np.exp(-3.44 * x ** (5.0 / 3.0))

    check_mtf_below_unity(mtf, "long-exposure turbulence")
    check_mtf_nonneg(mtf, "long-exposure turbulence")

    scalar_input = np.ndim(input_line_freq) == 0
    return float(mtf) if scalar_input else mtf


def short_exposure_turbulence_mtf(
    input_line_freq: Quantity,
    r0: Quantity,
    wavelength: Quantity,
    focal_length: Quantity,
    aperture_diameter: Quantity,
    tilt_correction: float = 1.0,
) -> float | NDArray[np.float64]:
    """Short-exposure (tilt-removed) Kolmogorov turbulence MTF (Fried 1966).

    ``MTF(f) = exp{-3.44 · x^(5/3) · [1 - α · (λ·f·F / D)^(1/3)]}``
    with ``x = λ·f·F/r0``, below the optics cutoff ``λ·f·F/D = 1``, and 0 at and
    above it.

    Fried's bracket ``1 - α·(λ·f·F/D)^(1/3)`` reaches 0 at the cutoff for ``α = 1``
    and turns negative past it, where the formula would grow without bound. The
    optics pass nothing there, so the MTF is set to 0. Below the cutoff it stays in
    [0, 1].

    Fried's form is an approximation: against the exact mean OTF of tilt-removed
    short exposures, it is too low at mid frequencies (up to 3 times for
    ``D/r0 = 5``), and it rises falsely back towards 1 as it nears the cutoff, where
    its bracket goes to 0 (by a factor of 200 between 0.6 and 0.97 of the cutoff for
    ``D/r0 = 10``). Both matter only where the MTF is already small.

    **When to use the short-exposure form**: integration time
    ``T ≲ τ₀`` (atmospheric coherence time). τ₀ is wavelength-dependent
    (∝ λ^(6/5)) — see module docstring; ``T ≲ a few ms`` is SE in the
    visible, but most thermal-band imaging up to ~50–200 ms is also SE.
    A single "frozen" turbulence realisation is captured; image-wander
    (tilt) is removed by the empirical bracket, leaving only the
    higher-order blur. Pair with a separate jitter / registration MTF
    that accounts for the tilt component at the system level.

    The ``α`` (``tilt_correction``) factor distinguishes propagation
    regimes:

    - ``α = 1.0`` (default) — **near-field**: imaging path is short
      compared to the Fresnel scale ``r_F = √(λ·L)`` of dominant
      turbulence cells. Visual cue: target shows blur and image-wander
      but no twinkling. Covers nearly all ground-based optical
      systems (drone short range, telescope speckle, satellite to
      ground).
    - ``α = 0.5`` — **far-field**: very long propagation through strong
      turbulence (path L ≳ r0² / λ). Visual cue: target visibly
      twinkles / scintillates. Typical for ground-to-aircraft at >10 km
      range over heated ground.

    Parameters
    ----------
    input_line_freq : Quantity
        Image-plane spatial frequency.
    r0 : Quantity
        Fried's coherence length.
    wavelength : Quantity
        Wavelength.
    focal_length : Quantity
        System focal length.
    aperture_diameter : Quantity
        Entrance pupil / aperture diameter.
    tilt_correction : float
        ``α`` factor: 1.0 near-field (default), 0.5 far-field.

    Returns
    -------
    float | NDArray[np.float64]
        MTF value in [0, 1]; 0 at and above the optics cutoff ``D/λ``.
    """
    nu = strip_freq_unit(img_freq_to_angular(input_line_freq, focal_length), u.rad)
    x = nu * (wavelength / r0).to(u.one).value
    y = nu * (wavelength / aperture_diameter).to(u.one).value

    # Clipped at 0 so the exponent stays finite past the cutoff, where the MTF is
    # set to 0 anyway.
    bracket = np.clip(1.0 - tilt_correction * y ** (1.0 / 3.0), 0.0, None)
    mtf = np.where(y < 1.0, np.exp(-3.44 * x ** (5.0 / 3.0) * bracket), 0.0)

    check_mtf_below_unity(mtf, "short-exposure turbulence")
    check_mtf_nonneg(mtf, "short-exposure turbulence")

    scalar_input = np.ndim(input_line_freq) == 0
    return float(mtf) if scalar_input else mtf


# ---------------------------------------------------------------------------
# Validator
# ---------------------------------------------------------------------------


def validate_turbulence_params(
    exposure: ExposureType,
    aperture_diameter: Optional[Quantity],
    tilt_correction: Optional[float],
) -> None:
    """Validate that supplied/missing parameters match the chosen exposure.

    SHORT exposure requires ``aperture_diameter``; LONG exposure forbids it.
    ``tilt_correction`` is only meaningful for SHORT.
    """
    supplied = {
        "aperture_diameter": aperture_diameter,
        "tilt_correction": tilt_correction,
    }
    required = (
        {"aperture_diameter", "tilt_correction"}
        if exposure is ExposureType.SHORT
        else set()
    )
    reject_unused_params(supplied, required, model_name=f"exposure {exposure}")

    if exposure is ExposureType.SHORT and aperture_diameter is None:
        raise ValueError(
            "aperture_diameter is required for short-exposure turbulence MTF."
        )

    if tilt_correction is not None and not (0.0 <= tilt_correction <= 1.0):
        raise ValueError(
            f"tilt_correction must be in [0.0, 1.0], got {tilt_correction}."
        )


# ---------------------------------------------------------------------------
# High-level builder — assembles MTF from AtmosphericModel + geometry
# ---------------------------------------------------------------------------


def turbulence_mtf_from_model(
    model: AtmosphericModel,
    geometry: AtmosphericGeometry,
    wavelength: Quantity,
    focal_length: Quantity,
    aperture_diameter: Optional[Quantity] = None,
    *,
    exposure: Optional[ExposureType] = None,
    tilt_correction: float = 1.0,
    path_length: Optional[Quantity] = None,
    max_altitude: Optional[Quantity] = None,
    zenith_angle: Optional[Quantity] = None,
):
    """Build the turbulence MTF for ``model`` + ``geometry``.

    ``exposure`` defaults to ``geometry.default_exposure``; pass explicitly
    to override (e.g. force LE on a SE-default geometry when integrating
    > τ₀). See the module docstring for the long/short selection rule.
    """
    from opticks.contrast_model.mtf import MTF_Model_1D

    chosen_exposure = exposure if exposure is not None else geometry.default_exposure
    validate_turbulence_params(
        chosen_exposure,
        aperture_diameter,
        tilt_correction if chosen_exposure is ExposureType.SHORT else None,
    )

    r0_val = model.r0(
        geometry,
        wavelength,
        path_length=path_length,
        max_altitude=max_altitude,
        zenith_angle=zenith_angle,
    )

    if chosen_exposure is ExposureType.LONG:
        return MTF_Model_1D.long_exposure_turbulence(r0_val, wavelength, focal_length)
    return MTF_Model_1D.short_exposure_turbulence(
        r0_val,
        wavelength,
        focal_length,
        aperture_diameter,  # type: ignore[arg-type]
        tilt_correction=tilt_correction,
    )
