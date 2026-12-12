# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""
Shared sanity-check helpers for the MTF model code.

Three patterns are consolidated here:

- ``strip_freq_unit`` — turns a frequency into a plain number in cycles per
  mm (or per rad), refusing astropy's ``u.cy``, which is an angle (2π rad),
  not a count. Every MTF kernel that strips a frequency's unit goes through
  it, so a frequency in ``u.cy / u.mm`` raises instead of coming out 2π
  times too large.
- ``reject_unused_params`` — guards against caller-supplied keyword
  parameters that the chosen model / kernel / preset does not actually
  use. Used by ``validate_*_params`` functions and preset overrides.
- ``check_mtf_below_unity`` / ``check_mtf_nonneg`` — atomic output
  sanity checks composed at call sites. Passive (detector / optics)
  MTF stages call both; processing-stage MTF (resampling kernels with
  edge-boost behaviour like Bicubic / Lanczos) calls only the
  non-negativity primitive.

Each primitive treats non-finite values (NaN, ±Inf) as failures, so
silent NaN propagation is not possible.
"""

from collections.abc import Iterable, Mapping

import numpy as np
from astropy.units import Quantity
from numpy.typing import NDArray

from opticks import u, u_cy_count


def strip_freq_unit(freq: Quantity, per: u.UnitBase) -> float | NDArray[np.float64]:
    """Return a frequency as a plain number of cycles per ``per``.

    ``per`` is ``u.mm`` for an image-plane frequency and ``u.rad`` for an angular
    one. The frequency may be in ``u_cy_count`` over any unit convertible to ``per``
    (cycles/mm, cycles/µm, cycles/mrad and so on), or in plain ``1 / per``.

    astropy's ``u.cy`` is an angle, 2π rad, not a count of cycles, so a frequency in
    ``u.cy / u.mm`` would come out 2π times too large. It is refused, as is any other
    unit that is not cycles or 1 per ``per``.

    Parameters
    ----------
    freq : Quantity
        Frequency, scalar or array.
    per : UnitBase
        The unit the frequency is per, ``u.mm`` or ``u.rad``.

    Returns
    -------
    float | NDArray[np.float64]
        The frequency in cycles per ``per``.

    Raises
    ------
    astropy.units.UnitConversionError
        If the unit is neither cycles nor 1 per ``per``. It is a ``ValueError``.
    """
    freq = Quantity(freq)
    for unit in (u_cy_count / per, 1 / per):
        try:
            return freq.to(unit).value
        except u.UnitConversionError:
            pass
    raise u.UnitConversionError(
        f"Frequency unit '{freq.unit}' is neither cycles nor 1 per {per}. "
        "astropy's u.cy is an angle (2π rad), not a count of cycles: use opticks' "
        "u_cy_count instead (from opticks import u_cy_count), as in "
        "10 * u_cy_count / u.mm."
    )


def img_freq_to_angular(
    spatial_freq: Quantity,
    focal_length: Quantity,
) -> Quantity:
    """Convert image-plane spatial frequency to angular frequency.

    ``ν_angular [cycles/rad] = f [cycles/mm] · F``

    Parameters
    ----------
    spatial_freq : Quantity
        Image-plane spatial frequency (cycles/mm or 1/mm; see
        :func:`strip_freq_unit`, which refuses astropy's ``u.cy``).
    focal_length : Quantity
        System focal length (length).

    Returns
    -------
    Quantity
        Angular frequency in cycles/rad.
    """
    freq_cy_mm = strip_freq_unit(spatial_freq, u.mm)
    return freq_cy_mm * focal_length.to(u.mm).value * u_cy_count / u.rad


def angular_freq_to_img(
    angular_freq: Quantity,
    focal_length: Quantity,
) -> Quantity:
    """Convert angular frequency to image-plane spatial frequency.

    ``f [cycles/mm] = ν_angular [cycles/rad] / F``

    Parameters
    ----------
    angular_freq : Quantity
        Angular frequency (cycles/rad or equivalent).
    focal_length : Quantity
        System focal length (length).

    Returns
    -------
    Quantity
        Image-plane spatial frequency in cycles/mm.
    """
    return (angular_freq / focal_length).to(u_cy_count / u.rad / u.mm) * u.rad  # type: ignore[operator]


def reject_unused_params(
    supplied: Mapping[str, object],
    required: Iterable[str],
    *,
    model_name: str,
) -> None:
    """Raise ``ValueError`` if any supplied parameter is not in ``required``.

    Parameters supplied as ``None`` are ignored (treated as "not supplied").

    Parameters
    ----------
    supplied : Mapping[str, object]
        Mapping from parameter name to caller-supplied value.
    required : Iterable[str]
        Names of parameters the chosen model / kernel / preset accepts.
    model_name : str
        Human-readable identifier of the model / kernel / preset, used in
        the error message (e.g. ``f"model {model}"``).
    """
    required_set = required if isinstance(required, (set, frozenset)) else set(required)
    for name, value in supplied.items():
        if value is not None and name not in required_set:
            raise ValueError(
                f"Parameter '{name}' is not used by {model_name}. "
                f"Remove it or choose a different model."
            )


def check_mtf_below_unity(
    values: float | NDArray[np.float64],
    model_name: str,
) -> None:
    """Raise ``ValueError`` if any MTF value exceeds 1 (or is non-finite).

    Use for passive MTF stages where ``MTF > 1`` is unphysical (detector,
    optics). For processing-stage MTF that legitimately exceeds 1 (e.g.
    Bicubic / Lanczos edge-boost), call only :func:`check_mtf_nonneg`.

    Parameters
    ----------
    values : float | NDArray[np.float64]
        MTF value(s) to check (scalar or array).
    model_name : str
        Identifier of the MTF model, used in the error message.
    """
    arr = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"MTF contains non-finite values for '{model_name}'.")
    if np.any(arr > 1.0):
        raise ValueError(
            f"MTF exceeds 1 for '{model_name}': max={float(np.max(arr)):.6g}. "
            f"Check physical parameters."
        )


def check_mtf_nonneg(
    values: float | NDArray[np.float64],
    model_name: str,
) -> None:
    """Raise ``ValueError`` if any MTF value is negative (or is non-finite).

    Parameters
    ----------
    values : float | NDArray[np.float64]
        MTF value(s) to check (scalar or array).
    model_name : str
        Identifier of the MTF model, used in the error message.
    """
    arr = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"MTF contains non-finite values for '{model_name}'.")
    if np.any(arr < 0.0):
        raise ValueError(
            f"MTF has negative values for '{model_name}': "
            f"min={float(np.min(arr)):.6g}. Check physical parameters."
        )
