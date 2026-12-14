# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""
Atmospheric state — the two-axis (conditions × geometry) model shared by
the atmospheric MTF tiers (turbulence, aerosol) and, in the future, the
atmospheric radiometric tier.

- ``AtmosphericModel`` dataclass + ``AtmosphericConditions`` preset enum:
  what the atmosphere is doing (turbulence strength, aerosol load).
- ``AtmosphericGeometry`` dataclass + ``AtmosphericGeometryPreset`` enum:
  where the path goes (horizontal vs slant, length / max altitude, viewing
  direction, default zenith, default exposure).

The turbulence is weighted by the spherical wave from the object: a layer counts
most near the camera and least near the object. A camera on the ground looking up
at a star sees the full column; a satellite looking down sees little, since the
turbulence sits far from its lens. On a slant path, ``ViewDirection`` says which end
the camera is at. On a horizontal path, the object is at the end of the path.

The MTF builders, ``turbulence_mtf_from_model`` (in ``turbulence_mtf.py``) and
``aerosol_mtf_from_model`` (in ``aerosol_mtf.py``), take a model and a geometry and
call the ``MTF_Model_1D`` static methods in ``mtf.py``, which wrap the backend
functions. ``MTF_Model_1D.combined`` multiplies the results.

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

TDI note: use the *total* dwell ``T_total = N_TDI · τ_pixel`` (not the
per-stage time) when comparing against τ₀. Visible TDI almost always
falls in LE; LWIR TDI almost always falls in SE. The LE form already
captures tilt-drift-during-T_total as blur — don't add a separate
"atmospheric jitter" term on top.
"""

from dataclasses import dataclass, field
from enum import Enum
from itertools import pairwise
from typing import Callable, Optional

import numpy as np
from astropy.units import Quantity
from scipy.integrate import quad

from opticks import u, u_cy_count

# ---------------------------------------------------------------------------
# Enums
# ---------------------------------------------------------------------------


class PathType(Enum):
    """Atmospheric path geometry type."""

    HORIZONTAL = "horizontal"
    SLANT = "slant"

    def __str__(self):
        return self.value


class ViewDirection(Enum):
    """Which end of a slant path the camera is at.

    - ``UP`` — the camera is at the bottom of the path, looking up: a ground
      telescope at a star, a ground camera at an aircraft or a satellite. The path's
      ``max_altitude`` is the object's height, with ``None`` for an object at
      infinity.
    - ``DOWN`` — the camera is at the top of the path, looking down at the ground: a
      satellite, an aircraft or a drone. The path's ``max_altitude`` is the camera's
      height, and is required.
    """

    UP = "up"
    DOWN = "down"

    def __str__(self):
        return self.value


class ExposureType(Enum):
    """Turbulence exposure regime — selects long-exposure vs short-exposure
    Kolmogorov form.

    Pick based on the imager integration time ``T`` relative to the
    atmospheric coherence time τ₀, which scales as λ^(6/5) (≈ 5 ms in the
    visible, ≈ 180 ms in LWIR):

    - ``LONG`` — ``T ≫ τ₀``: time-average over many turbulence
      realisations; blur **and** tilt/wander captured.
    - ``SHORT`` — ``T ≲ τ₀``: single frozen realisation; tilt removed.

    See module docstring for the wavelength-dependent τ₀ guidance.
    """

    LONG = "long"
    SHORT = "short"

    def __str__(self):
        return self.value


# ---------------------------------------------------------------------------
# AtmosphericGeometry — dataclass + preset enum
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class AtmosphericGeometry:
    """Atmospheric path geometry.

    Stores where the path goes (horizontal vs slant, length / max altitude,
    viewing direction, default zenith, default exposure regime). Construction
    options:

    - direct: ``AtmosphericGeometry(path_type=…, …)``
    - sugar:  ``AtmosphericGeometry.horizontal(path_length=…)``
              ``AtmosphericGeometry.slant(max_altitude=…, zenith_angle=…, view=…)``
    - preset: ``AtmosphericGeometryPreset.SATELLITE_LEO_HIRES.geometry``

    On a ``SLANT`` path, ``max_altitude`` is the top of the path and ``view`` says
    which end the camera is at (see ``ViewDirection``). Looking up, ``max_altitude``
    is the object's height, with ``None`` for an object at infinity. Looking down,
    it is the camera's height, and is required. ``view`` applies to ``SLANT`` paths
    only; a ``HORIZONTAL`` path keeps the default.

    The ``default_exposure`` field follows the practical short/long
    rule: SHORT for snapshot scenarios where integration time is sub-ms
    (drone, ground-to-aircraft, LEO hi-res pushbroom), LONG for
    time-averaged stares (telescope, satellite lores, lab).
    """

    path_type: PathType
    path_length: Optional[Quantity] = None
    max_altitude: Optional[Quantity] = None
    default_zenith_angle: Quantity = field(default_factory=lambda: 0.0 * u.deg)
    default_exposure: ExposureType = ExposureType.LONG
    view: ViewDirection = ViewDirection.UP

    def __post_init__(self) -> None:
        if not isinstance(self.view, ViewDirection):
            raise ValueError(f"view must be a ViewDirection, got {self.view!r}.")
        if self.path_type is PathType.HORIZONTAL:
            self._check_horizontal()
        elif self.path_type is PathType.SLANT:
            self._check_slant()
        else:
            raise ValueError(f"Unknown path_type: {self.path_type}")

    def _check_horizontal(self) -> None:
        if self.path_length is None:
            raise ValueError("HORIZONTAL geometry requires path_length.")
        if not (self.path_length > 0):
            raise ValueError("path_length must be > 0.")
        if self.max_altitude is not None:
            raise ValueError("HORIZONTAL geometry must not set max_altitude.")
        if self.view is not ViewDirection.UP:
            raise ValueError(
                "view applies to SLANT geometry only; HORIZONTAL geometry "
                "keeps the default."
            )

    def _check_slant(self) -> None:
        if self.path_length is not None:
            raise ValueError(
                "SLANT geometry must not set path_length (use max_altitude instead)."
            )
        if self.max_altitude is not None and not (self.max_altitude > 0):
            raise ValueError("max_altitude must be > 0 if supplied.")
        if self.view is ViewDirection.DOWN and self.max_altitude is None:
            raise ValueError("Looking DOWN requires max_altitude, the camera's height.")

    @classmethod
    def horizontal(
        cls,
        path_length: Quantity,
        *,
        exposure: ExposureType = ExposureType.LONG,
    ) -> "AtmosphericGeometry":
        """Horizontal-path geometry (drone, lab, ground-level surveillance)."""
        return cls(
            path_type=PathType.HORIZONTAL,
            path_length=path_length,
            default_exposure=exposure,
        )

    @classmethod
    def slant(
        cls,
        *,
        max_altitude: Optional[Quantity] = None,
        zenith_angle: Quantity = 0.0 * u.deg,
        exposure: ExposureType = ExposureType.LONG,
        view: ViewDirection = ViewDirection.UP,
    ) -> "AtmosphericGeometry":
        """Slant-path geometry (telescope, satellite, ground-to-aircraft, drone).

        - ``view=UP`` (default), camera on the ground: ``max_altitude`` is the
          object's height. ``None`` is an object at infinity, a star (full column,
          plane wave). A finite altitude is a ground camera looking at an aircraft
          or a satellite.
        - ``view=DOWN``, camera at the top: ``max_altitude`` is the camera's height,
          and is required (satellite, aircraft or drone looking at the ground).

        ``zenith_angle`` is the path's angle from the vertical: from the zenith
        looking up, from the nadir looking down.
        """
        return cls(
            path_type=PathType.SLANT,
            max_altitude=max_altitude,
            default_zenith_angle=zenith_angle,
            default_exposure=exposure,
            view=view,
        )


class AtmosphericGeometryPreset(Enum):
    """Pre-configured ``AtmosphericGeometry`` instances for the common scenarios.

    Each preset is `(label, geometry)`. The default exposure on each entry
    encodes the typical integration regime for that scenario — see the
    module docstring for the practical short/long rule.

    The ``GND_TO_*`` presets are a ground camera looking up at an aircraft at
    ``max_altitude``. The ``SATELLITE_*`` presets look down from a nominal 500 km;
    pass ``max_altitude`` to the builders for another orbit.
    """

    LAB_TABLETOP = (
        "lab_tabletop",
        AtmosphericGeometry.horizontal(1 * u.m, exposure=ExposureType.LONG),
    )
    DRONE_SHORT_RANGE = (
        "drone_short_range",
        AtmosphericGeometry.horizontal(50 * u.m, exposure=ExposureType.SHORT),
    )
    DRONE_LONG_RANGE = (
        "drone_long_range",
        AtmosphericGeometry.horizontal(10 * u.km, exposure=ExposureType.LONG),
    )
    GROUND_TELESCOPE = (
        "ground_telescope",
        AtmosphericGeometry.slant(
            max_altitude=None, zenith_angle=0 * u.deg, exposure=ExposureType.LONG
        ),
    )
    GND_TO_LO_ALT = (
        "gnd_to_lo_alt",
        AtmosphericGeometry.slant(
            max_altitude=500 * u.m,
            zenith_angle=60 * u.deg,
            exposure=ExposureType.SHORT,
        ),
    )
    GND_TO_MID_ALT = (
        "gnd_to_mid_alt",
        AtmosphericGeometry.slant(
            max_altitude=3 * u.km,
            zenith_angle=45 * u.deg,
            exposure=ExposureType.SHORT,
        ),
    )
    GND_TO_HI_ALT = (
        "gnd_to_hi_alt",
        AtmosphericGeometry.slant(
            max_altitude=10 * u.km,
            zenith_angle=30 * u.deg,
            exposure=ExposureType.SHORT,
        ),
    )
    SATELLITE_LEO_HIRES = (
        "satellite_leo_hires",
        AtmosphericGeometry.slant(
            max_altitude=500 * u.km,
            zenith_angle=0 * u.deg,
            exposure=ExposureType.SHORT,
            view=ViewDirection.DOWN,
        ),
    )
    SATELLITE_LEO_LORES = (
        "satellite_leo_lores",
        AtmosphericGeometry.slant(
            max_altitude=500 * u.km,
            zenith_angle=0 * u.deg,
            exposure=ExposureType.LONG,
            view=ViewDirection.DOWN,
        ),
    )

    def __init__(self, label: str, geometry: AtmosphericGeometry) -> None:
        self.label = label
        self.geometry = geometry

    def __str__(self):
        return self.label


# ---------------------------------------------------------------------------
# State-physics helpers — r0 (Fried parameter) and τ_sc (aerosol thickness)
# ---------------------------------------------------------------------------


def r0_from_seeing(seeing: Quantity, wavelength: Quantity) -> Quantity:
    """Fried parameter from atmospheric seeing FWHM.

    ``r0 = 0.98 · λ / seeing_rad``

    Parameters
    ----------
    seeing : Quantity
        Atmospheric seeing FWHM (angle, e.g. arcsec).
    wavelength : Quantity
        Wavelength (length).

    Returns
    -------
    Quantity
        r0 in metres.
    """
    if not (seeing > 0):
        raise ValueError("Seeing must be > 0.")
    with u.set_enabled_equivalencies(u.dimensionless_angles()):
        return (0.98 * wavelength / seeing.to(u.rad)).to(u.m)  # type: ignore[operator]


def r0_from_horizontal_path(
    cn2: Quantity,
    path_length: Quantity,
    wavelength: Quantity,
    spherical_wave: bool = True,
) -> Quantity:
    """Fried parameter at the camera, for a uniform horizontal path.

    ``r0 = [0.423 · f · (2π/λ)² · Cn² · L]^(-3/5)``

    A scene point at the end of the path sends a spherical wave, so the turbulence
    is weighted by ``(s/L)^(5/3)``, with ``s`` the distance from the object, as on a
    slant path (see ``r0_from_hv_profile``). With an even Cn², the weight integrates
    to ``f = 3/8``, and r0 is ``(3/8)^(-3/5) ≈ 1.80`` times the plane-wave value.
    ``spherical_wave=False`` gives the plane wave, ``f = 1``: an object at infinity,
    such as a collimated beam.

    Parameters
    ----------
    cn2 : Quantity
        Refractive-index structure constant (m^(-2/3)).
    path_length : Quantity
        Path length (length).
    wavelength : Quantity
        Wavelength (length).
    spherical_wave : bool
        ``True`` (default) for an object at the end of the path, ``False`` for an
        object at infinity.

    Returns
    -------
    Quantity
        r0 in metres.
    """
    if not (cn2 > 0):
        raise ValueError("cn2 must be > 0.")
    if not (path_length > 0):
        raise ValueError("path_length must be > 0.")

    weight = 3.0 / 8.0 if spherical_wave else 1.0
    arg = 0.423 * weight * (2 * np.pi / wavelength) ** 2 * cn2 * path_length  # type: ignore[operator]
    return (arg.decompose() ** (-3.0 / 5.0)).to(u.m)  # type: ignore[operator]


def _hv_cn2_at_height(h_m: float, hv_a: float, hv_v: float) -> float:
    """Hufnagel-Valley Cn²(h) profile (raw float arithmetic, h in metres).

    ``Cn²(h) = 0.00594·(v/27)²·(h·1e-5)^10·exp(-h/1000)
             + 2.7e-16·exp(-h/1500)
             + A·exp(-h/100)``
    """
    return (
        0.00594 * (hv_v / 27.0) ** 2 * (h_m * 1e-5) ** 10 * np.exp(-h_m / 1000.0)
        + 2.7e-16 * np.exp(-h_m / 1500.0)
        + hv_a * np.exp(-h_m / 100.0)
    )


# Break points for the HV integral, in metres: around the ground term's 100 m scale
# height, the 1.5 km term, and the tropopause term, which peaks at 10 km. HV is below
# 1e-29 of its ground value at the 100 km top, so the column ends there.
_HV_BREAKS_M = (0.0, 20.0, 100.0, 300.0, 1e3, 3e3, 1e4, 2e4, 4e4, 1e5)
_HV_TOP_M = _HV_BREAKS_M[-1]


def _hv_weighted_integral(
    hv_a: float, hv_v: float, h_top_m: float, weight: Optional[Callable] = None
) -> float:
    """∫₀^h_top Cn²(h)·w(h) dh for the HV profile, in m^(1/3) (raw floats, SI).

    Taken in segments between the ``_HV_BREAKS_M`` break points, with an absolute
    tolerance of zero: the integrand is of order 1e-14, far below ``quad``'s default
    absolute tolerance, which would otherwise end the integration too early.
    ``weight=None`` is a weight of 1.
    """

    def integrand(h_m: float) -> float:
        cn2 = _hv_cn2_at_height(h_m, hv_a, hv_v)
        return cn2 if weight is None else cn2 * weight(h_m)

    h_top_m = min(h_top_m, _HV_TOP_M)
    edges = [0.0] + [b for b in _HV_BREAKS_M if 0.0 < b < h_top_m] + [h_top_m]
    return sum(
        quad(integrand, lo, hi, epsabs=0.0, epsrel=1e-10, limit=200)[0]
        for lo, hi in pairwise(edges)
    )


def r0_from_hv_profile(
    zenith_angle: Quantity,
    hv_a: Quantity,
    hv_v: Quantity,
    wavelength: Quantity,
    max_altitude: Optional[Quantity] = None,
    view: ViewDirection = ViewDirection.UP,
) -> Quantity:
    """Fried parameter at the camera, from a Hufnagel-Valley Cn² profile.

    ``r0 = [0.423 · (2π/λ)² · sec(ζ) · ∫₀^H Cn²(h)·w(h) dh]^(-3/5)``

    The weight ``w(h)`` follows the spherical wave from the object, so a layer
    counts most near the camera and least near the object (Beland, IR/EO Handbook
    vol. 2, Eqs. 2.136-2.138; Kopeika, *A System Engineering Approach to Imaging*,
    16.4). With ``H = max_altitude``, on a flat Earth:

    - looking up at an object at infinity (``max_altitude=None``, a star):
      ``w = 1``, the plane wave over the full column;
    - looking up from the ground at an object at ``H``: ``w = ((H − h)/H)^(5/3)``;
    - looking down from a camera at ``H`` at the ground: ``w = (h/H)^(5/3)``.

    The integral stops at 100 km, above which HV is negligible; a camera or object
    above 100 km enters through ``H`` in the weight only. The ``sec(ζ)`` factor
    gives the off-vertical scaling ``r0(ζ) = r0(0) · (cos ζ)^(3/5)``.

    Parameters
    ----------
    zenith_angle : Quantity
        The path's angle from the vertical (from the zenith looking up, from the
        nadir looking down). Must be < 80°.
    hv_a : Quantity
        Ground-level Cn² (HV ``A`` parameter, m^(-2/3)).
    hv_v : Quantity
        Upper-altitude wind speed (HV ``v`` parameter, m/s).
    wavelength : Quantity
        Wavelength (length).
    max_altitude : Quantity or None
        The top of the path. Looking up, the object's height, with ``None`` for an
        object at infinity (full column). Looking down, the camera's height,
        required.
    view : ViewDirection
        Which end of the path the camera is at; ``UP`` by default.

    Returns
    -------
    Quantity
        r0 in metres.
    """
    if not (0 <= zenith_angle < 80 * u.deg):
        raise ValueError("zenith_angle must be in [0°, 80°).")
    if not (hv_a > 0):
        raise ValueError("hv_a must be > 0.")
    if not (hv_v > 0):
        raise ValueError("hv_v must be > 0.")
    if not isinstance(view, ViewDirection):
        raise ValueError(f"view must be a ViewDirection, got {view!r}.")

    if max_altitude is not None and not (max_altitude > 0):
        raise ValueError("max_altitude must be > 0.")
    if view is ViewDirection.DOWN and max_altitude is None:
        raise ValueError("Looking DOWN requires max_altitude, the camera's height.")

    a = float(hv_a.to_value(u.m ** (-2 / 3)))  # type: ignore[arg-type]
    v = float(hv_v.to_value(u.m / u.s))  # type: ignore[arg-type]

    if max_altitude is None:
        # Object at infinity: plane wave over the full column.
        integral_val = _hv_weighted_integral(a, v, _HV_TOP_M)
    else:
        h_m = float(max_altitude.to_value(u.m))  # type: ignore[arg-type]

        def weight(h: float) -> float:
            # Distance from the object, as a fraction of the path, to the 5/3.
            s = (h_m - h) if view is ViewDirection.UP else h
            return (s / h_m) ** (5.0 / 3.0)

        integral_val = _hv_weighted_integral(a, v, h_m, weight)
    integral = integral_val * u.m ** (1 / 3)

    arg = (
        0.423 * (2 * np.pi / wavelength) ** 2 * (1.0 / np.cos(zenith_angle)) * integral  # type: ignore[operator]
    )
    return (arg.decompose() ** (-3.0 / 5.0)).to(u.m)  # type: ignore[operator]


def tau_from_visibility(
    visibility: Quantity,
    path_length: Quantity,
    wavelength: Quantity = 550 * u.nm,
    angstrom_exponent: float = 1.3,
    single_scatter_albedo: float = 0.95,
) -> float:
    """Scattering optical thickness from Koschmieder visibility.

    Koschmieder: ``β_ext(550 nm) = 3.912 / V``.
    Wavelength scaled via the Ångström law ``β(λ) = β(550)·(550/λ)^q``.
    Multiplied by ``single_scatter_albedo`` to convert τ_ext → τ_sc.

    Parameters
    ----------
    visibility : Quantity
        Meteorological visibility (length).
    path_length : Quantity
        Path length (length).
    wavelength : Quantity
        Wavelength (length); default 550 nm.
    angstrom_exponent : float
        Wavelength exponent (default 1.3 for continental aerosol).
        Valid for visible / NIR / SWIR where fine-mode aerosols dominate.
        In MWIR / LWIR the coarse mode (dust, sea-salt) takes over and
        ``q`` drops toward 0 (or below); the simple power law breaks down
        there, but aerosol-MTF contribution at those wavelengths is
        typically negligible compared to gas absorption anyway.
    single_scatter_albedo : float
        Single-scatter albedo ω₀ (default 0.95).

    Returns
    -------
    float
        Scattering optical thickness τ_sc.
    """
    if not (visibility > 0):
        raise ValueError("visibility must be > 0.")
    if not (path_length > 0):
        raise ValueError("path_length must be > 0.")

    wl_ratio = 550 * u.nm / wavelength
    tau_ext = 3.912 / visibility * path_length * wl_ratio**angstrom_exponent  # type: ignore[operator]
    return (tau_ext * single_scatter_albedo).decompose().value  # type: ignore[union-attr]


# ---------------------------------------------------------------------------
# AtmosphericModel — dataclass + conditions preset enum
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class AtmosphericModel:
    """Atmospheric state — turbulence + aerosol parameters.

    Stores the **physical cause** at the conditions level; r0 and τ are
    computed at use-time with the requested wavelength and geometry.

    Naming is generic so the upcoming radiometric tier can extend the
    same dataclass with absorption / phase-function / sun-angle fields
    without breaking MTF callers.
    """

    cn2_ground: Quantity  # m^(-2/3)
    hv_wind: Quantity  # m/s
    tau_sc_at_550nm: float  # zenith reference column
    nu_c: Quantity  # cycles/rad, Kopeika's practical cutoff f*; see aerosol_kopeika_mtf
    aerosol_scale_height: Quantity = field(default_factory=lambda: 1.5 * u.km)
    angstrom_exponent: float = 1.3
    single_scatter_albedo: float = 0.95

    # ---- constructors ----

    @classmethod
    def from_conditions(cls, conditions: "AtmosphericConditions") -> "AtmosphericModel":
        """Construct from a named conditions preset."""
        return conditions.model

    @classmethod
    def from_visibility(
        cls,
        visibility: Quantity,
        cn2_ground: Quantity,
        hv_wind: Quantity = 21 * u.m / u.s,
        nu_c: Quantity = 3e4 * u_cy_count / u.rad,
        aerosol_scale_height: Quantity = 1.5 * u.km,
        angstrom_exponent: float = 1.3,
        single_scatter_albedo: float = 0.95,
    ) -> "AtmosphericModel":
        """Construct from meteorological visibility and a turbulence cn2_ground.

        Translates ``visibility`` into ``tau_sc_at_550nm`` for an
        equivalent vertical column of length ``aerosol_scale_height``:
        ``τ_zenith = β_ext(550)·H_aer·ω₀``.
        """
        return cls(
            cn2_ground=cn2_ground,
            hv_wind=hv_wind,
            tau_sc_at_550nm=tau_from_visibility(
                visibility,
                path_length=aerosol_scale_height,
                wavelength=550 * u.nm,
                angstrom_exponent=angstrom_exponent,
                single_scatter_albedo=single_scatter_albedo,
            ),
            nu_c=nu_c,
            aerosol_scale_height=aerosol_scale_height,
            angstrom_exponent=angstrom_exponent,
            single_scatter_albedo=single_scatter_albedo,
        )

    # ---- physical resolvers ----

    def r0(
        self,
        geometry: AtmosphericGeometry,
        wavelength: Quantity,
        *,
        path_length: Optional[Quantity] = None,
        max_altitude: Optional[Quantity] = None,
        zenith_angle: Optional[Quantity] = None,
    ) -> Quantity:
        """Resolve r0 at the camera, at the requested wavelength and geometry.

        On a ``HORIZONTAL`` path, the object is at the end of the path and sends a
        spherical wave (see ``r0_from_horizontal_path``); ``path_length`` overrides
        the geometry's. On a ``SLANT`` path, the geometry's ``view`` sets the
        weighting along the path (see ``r0_from_hv_profile``); ``max_altitude`` and
        ``zenith_angle`` override the geometry's values.
        """
        if geometry.path_type is PathType.HORIZONTAL:
            if max_altitude is not None or zenith_angle is not None:
                raise ValueError(
                    "max_altitude / zenith_angle are not valid for HORIZONTAL geometry."
                )
            L = path_length if path_length is not None else geometry.path_length
            if L is None:
                raise ValueError(
                    "path_length must be provided for HORIZONTAL geometry."
                )
            return r0_from_horizontal_path(self.cn2_ground, L, wavelength)

        # SLANT
        if path_length is not None:
            raise ValueError("path_length is not valid for SLANT geometry.")
        zen = (
            zenith_angle if zenith_angle is not None else geometry.default_zenith_angle
        )
        h_max = max_altitude if max_altitude is not None else geometry.max_altitude
        return r0_from_hv_profile(
            zenith_angle=zen,
            hv_a=self.cn2_ground,
            hv_v=self.hv_wind,
            wavelength=wavelength,
            max_altitude=h_max,
            view=geometry.view,
        )

    def tau_sc(
        self,
        geometry: AtmosphericGeometry,
        wavelength: Quantity,
        *,
        path_length: Optional[Quantity] = None,
        max_altitude: Optional[Quantity] = None,
        zenith_angle: Optional[Quantity] = None,
    ) -> float:
        """Resolve aerosol scattering optical thickness at the requested
        wavelength and geometry.

        - HORIZONTAL: ``τ = τ_zenith · (L / H_aer) · (550/λ)^q`` (ground-level path).
        - SLANT (full column):  ``τ = τ_zenith · sec(ζ) · (550/λ)^q``.
        - SLANT (partial, max_altitude=Hac):
              ``τ = τ_zenith · sec(ζ) · (1 - exp(-Hac/H_aer)) · (550/λ)^q``.
        """
        wl_scale = (550 * u.nm / wavelength) ** self.angstrom_exponent  # type: ignore[operator]

        if geometry.path_type is PathType.HORIZONTAL:
            if max_altitude is not None or zenith_angle is not None:
                raise ValueError(
                    "max_altitude / zenith_angle are not valid for HORIZONTAL geometry."
                )
            L: Quantity = (
                path_length if path_length is not None else geometry.path_length
            )  # type: ignore[assignment]
            return (
                (self.tau_sc_at_550nm * L / self.aerosol_scale_height * wl_scale)
                .decompose()  # type: ignore[union-attr]
                .value  # type: ignore[union-attr]
            )

        # SLANT
        if path_length is not None:
            raise ValueError("path_length is not valid for SLANT geometry.")
        zen = (
            zenith_angle if zenith_angle is not None else geometry.default_zenith_angle
        )
        h_max = max_altitude if max_altitude is not None else geometry.max_altitude
        sec_z = float(1.0 / np.cos(zen))
        if h_max is None:
            partial_fraction = 1.0
        else:
            partial_fraction = 1.0 - np.exp(
                -(h_max / self.aerosol_scale_height).decompose().value
            )
        return (
            (self.tau_sc_at_550nm * sec_z * partial_fraction * wl_scale)
            .decompose()  # type: ignore[union-attr]
            .value  # type: ignore[union-attr]
        )


class AtmosphericConditions(Enum):
    """Pre-configured ``AtmosphericModel`` instances for typical conditions."""

    CLEAR_DRY = (
        "clear_dry",
        AtmosphericModel(
            cn2_ground=5e-15 * u.m ** (-2 / 3),
            hv_wind=15 * u.m / u.s,
            tau_sc_at_550nm=0.05,
            nu_c=5e4 * u_cy_count / u.rad,
        ),
    )
    STANDARD = (
        "standard",
        AtmosphericModel(
            cn2_ground=1.7e-14 * u.m ** (-2 / 3),
            hv_wind=21 * u.m / u.s,
            tau_sc_at_550nm=0.15,
            nu_c=3e4 * u_cy_count / u.rad,
        ),
    )
    SUNNY_DAYTIME = (
        "sunny_daytime",
        AtmosphericModel(
            cn2_ground=5e-14 * u.m ** (-2 / 3),
            hv_wind=21 * u.m / u.s,
            tau_sc_at_550nm=0.10,
            nu_c=5e4 * u_cy_count / u.rad,
        ),
    )
    HAZY = (
        "hazy",
        AtmosphericModel(
            cn2_ground=1.7e-14 * u.m ** (-2 / 3),
            hv_wind=21 * u.m / u.s,
            tau_sc_at_550nm=0.50,
            nu_c=1.5e4 * u_cy_count / u.rad,
        ),
    )
    FOGGY = (
        "foggy",
        AtmosphericModel(
            cn2_ground=5e-15 * u.m ** (-2 / 3),
            hv_wind=10 * u.m / u.s,
            tau_sc_at_550nm=2.0,
            nu_c=5e3 * u_cy_count / u.rad,
        ),
    )

    def __init__(self, label: str, model: AtmosphericModel) -> None:
        self.label = label
        self.model = model

    def __str__(self):
        return self.label
