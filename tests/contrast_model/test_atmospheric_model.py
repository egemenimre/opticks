# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
"""Tests for AtmosphericModel, AtmosphericGeometry, and conditions presets."""

import numpy as np
import pytest
from astropy.units import Quantity
from astropy.units import isclose as qty_isclose
from scipy.integrate import quad
from scipy.special import gamma, gammainc

from opticks import u, u_cy_count
from opticks.contrast_model.aerosol_mtf import aerosol_mtf_from_model
from opticks.contrast_model.atmospheric_model import (
    AtmosphericConditions,
    AtmosphericGeometry,
    AtmosphericGeometryPreset,
    AtmosphericModel,
    ExposureType,
    PathType,
    ViewDirection,
    r0_from_horizontal_path,
    r0_from_hv_profile,
    r0_from_seeing,
    tau_from_visibility,
)
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.contrast_model.turbulence_mtf import turbulence_mtf_from_model

# HV 5/7 (the STANDARD conditions), in SI and as Quantities
HV_A_SI = 1.7e-14
HV_V_SI = 21.0
HV_A = HV_A_SI * u.m ** (-2 / 3)
HV_V = HV_V_SI * u.m / u.s

# ---------------------------------------------------------------------------
# Closed forms of the HV integral, independent of the code under test
# ---------------------------------------------------------------------------


def _hv_terms(hv_a: float, hv_v: float) -> list[tuple[float, float, float]]:
    """HV Cn²(h) as a sum of c·hⁿ·exp(−h/s) terms, as (c, n, s) in SI."""
    return [
        (0.00594 * (hv_v / 27.0) ** 2 * 1e-50, 10.0, 1000.0),
        (2.7e-16, 0.0, 1500.0),
        (hv_a, 0.0, 100.0),
    ]


def _closed_full_column(hv_a: float, hv_v: float) -> float:
    """∫₀^∞ Cn²(h) dh = Σ c·s^(n+1)·Γ(n+1)."""
    return sum(c * s ** (n + 1) * gamma(n + 1) for c, n, s in _hv_terms(hv_a, hv_v))


def _closed_down(hv_a: float, hv_v: float, h_cam: float) -> float:
    """∫₀^H Cn²(h)·(h/H)^(5/3) dh = Σ c·H^(−5/3)·s^(n+8/3)·γ(n+8/3, H/s)."""
    return sum(
        c
        * h_cam ** (-5 / 3)
        * s ** (n + 8 / 3)
        * gamma(n + 8 / 3)
        * gammainc(n + 8 / 3, h_cam / s)
        for c, n, s in _hv_terms(hv_a, hv_v)
    )


def _r0_from_integral(integral: float, wavelength_m: float, zenith_rad: float = 0.0):
    """r0 = [0.423·k²·sec(ζ)·∫Cn²·w dh]^(−3/5), in metres."""
    k = 2 * np.pi / wavelength_m
    return (0.423 * k**2 * integral / np.cos(zenith_rad)) ** (-3 / 5)


# ---------------------------------------------------------------------------
# AtmosphericGeometry
# ---------------------------------------------------------------------------


class TestAtmosphericGeometry:
    def test_horizontal_requires_path_length(self):
        with pytest.raises(ValueError, match="path_length"):
            AtmosphericGeometry(path_type=PathType.HORIZONTAL)

    def test_horizontal_forbids_max_altitude(self):
        with pytest.raises(ValueError, match="max_altitude"):
            AtmosphericGeometry(
                path_type=PathType.HORIZONTAL,
                path_length=100 * u.m,
                max_altitude=1 * u.km,
            )

    def test_slant_forbids_path_length(self):
        with pytest.raises(ValueError, match="path_length"):
            AtmosphericGeometry(
                path_type=PathType.SLANT,
                path_length=100 * u.m,
            )

    def test_horizontal_classmethod(self):
        geom = AtmosphericGeometry.horizontal(200 * u.m)
        assert geom.path_type is PathType.HORIZONTAL
        assert qty_isclose(geom.path_length, 200 * u.m)

    def test_slant_classmethod_full_column(self):
        geom = AtmosphericGeometry.slant()
        assert geom.path_type is PathType.SLANT
        assert geom.max_altitude is None

    def test_slant_classmethod_partial(self):
        geom = AtmosphericGeometry.slant(max_altitude=5 * u.km, zenith_angle=30 * u.deg)
        assert qty_isclose(geom.max_altitude, 5 * u.km)
        assert qty_isclose(geom.default_zenith_angle, 30 * u.deg)

    def test_presets_are_valid(self):
        """All geometry presets can be constructed without raising."""
        for preset in AtmosphericGeometryPreset:
            assert isinstance(preset.geometry, AtmosphericGeometry)

    # ---- viewing direction ----

    def test_slant_default_view_is_up(self):
        assert AtmosphericGeometry.slant().view is ViewDirection.UP

    def test_slant_down(self):
        geom = AtmosphericGeometry.slant(
            max_altitude=600 * u.km, view=ViewDirection.DOWN
        )
        assert geom.view is ViewDirection.DOWN
        assert qty_isclose(geom.max_altitude, 600 * u.km)

    def test_slant_down_requires_max_altitude(self):
        with pytest.raises(ValueError, match="camera's height"):
            AtmosphericGeometry.slant(view=ViewDirection.DOWN)

    def test_horizontal_forbids_view_down(self):
        with pytest.raises(ValueError, match="view applies to SLANT"):
            AtmosphericGeometry(
                path_type=PathType.HORIZONTAL,
                path_length=100 * u.m,
                view=ViewDirection.DOWN,
            )

    def test_view_must_be_enum(self):
        with pytest.raises(ValueError, match="ViewDirection"):
            AtmosphericGeometry.slant(max_altitude=1 * u.km, view="down")  # type: ignore[arg-type]

    def test_satellite_presets_look_down_from_500km(self):
        for preset in (
            AtmosphericGeometryPreset.SATELLITE_LEO_HIRES,
            AtmosphericGeometryPreset.SATELLITE_LEO_LORES,
        ):
            assert preset.geometry.view is ViewDirection.DOWN
            assert qty_isclose(preset.geometry.max_altitude, 500 * u.km)

    def test_ground_presets_look_up(self):
        for preset in (
            AtmosphericGeometryPreset.GROUND_TELESCOPE,
            AtmosphericGeometryPreset.GND_TO_LO_ALT,
            AtmosphericGeometryPreset.GND_TO_MID_ALT,
            AtmosphericGeometryPreset.GND_TO_HI_ALT,
        ):
            assert preset.geometry.view is ViewDirection.UP


# ---------------------------------------------------------------------------
# AtmosphericModel — conditions, tau_sc, r0, turbulence_mtf, combined_mtf
# ---------------------------------------------------------------------------


class TestAtmosphericModel:
    wl: Quantity = 550 * u.nm  # type: ignore[assignment]
    F: Quantity = 1.5 * u.m  # type: ignore[assignment]
    D: Quantity = 0.3 * u.m  # type: ignore[assignment]

    @pytest.fixture(scope="class")
    def standard(self) -> AtmosphericModel:
        return AtmosphericModel.from_conditions(AtmosphericConditions.STANDARD)

    def test_from_conditions_returns_model(self, standard):
        assert isinstance(standard, AtmosphericModel)

    # ---- tau_sc ----

    def test_tau_sc_horizontal_proportional_to_length(self, standard):
        """τ_sc ∝ L for horizontal geometry."""
        geom_100 = AtmosphericGeometry.horizontal(100 * u.m)
        geom_200 = AtmosphericGeometry.horizontal(200 * u.m)
        tau_100 = standard.tau_sc(geom_100, self.wl)
        tau_200 = standard.tau_sc(geom_200, self.wl)
        assert tau_200 == pytest.approx(2 * tau_100, rel=1e-9)

    def test_tau_sc_slant_full_column_vs_partial(self, standard):
        """Full column tau > partial-column tau for SLANT geometry."""
        geom_full = AtmosphericGeometry.slant()
        geom_part = AtmosphericGeometry.slant(max_altitude=2 * u.km)
        tau_full = standard.tau_sc(geom_full, self.wl)
        tau_part = standard.tau_sc(geom_part, self.wl)
        assert tau_full > tau_part

    def test_tau_sc_wavelength_scaling(self, standard):
        """τ_sc scales as (550/λ)^q (Ångström law)."""
        geom = AtmosphericGeometry.slant()
        tau_550 = standard.tau_sc(geom, 550 * u.nm)
        tau_1100 = standard.tau_sc(geom, 1100 * u.nm)
        expected_ratio = (550 / 1100) ** (-standard.angstrom_exponent)
        assert tau_550 / tau_1100 == pytest.approx(expected_ratio, rel=1e-6)

    # ---- r0 ----

    def test_r0_horizontal_decreases_with_cn2(self):
        """Higher Cn² → smaller r0."""
        geom = AtmosphericGeometry.horizontal(1 * u.km)
        r0_weak = AtmosphericConditions.CLEAR_DRY.model.r0(geom, self.wl)
        r0_strong = AtmosphericConditions.SUNNY_DAYTIME.model.r0(geom, self.wl)
        assert r0_weak > r0_strong

    def test_r0_horizontal_is_spherical_wave(self, standard):
        """A horizontal geometry gives the spherical-wave r0, 1.801 times the plane
        wave's, and path_length overrides the geometry's."""
        geom = AtmosphericGeometry.horizontal(1 * u.km)
        r0 = standard.r0(geom, self.wl, path_length=2 * u.km)
        r0_plane = r0_from_horizontal_path(
            standard.cn2_ground, 2 * u.km, self.wl, spherical_wave=False
        )
        assert qty_isclose(r0, r0_plane * (3 / 8) ** (-3 / 5), rtol=1e-9)

    def test_r0_slant_zenith_override(self, standard):
        """Overriding zenith_angle changes r0 per the cos^(3/5) law."""
        geom = AtmosphericGeometry.slant()
        r0_zen = standard.r0(geom, self.wl, zenith_angle=0 * u.deg)
        r0_off = standard.r0(geom, self.wl, zenith_angle=30 * u.deg)
        expected = r0_zen * np.cos(30 * u.deg) ** (3.0 / 5.0)
        assert qty_isclose(r0_off, expected, rtol=1e-3)

    def test_r0_satellite_preset_looks_down(self, standard):
        """The satellite preset gives the downward r0 from 500 km, in closed form."""
        geom = AtmosphericGeometryPreset.SATELLITE_LEO_HIRES.geometry
        r0 = standard.r0(geom, self.wl)
        expected = _r0_from_integral(_closed_down(HV_A_SI, HV_V_SI, 500e3), 550e-9)
        assert qty_isclose(r0, expected * u.m, rtol=1e-4)
        assert qty_isclose(r0, 12.3 * u.m, rtol=5e-3)

    def test_r0_satellite_preset_altitude_override(self, standard):
        """Overriding max_altitude moves the camera: 694 km gives 17.1 m."""
        geom = AtmosphericGeometryPreset.SATELLITE_LEO_LORES.geometry
        r0 = standard.r0(geom, self.wl, max_altitude=694 * u.km)
        assert qty_isclose(r0, 17.1 * u.m, rtol=5e-3)

    def test_tau_sc_satellite_preset_is_full_column(self, standard):
        """At 500 km the aerosol column is complete: τ_sc is the zenith value."""
        geom = AtmosphericGeometryPreset.SATELLITE_LEO_HIRES.geometry
        tau = standard.tau_sc(geom, 550 * u.nm)
        assert tau == pytest.approx(standard.tau_sc_at_550nm, rel=1e-12)

    @pytest.mark.parametrize(
        ("preset", "aperture", "low", "high"),
        [
            (AtmosphericGeometryPreset.SATELLITE_LEO_LORES, None, 0.98, 0.99),
            (AtmosphericGeometryPreset.SATELLITE_LEO_HIRES, 0.9 * u.m, 0.99, 1.0),
        ],
    )
    def test_satellite_turbulence_at_nyquist_is_small(
        self, standard, preset, aperture, low, high
    ):
        """A 30 cm GSD satellite looking down keeps a small turbulence term at Nyquist.

        500 km, D 0.9 m, F 10 m, 6 µm pixels, 550 nm: about 0.986 for the long
        exposure (LORES) and 0.997 for the short (HIRES). Looking up the full column,
        as before the viewing direction, gave 5e-42 and 5e-9.
        """
        mtf = turbulence_mtf_from_model(
            standard, preset.geometry, self.wl, 10 * u.m, aperture_diameter=aperture
        )
        nyquist = 1 / (2 * 6e-3) * u_cy_count / u.mm  # 1 / (2 × 6 µm)
        assert low < mtf.mtf_value(nyquist) < high

    # ---- turbulence_mtf_from_model ----

    def test_turbulence_mtf_le_dc_is_one(self, standard):
        geom = AtmosphericGeometry.slant(exposure=ExposureType.LONG)
        mtf = turbulence_mtf_from_model(standard, geom, self.wl, self.F)
        assert mtf.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0, abs=1e-9)

    def test_turbulence_mtf_se_dc_is_one(self, standard):
        geom = AtmosphericGeometry.slant(exposure=ExposureType.SHORT)
        mtf = turbulence_mtf_from_model(
            standard, geom, self.wl, self.F, aperture_diameter=self.D
        )
        assert mtf.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0, abs=1e-9)

    def test_turbulence_mtf_preset_geometry(self, standard):
        """SATELLITE_LEO_LORES (LE default) gives a working MTF."""
        mtf = turbulence_mtf_from_model(
            standard,
            AtmosphericGeometryPreset.SATELLITE_LEO_LORES.geometry,
            self.wl,
            self.F,
        )
        val = mtf.mtf_value(30 * u_cy_count / u.mm)
        assert 0.0 < val <= 1.0

    # ---- aerosol_mtf_from_model ----

    def test_aerosol_mtf_dc_is_one(self, standard):
        mtf = aerosol_mtf_from_model(
            standard,
            AtmosphericGeometryPreset.SATELLITE_LEO_LORES.geometry,
            self.wl,
            self.F,
        )
        assert mtf.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0, abs=1e-9)

    # ---- combined (user composes via MTF_Model_1D.combined) ----

    def test_combined_mtf_le_is_less_than_components(self, standard):
        """Combined MTF ≤ each individual component at a non-zero frequency."""
        geom = AtmosphericGeometry.slant()
        freq = 30 * u_cy_count / u.mm
        turb = turbulence_mtf_from_model(standard, geom, self.wl, self.F)
        aer = aerosol_mtf_from_model(standard, geom, self.wl, self.F)
        combined = MTF_Model_1D.combined(turb, aer)

        v_t = turb.mtf_value(freq)
        v_a = aer.mtf_value(freq)
        v_c = combined.mtf_value(freq)
        assert v_c <= v_t + 1e-12
        assert v_c <= v_a + 1e-12

    def test_combined_mtf_from_conditions_preset_matrix(self):
        """Spot-check: several conditions × geometry preset combinations produce valid MTF."""
        freq = 30 * u_cy_count / u.mm
        combos = [
            (
                AtmosphericConditions.CLEAR_DRY,
                AtmosphericGeometryPreset.DRONE_LONG_RANGE,
            ),
            (AtmosphericConditions.HAZY, AtmosphericGeometryPreset.SATELLITE_LEO_LORES),
            (AtmosphericConditions.FOGGY, AtmosphericGeometryPreset.GROUND_TELESCOPE),
        ]
        for cond, geom_preset in combos:
            atm = cond.model
            geom = geom_preset.geometry
            turb = turbulence_mtf_from_model(atm, geom, self.wl, self.F)
            aer = aerosol_mtf_from_model(atm, geom, self.wl, self.F)
            mtf = MTF_Model_1D.combined(turb, aer)
            val = mtf.mtf_value(freq)
            assert 0.0 <= val <= 1.0, (
                f"MTF out of range for {cond}/{geom_preset}: {val}"
            )

    def test_combined_hazy_worse_than_clear_dry(self):
        """HAZY conditions produce lower MTF than CLEAR_DRY at satellite slant."""
        freq = 30 * u_cy_count / u.mm
        geom = AtmosphericGeometryPreset.SATELLITE_LEO_LORES.geometry

        def _combined(atm):
            turb = turbulence_mtf_from_model(atm, geom, self.wl, self.F)
            aer = aerosol_mtf_from_model(atm, geom, self.wl, self.F)
            return MTF_Model_1D.combined(turb, aer)

        clear = _combined(AtmosphericConditions.CLEAR_DRY.model)
        hazy = _combined(AtmosphericConditions.HAZY.model)
        assert hazy.mtf_value(freq) < clear.mtf_value(freq)

    # ---- from_visibility constructor ----

    def test_from_visibility_gives_atm_model(self):
        atm = AtmosphericModel.from_visibility(
            visibility=10 * u.km,
            cn2_ground=1.7e-14 * u.m ** (-2 / 3),
        )
        assert isinstance(atm, AtmosphericModel)
        assert atm.tau_sc_at_550nm > 0.0

    # ---- MTF_Model_1D static methods ----

    def test_le_static_method_dc(self):
        r0 = 0.05 * u.m
        mtf = MTF_Model_1D.long_exposure_turbulence(r0, self.wl, self.F)
        assert mtf.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0, abs=1e-9)

    def test_se_static_method_dc(self):
        r0 = 0.05 * u.m
        mtf = MTF_Model_1D.short_exposure_turbulence(r0, self.wl, self.F, self.D)
        assert mtf.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0, abs=1e-9)

    def test_aerosol_static_method_dc(self):
        mtf = MTF_Model_1D.aerosol_kopeika(0.15, 3e4 * u_cy_count / u.rad, self.F)
        assert mtf.mtf_value(0 * u_cy_count / u.mm) == pytest.approx(1.0, abs=1e-9)

    def test_static_method_id_strings(self):
        r0 = 0.05 * u.m
        le = MTF_Model_1D.long_exposure_turbulence(r0, self.wl, self.F)
        se = MTF_Model_1D.short_exposure_turbulence(r0, self.wl, self.F, self.D)
        aer = MTF_Model_1D.aerosol_kopeika(0.15, 3e4 * u_cy_count / u.rad, self.F)
        assert "Long-Exposure Turbulence" in le.id
        assert "Short-Exposure Turbulence" in se.id
        assert "Aerosol Kopeika" in aer.id

    def test_combined_system_mtf_composable(self):
        """Atmospheric models compose with non-atmospheric models via combined()."""
        r0 = 0.05 * u.m
        le = MTF_Model_1D.long_exposure_turbulence(r0, self.wl, self.F)
        aer = MTF_Model_1D.aerosol_kopeika(0.15, 3e4 * u_cy_count / u.rad, self.F)
        combined = MTF_Model_1D.combined(le, aer)

        freqs = np.linspace(0, 50, 51) * u_cy_count / u.mm
        vals = combined.mtf_value(freqs)
        assert np.all(vals >= 0.0)
        assert vals[0] == pytest.approx(1.0, abs=1e-9)  # type: ignore[index]


# ---------------------------------------------------------------------------
# r0 helpers (state physics — Fried parameter from atmospheric inputs)
# ---------------------------------------------------------------------------


class TestR0Helpers:
    wl: Quantity = 500 * u.nm  # type: ignore[assignment]

    # --- r0_from_seeing ---

    def test_seeing_1arcsec_at_500nm_approx_10cm(self):
        """1 arcsec seeing at 500 nm → r0 ≈ 10 cm (literature value)."""
        r0 = r0_from_seeing(1.0 * u.arcsec, self.wl)
        assert r0.to(u.cm).value == pytest.approx(10.0, rel=0.05)  # type: ignore[union-attr]

    def test_seeing_returns_quantity_in_metres(self):
        r0 = r0_from_seeing(1.0 * u.arcsec, self.wl)
        assert r0.unit.is_equivalent(u.m)  # type: ignore[union-attr]

    def test_seeing_negative_raises(self):
        with pytest.raises(ValueError, match="Seeing must be > 0"):
            r0_from_seeing(-1.0 * u.arcsec, self.wl)

    def test_seeing_wavelength_scaling(self):
        """r0 = 0.98·λ/seeing → r0 ∝ λ (linear) at fixed seeing."""
        r0_a = r0_from_seeing(1.0 * u.arcsec, 500 * u.nm)
        r0_b = r0_from_seeing(1.0 * u.arcsec, 1000 * u.nm)
        ratio = r0_b.value / r0_a.value
        assert ratio == pytest.approx(2.0, rel=1e-9)

    def test_seeing_unit_agnostic(self):
        """Equivalent angles in different units give the same r0."""
        r0_arcsec = r0_from_seeing(1.0 * u.arcsec, self.wl)
        r0_deg = r0_from_seeing((1.0 / 3600) * u.deg, self.wl)
        assert qty_isclose(r0_arcsec, r0_deg, rtol=1e-9)

    # --- r0_from_horizontal_path ---

    def test_horizontal_returns_quantity_in_metres(self):
        r0 = r0_from_horizontal_path(1.7e-14 * u.m ** (-2 / 3), 100 * u.m, self.wl)
        assert r0.unit.is_equivalent(u.m)  # type: ignore[union-attr]

    def test_horizontal_decreases_with_path_length(self):
        """Longer path → smaller r0 (worse turbulence integral)."""
        r0_short = r0_from_horizontal_path(
            1.7e-14 * u.m ** (-2 / 3), 100 * u.m, self.wl
        )
        r0_long = r0_from_horizontal_path(1.7e-14 * u.m ** (-2 / 3), 10 * u.km, self.wl)
        assert r0_long < r0_short

    def test_horizontal_cn2_zero_raises(self):
        with pytest.raises(ValueError, match="cn2 must be > 0"):
            r0_from_horizontal_path(0 * u.m ** (-2 / 3), 100 * u.m, self.wl)

    def test_horizontal_path_zero_raises(self):
        with pytest.raises(ValueError, match="path_length must be > 0"):
            r0_from_horizontal_path(1.7e-14 * u.m ** (-2 / 3), 0 * u.m, self.wl)

    def test_horizontal_wavelength_scaling(self):
        """r0 ∝ λ^(6/5) for horizontal path."""
        cn2 = 1.7e-14 * u.m ** (-2 / 3)
        L = 100 * u.m
        r0_a = r0_from_horizontal_path(cn2, L, 500 * u.nm)
        r0_b = r0_from_horizontal_path(cn2, L, 1000 * u.nm)
        ratio = r0_b.value / r0_a.value
        assert ratio == pytest.approx(2.0 ** (6.0 / 5.0), rel=1e-6)

    def test_horizontal_spherical_to_plane_ratio(self):
        """The spherical wave's r0 is (3/8)^(-3/5) ≈ 1.801 times the plane wave's."""
        cn2 = 1.7e-14 * u.m ** (-2 / 3)
        r0_sph = r0_from_horizontal_path(cn2, 1 * u.km, self.wl)
        r0_pln = r0_from_horizontal_path(cn2, 1 * u.km, self.wl, spherical_wave=False)
        assert (r0_sph / r0_pln).decompose().value == pytest.approx(1.8013, rel=1e-4)

    def test_horizontal_spherical_matches_weighted_path_integral(self):
        """The spherical wave weights the path by (s/L)^(5/3), s from the object:
        the numerical integral of that weight gives the same r0."""
        cn2, length, wl = 1.7e-14, 2e3, 500e-9
        weighted, _ = quad(lambda s: cn2 * (s / length) ** (5 / 3), 0.0, length)
        expected = _r0_from_integral(weighted, wl)
        r0 = r0_from_horizontal_path(cn2 * u.m ** (-2 / 3), length * u.m, wl * u.m)
        assert qty_isclose(r0, expected * u.m, rtol=1e-8)

    def test_horizontal_plane_wave_formula(self):
        """The plane wave, an object at infinity: r0 = [0.423·k²·Cn²·L]^(-3/5)."""
        cn2, length, wl = 1.7e-14, 2e3, 500e-9
        expected = _r0_from_integral(cn2 * length, wl)
        r0 = r0_from_horizontal_path(
            cn2 * u.m ** (-2 / 3), length * u.m, wl * u.m, spherical_wave=False
        )
        assert qty_isclose(r0, expected * u.m, rtol=1e-8)

    def test_horizontal_2m_high_1km_known_value(self):
        """HV 5/7's Cn² at 2 m, over 1 km at 550 nm: 2.97 cm, from an independent
        numerical integration of the weighted path."""
        cn2_2m = sum(
            c * 2.0**n * np.exp(-2.0 / s) for c, n, s in _hv_terms(HV_A_SI, HV_V_SI)
        )
        r0 = r0_from_horizontal_path(cn2_2m * u.m ** (-2 / 3), 1 * u.km, 550 * u.nm)
        assert qty_isclose(r0, 2.97 * u.cm, rtol=5e-3)

    # --- r0_from_hv_profile ---

    def test_hv_57_zenith_500nm_is_4p96cm(self):
        """HV 5/7 at 500 nm, zenith, full column: 4.96 cm (Beland, IR/EO Handbook
        vol. 2, Eq. 2.179), and the closed form of the integral."""
        r0 = r0_from_hv_profile(
            zenith_angle=0 * u.deg, hv_a=HV_A, hv_v=HV_V, wavelength=self.wl
        )
        expected = _r0_from_integral(_closed_full_column(HV_A_SI, HV_V_SI), 500e-9)
        assert qty_isclose(r0, expected * u.m, rtol=1e-4)
        assert qty_isclose(r0, 4.96 * u.cm, rtol=5e-3)

    def test_hv_down_matches_closed_form(self):
        """Looking down from 694 km, the (h/H)^(5/3) weighted integral in closed form,
        at nadir and at 30° off nadir."""
        integral = _closed_down(HV_A_SI, HV_V_SI, 694e3)
        for zen_deg in (0.0, 30.0):
            r0 = r0_from_hv_profile(
                zen_deg * u.deg,
                HV_A,
                HV_V,
                self.wl,
                max_altitude=694 * u.km,
                view=ViewDirection.DOWN,
            )
            expected = _r0_from_integral(integral, 500e-9, np.radians(zen_deg))
            assert qty_isclose(r0, expected * u.m, rtol=1e-4)

    @pytest.mark.parametrize(
        ("zenith", "max_altitude", "view", "expected"),
        [
            # ground telescope, star at zenith and at 60°
            (0 * u.deg, None, ViewDirection.UP, 5.56 * u.cm),
            (60 * u.deg, None, ViewDirection.UP, 3.67 * u.cm),
            # satellite at 694 km, ground at nadir and 30° off nadir
            (0 * u.deg, 694 * u.km, ViewDirection.DOWN, 17.1 * u.m),
            (30 * u.deg, 694 * u.km, ViewDirection.DOWN, 15.7 * u.m),
            # drone at 120 m and aircraft at 3 km, ground 45° down
            (45 * u.deg, 120 * u.m, ViewDirection.DOWN, 13.9 * u.cm),
            (45 * u.deg, 3 * u.km, ViewDirection.DOWN, 31.7 * u.cm),
            # ground camera, aircraft at 3 km 45° up, satellite at 500 km overhead
            (45 * u.deg, 3 * u.km, ViewDirection.UP, 5.15 * u.cm),
            (0 * u.deg, 500 * u.km, ViewDirection.UP, 5.57 * u.cm),
        ],
    )
    def test_hv_by_viewing_direction(self, zenith, max_altitude, view, expected):
        """HV 5/7 at 550 nm, flat Earth: r0 at the camera, with the path weighted by
        the spherical wave from the object. Reference values from an independent
        numerical integration of the weighted profile, to 3 significant figures."""
        r0 = r0_from_hv_profile(
            zenith, HV_A, HV_V, 550 * u.nm, max_altitude=max_altitude, view=view
        )
        assert qty_isclose(r0, expected, rtol=5e-3)

    def test_hv_object_far_above_matches_star(self):
        """A ground camera looking at a satellite overhead sees nearly a plane wave:
        within 0.2% of a star."""
        r0_star = r0_from_hv_profile(0 * u.deg, HV_A, HV_V, self.wl)
        r0_sat = r0_from_hv_profile(
            0 * u.deg, HV_A, HV_V, self.wl, max_altitude=500 * u.km
        )
        assert qty_isclose(r0_sat, r0_star, rtol=2e-3)

    def test_hv_down_r0_much_larger_than_up(self):
        """Swapping camera and object: the satellite's r0 is far larger than the
        ground camera's on the same path."""
        r0_up = r0_from_hv_profile(
            0 * u.deg, HV_A, HV_V, self.wl, max_altitude=500 * u.km
        )
        r0_down = r0_from_hv_profile(
            0 * u.deg,
            HV_A,
            HV_V,
            self.wl,
            max_altitude=500 * u.km,
            view=ViewDirection.DOWN,
        )
        assert r0_down > 100 * r0_up

    def test_hv_down_requires_max_altitude(self):
        with pytest.raises(ValueError, match="camera's height"):
            r0_from_hv_profile(0 * u.deg, HV_A, HV_V, self.wl, view=ViewDirection.DOWN)

    def test_hv_view_must_be_enum(self):
        with pytest.raises(ValueError, match="ViewDirection"):
            r0_from_hv_profile(
                0 * u.deg,
                HV_A,
                HV_V,
                self.wl,
                max_altitude=1 * u.km,
                view="down",  # type: ignore[arg-type]
            )

    def test_hv_zenith_scaling(self):
        """r0(ζ) = r0(0) · (cos ζ)^(3/5) for off-zenith."""
        zeta = 30 * u.deg
        r0_0 = r0_from_hv_profile(
            0 * u.deg, 1.7e-14 * u.m ** (-2 / 3), 21 * u.m / u.s, self.wl
        )
        r0_z = r0_from_hv_profile(
            zeta, 1.7e-14 * u.m ** (-2 / 3), 21 * u.m / u.s, self.wl
        )
        expected = r0_0 * np.cos(zeta) ** (3.0 / 5.0)
        assert qty_isclose(r0_z, expected, rtol=1e-3)

    def test_hv_max_altitude_gives_smaller_r0(self):
        """Finite max_altitude → smaller turbulence column → larger r0."""
        r0_full = r0_from_hv_profile(
            0 * u.deg, 1.7e-14 * u.m ** (-2 / 3), 21 * u.m / u.s, self.wl
        )
        r0_partial = r0_from_hv_profile(
            0 * u.deg,
            1.7e-14 * u.m ** (-2 / 3),
            21 * u.m / u.s,
            self.wl,
            max_altitude=500 * u.m,
        )
        assert r0_partial > r0_full

    def test_hv_zenith_angle_out_of_range_raises(self):
        with pytest.raises(ValueError, match="zenith_angle"):
            r0_from_hv_profile(
                80 * u.deg, 1.7e-14 * u.m ** (-2 / 3), 21 * u.m / u.s, self.wl
            )

    def test_hv_wavelength_scaling(self):
        """r0 ∝ λ^(6/5) for HV profile: (10 µm / 0.5 µm)^(6/5) ≈ 36."""
        r0_vis = r0_from_hv_profile(
            0 * u.deg, 1.7e-14 * u.m ** (-2 / 3), 21 * u.m / u.s, 500 * u.nm
        )
        r0_lwir = r0_from_hv_profile(
            0 * u.deg, 1.7e-14 * u.m ** (-2 / 3), 21 * u.m / u.s, 10 * u.um
        )
        ratio = r0_lwir.value / r0_vis.value
        expected = (10.0 / 0.5) ** (6.0 / 5.0)
        assert ratio == pytest.approx(expected, rel=1e-3)


# ---------------------------------------------------------------------------
# tau_from_visibility (state physics — aerosol optical thickness from Koschmieder)
# ---------------------------------------------------------------------------


class TestTauFromVisibility:
    def test_tau_from_visibility_koschmieder_sanity(self):
        """V=10 km, L=10 km, λ=550 nm → τ ≈ 3.7 × ω₀."""
        tau = tau_from_visibility(10 * u.km, 10 * u.km, 550 * u.nm)
        assert tau == pytest.approx(3.912 * 0.95, rel=1e-6)

    def test_tau_from_visibility_wavelength_scaling(self):
        """τ scales as (550/λ)^q with Ångström exponent q=1.3."""
        tau_550 = tau_from_visibility(
            10 * u.km, 1 * u.km, 550 * u.nm, angstrom_exponent=1.3
        )
        tau_1100 = tau_from_visibility(
            10 * u.km, 1 * u.km, 1100 * u.nm, angstrom_exponent=1.3
        )
        ratio = tau_550 / tau_1100
        expected = (550 / 1100) ** (-1.3)
        assert ratio == pytest.approx(expected, rel=1e-6)

    def test_tau_from_visibility_zero_path_raises(self):
        with pytest.raises(ValueError, match="path_length must be > 0"):
            tau_from_visibility(10 * u.km, 0 * u.m)

    def test_tau_from_visibility_zero_visibility_raises(self):
        with pytest.raises(ValueError, match="visibility must be > 0"):
            tau_from_visibility(0 * u.km, 1 * u.km)

    def test_tau_returns_float(self):
        tau = tau_from_visibility(10 * u.km, 1 * u.km)
        assert isinstance(tau, float)
