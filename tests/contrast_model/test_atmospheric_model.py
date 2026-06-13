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

from opticks import u, u_cy_count
from opticks.contrast_model.aerosol_mtf import aerosol_mtf_from_model
from opticks.contrast_model.atmospheric_model import (
    AtmosphericConditions,
    AtmosphericGeometry,
    AtmosphericGeometryPreset,
    AtmosphericModel,
    ExposureType,
    PathType,
    r0_from_horizontal_path,
    r0_from_hv_profile,
    r0_from_seeing,
    tau_from_visibility,
)
from opticks.contrast_model.mtf import MTF_Model_1D
from opticks.contrast_model.turbulence_mtf import turbulence_mtf_from_model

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

    def test_r0_slant_zenith_override(self, standard):
        """Overriding zenith_angle changes r0 per the cos^(3/5) law."""
        geom = AtmosphericGeometry.slant()
        r0_zen = standard.r0(geom, self.wl, zenith_angle=0 * u.deg)
        r0_off = standard.r0(geom, self.wl, zenith_angle=30 * u.deg)
        expected = r0_zen * np.cos(30 * u.deg) ** (3.0 / 5.0)
        assert qty_isclose(r0_off, expected, rtol=1e-3)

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

    # --- r0_from_hv_profile ---

    def test_hv_57_zenith_500nm_approx_5cm(self):
        """HV-5/7 zenith r0 at 500 nm is in the 5–6 cm range (textbook value)."""
        r0 = r0_from_hv_profile(
            zenith_angle=0 * u.deg,
            hv_a=1.7e-14 * u.m ** (-2 / 3),
            hv_v=21 * u.m / u.s,
            wavelength=self.wl,
        )
        r0_cm = r0.to(u.cm).value
        assert 4.0 <= r0_cm <= 7.0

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
