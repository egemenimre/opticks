# Atmospheric Contributors to the MTF

The topic of sharpness and contrast performance is [continued from here](sharpness_pt3.md).

## Overview

For any imager looking through a measurable length of atmosphere — telescopes from the ground, satellites looking down, drones flying horizontally, ground-to-aircraft tracking — the atmosphere itself blurs the image. There are two physically distinct contributors and they act on the light path in parallel:

$$\text{MTF}_\text{atmos}(f) = \text{MTF}_\text{turbulence}(f) \cdot \text{MTF}_\text{aerosol}(f)$$

- **Atmospheric turbulence** — random refractive-index fluctuations from temperature gradients in the air. Causes the "boiling" / "shimmer" seen above hot tarmac and the blur in long-exposure telescope images.
- **Atmospheric aerosol scattering** — small-angle forward scattering by dust, haze, smoke and water droplets. Loss of contrast through haze.

Both terms are **normalised to unity at zero spatial frequency**: MTF$(0) = 1$. Pure attenuation (atmospheric absorption / extinction at zero spatial frequency) is wavelength-flat and belongs in the radiometry / SNR pipeline, not the MTF chain. Only the frequency-dependent rolloff appears here.

This split is reflected in the `opticks` API: each contribution is its own `MTF_Model_1D`, and they are multiplied into the system chain with `MTF_Model_1D.combined(...)` like every other tier. For the API itself see [Atmospheric MTF in opticks](opticks_mtf.md#atmospheric-mtf-turbulence-and-aerosol).

## Atmospheric Turbulence

### Physical Origin

Air temperature varies with height and from one parcel to the next, so the refractive index $n$ varies with it. Two effects compound:

- **Long-path averaging.** Light travelling from a distant object accumulates phase perturbations along the entire path. Two parallel rays reaching the aperture have travelled through statistically uncorrelated regions of turbulence and arrive with uncorrelated phase errors.
- **Kolmogorov spectrum.** Within an inertial range, the spatial power spectrum of $n$-fluctuations follows the Kolmogorov $-11/3$ law, parameterised by the refractive-index structure constant $C_n^2(h)$. Strong daytime turbulence over heated ground has $C_n^2 \sim 10^{-13}\,\text{m}^{-2/3}$ near the surface; calm winter atmospheres drop to $\sim 10^{-15}\,\text{m}^{-2/3}$. The full vertical profile is modelled below with the Hufnagel-Valley fit.

The integrated effect is captured by a single length, **Fried's coherence length** $r_0$ (Fried 1966[^1]):

$$r_0 = \left[\,0.423 \left(\frac{2\pi}{\lambda}\right)^2 \int_0^\infty C_n^2(z)\, dz\,\right]^{-3/5}$$

Physically, $r_0$ is the aperture diameter over which the integrated phase error reaches 1 radian RMS. A telescope with $D \le r_0$ is diffraction-limited; a telescope with $D \gg r_0$ is seeing-limited and its resolution is fixed at $\lambda / r_0$ (rad) regardless of how large the aperture is. Typical $r_0$ at 500 nm runs from 5 cm (median visible-band seeing at a good astronomical site) to 20 cm (excellent night).

### Long-Exposure Kolmogorov MTF (Fried 1966)

For an integration time long compared with the atmospheric coherence time $\tau_0$, the phase screens decorrelate many times during the exposure. The image is the ensemble-average of many turbulence realisations and the MTF takes the simple form[^1]:

$$\text{MTF}_\text{LE}(f) = \exp\!\left[-3.44\,\left(\frac{\lambda f F}{r_0}\right)^{5/3}\right]$$

where:

- $f$ — image-plane spatial frequency (cycles/mm; codebase convention)
- $F$ — focal length (so $f \cdot F$ converts to angular frequency, cycles/rad)
- $\lambda$ — wavelength
- $r_0$ — Fried parameter at $\lambda$

Both blur **and** image-wander (tilt) are captured by the LE form — the wander averages out during $T$ and contributes to the overall MTF rolloff.

### Short-Exposure (Tilt-Removed) Kolmogorov MTF

For an integration time short compared with $\tau_0$, a single "frozen" turbulence realisation is captured. The dominant low-order effect is **overall image wander** (tilt) of the whole frame, not blur within the frame. If tilt is handled separately — by registration, jitter modelling, or simply ignored at the system level — the remaining higher-order blur has a softer rolloff:

$$\text{MTF}_\text{SE}(f) = \exp\!\left\{-3.44\,\left(\frac{\lambda f F}{r_0}\right)^{5/3} \left[1 - \alpha\!\left(\frac{\lambda f F}{D}\right)^{1/3}\right]\right\}$$

where $D$ is the aperture diameter and $\alpha$ is a propagation-regime factor:

- $\alpha = 1.0$ — **near-field**. Imaging path short compared to the Fresnel scale $r_F = \sqrt{\lambda L}$ of dominant turbulence cells. Visual cue: target shows blur and wander but **no twinkling**. Covers nearly all ground-based optical systems (drone short range, telescope speckle, satellite-to-ground).
- $\alpha = 0.5$ — **far-field**. Very long propagation through strong turbulence ($L \gtrsim r_0^2 / \lambda$). Visual cue: target **twinkles / scintillates**. Typical for ground-to-aircraft at $>10$ km range over heated ground.

The bracketed factor reduces the negative exponent at low frequencies, so $\text{MTF}_\text{SE}$ can marginally exceed 1 there — a real feature of the empirical form, not a numerical artefact. The validation in `opticks` therefore checks only non-negativity and warns if $\text{MTF} > 1.05$ (a sign the parameters are out of sensible range).

### Long-Exposure vs Short-Exposure: the $\tau_0$ Rule

The crossover between the two regimes is set by the **atmospheric coherence time** $\tau_0$ (also called the Greenwood time constant). The picture is:

$$\tau_0 \approx 0.314\,\frac{r_0}{v_\text{wind}}$$

Crucially, $r_0$ scales with wavelength as $r_0 \propto \lambda^{6/5}$, so

$$\tau_0 \propto \lambda^{6/5}$$

The LE/SE crossover is therefore **not** a fixed millisecond figure — it slides up by ~36× from the visible to LWIR. Reference points (assuming a typical visible $\tau_0 \approx 5$ ms; absolute values depend on the local $r_0$/wind, but the *ratios* hold):

| Band | Central $\lambda$ | $\tau_0 / \tau_0(0.5\,\mu\text{m})$ | Approx. $\tau_0$ | Imager behaviour |
| --- | --- | --- | --- | --- |
| Visible | 0.5 µm | 1.0× | ~5 ms | Rapid boiling; fast shutter for SE. |
| SWIR | 1.5 µm | 3.7× | ~18 ms | Slower shimmer; SE regime extends. |
| MWIR | 4.0 µm | 12.1× | ~60 ms | Very stable; turbulence rarely dominates. |
| LWIR | 10 µm | 36.4× | ~180 ms | Effectively frozen for typical TDI dwells. |

**Practical rule.** Compare the imager integration time $T$ against $\tau_0$ at *your* wavelength, not against a fixed millisecond cutoff.

- Visible / VNIR pushbroom and TDI almost always exceed $\tau_0$ → use **LE**.
- LWIR pushbroom and TDI usually sit *below* $\tau_0$ → use **SE**, even at integration times that would unambiguously be LE in the visible.
- MWIR is the genuine grey zone — pick based on actual $T$ vs the ~60 ms estimate.

For TDI specifically, use the *total* dwell $T_\text{total} = N_\text{TDI} \cdot \tau_\text{pixel}$ (not the per-stage time) when comparing against $\tau_0$. The LE form already captures tilt-drift-during-$T_\text{total}$ as blur — do **not** add a separate "atmospheric jitter" term on top.

### Choosing $\alpha$ (near-field vs far-field) — Boundary Tests

The regime is determined by comparing the aperture diameter $D$ against the **Fresnel scale** $r_F = \sqrt{\lambda L}$, where $L$ is the propagation path length through the turbulence. The Fresnel scale represents the size of a turbulence eddy that can cause significant diffraction over the distance $L$.

| Regime | Condition | Dominant effect | Observable symptom | $\alpha$ |
| --- | --- | --- | --- | --- |
| Near-field | $D \gg \sqrt{\lambda L}$ | Phase variations / image wander | Blur and frame shift, **no twinkling** | 1.0 |
| Far-field | $D \ll \sqrt{\lambda L}$ | Scintillation (amplitude fluctuations) | Target twinkles / scintillates | 0.5 |

In the near-field regime the aperture spans many small eddies simultaneously. Their phase gradients partially cancel across the aperture, leaving a net tilt (image wander) as the dominant perturbation. Because tilt is the single largest removable aberration, a short exposure that freezes it gives the maximum sharpness recovery — hence $\alpha = 1.0$.

In the far-field regime the light has propagated far enough for phase perturbations to convert into amplitude fluctuations via diffraction. The wavefront arriving at the aperture is broken up into intensity speckle. Tilt is no longer the sole driver, so a short exposure recovers less — hence $\alpha = 0.5$.

**Numerical boundary.** At $\lambda = 500$ nm, $D = \sqrt{\lambda L}$ happens at $L = D^2 / \lambda$. For a 20 cm aperture that is ~80 km; for a 5 cm aperture, ~5 km. Below that path length through strong turbulence you are firmly near-field; well above it, far-field.

**Scenario shortcut.** Use $\alpha = 1$ (near-field) for ground-based telescopes looking up, satellites looking down, and most drone imaging — the dominant $C_n^2$ is concentrated near the surface so the *effective* $L$ through strong turbulence is short, keeping $D \gg \sqrt{\lambda L}$. Use $\alpha = 0.5$ (far-field) for very long horizontal paths through strong daytime turbulence (e.g. ground-to-aircraft at $>10$ km range over heated ground, long-range surveillance through hot-mirage air) where target twinkling is obvious.

### When Atmospheric Turbulence Matters

A useful rule of thumb: atmospheric turbulence MTF only matters when **$r_0 < D$** (Fried's parameter is smaller than the aperture). Otherwise the optics MTF dominates and atmospheric blur is in the noise. Lab paths (a few metres in normal indoor air) have $r_0 \gg D$ for all reasonable apertures, which is why the `LAB_TABLETOP` geometry preset essentially returns $\text{MTF} \approx 1$.

### Computing $r_0$ — Three Helpers

`opticks` ships three helpers for computing $r_0$ from the kind of input a user is most likely to have. All accept and return `Quantity` with $r_0$ in metres.

| Helper | Formula | Use case |
| --- | --- | --- |
| `r0_from_seeing(seeing, wavelength)` | $r_0 = 0.98\,\lambda / \theta_\text{seeing}$ | Telescope users with a measured seeing FWHM. |
| `r0_from_horizontal_path(cn2, path_length, wavelength)` | $r_0 = [0.423\,(2\pi/\lambda)^2 C_n^2 L]^{-3/5}$ | Drone, lab — uniform horizontal path. |
| `r0_from_hv_profile(zenith_angle, hv_a, hv_v, wavelength, max_altitude=None)` | $r_0 = [0.423\,(2\pi/\lambda)^2\sec(\zeta)\int_0^{H_\text{max}} C_n^2(h)\,dh]^{-3/5}$ | Telescope, satellite, ground-to-aircraft. |

The Hufnagel-Valley parameterisation[^2] of the vertical $C_n^2(h)$ profile used by the third helper is:

$$C_n^2(h) = 0.00594 \left(\frac{v}{27}\right)^2\!\left(h \cdot 10^{-5}\right)^{10} e^{-h/1000}
           + 2.7 \times 10^{-16}\, e^{-h/1500}
           + A\, e^{-h/100}$$

with $h$ in metres, $v$ the upper-altitude (5–20 km) wind speed (m/s) and $A$ the ground-level $C_n^2$ (m$^{-2/3}$). The HV-5/7 baseline that gives $r_0 \approx 5$ cm at 500 nm at zenith uses $A = 1.7 \times 10^{-14}$ m$^{-2/3}$ and $v = 21$ m/s.

`max_altitude=None` integrates the full column (telescope, satellite). Pass a finite altitude for ground-to-aircraft: the integral is truncated at the target height. The $\sec(\zeta)$ factor delivers the off-vertical scaling $r_0(\zeta) = r_0(0) \cdot (\cos\zeta)^{3/5}$ automatically. The validator rejects $\zeta \ge 80°$ where the $\sec(\zeta)$ term blows up and the model is no longer trustworthy.

## Aerosol

### Physical Origin

Aerosols are suspended particles — dust, haze, smoke, water droplets, sea salt — with sizes typically comparable to or larger than the wavelength. They scatter incident light by **Mie scattering**, which is strongly forward-peaked for particle sizes near $\lambda$.

The forward-scattered light reaches the imager but with a small angular offset relative to the geometrically projected ray. Within the angular passband of the optics this manifests as a frequency-dependent loss of image contrast: low spatial frequencies are nearly unaffected (the scattered light still lands in the right pixel), while higher spatial frequencies are washed out (scattered light bleeds across pixel boundaries).

Aerosol extinction has two components: absorption (pure attenuation, frequency-flat) and scattering (the forward-peaked Mie term that produces the MTF rolloff). Only the scattering part appears in the MTF chain. The absorption part is wavelength-flat at each given $\lambda$ and is folded into transmission and SNR — it would be double-counted if included here.

### Kopeika Piecewise Model

The standard engineering model for aerosol MTF is the Kopeika piecewise form (Kopeika 1998[^3]; Sadot & Kopeika 1992[^4]). In angular frequency $\nu = f \cdot F$ (cycles/rad):

$$\text{MTF}_\text{aerosol}(\nu) =
\begin{cases}
\exp\!\left[-\tau_\text{sc}\left(\nu / \nu_c\right)^2\right], & \nu \le \nu_c \\
\exp\!\left(-\tau_\text{sc}\right), & \nu > \nu_c
\end{cases}$$

with two physical parameters:

- $\tau_\text{sc}$ — the **scattering optical thickness** along the path (dimensionless, equal to $\int \beta_\text{sc}\,dz$). Captures *how much* aerosol is in the path.
- $\nu_c$ — the **angular cutoff frequency** (cycles/rad), set by the dominant aerosol particle size: $\nu_c \approx a / \lambda$ where $a$ is the dominant aerosol radius. Small particles (sub-µm continental aerosol) → high $\nu_c$ ($\sim 5 \times 10^4$ cy/rad in the visible); coarse fog or dust → low $\nu_c$ ($\sim 10^3$ cy/rad).

Asymptotes:

- $\text{MTF}(0) = 1$ (normalised to unity at zero spatial frequency; pure attenuation excluded).
- $\text{MTF}(\nu \to \infty) = \exp(-\tau_\text{sc})$ — finite floor, not zero.

The model has a derivative discontinuity at $\nu = \nu_c$. This is accepted as faithful to the textbook form — the corner is physically broadened by the real aerosol size distribution, but not modelled here.

### Why MTF(0) = 1 (Zero-Frequency Normalisation)

Some engineering references use the simplified $\text{MTF}_\text{aer}(\nu) \approx \exp(-\sigma_\text{ext} L)$ across all frequencies. That is *just transmission* (a frequency-flat attenuation) and it is already folded into the SNR / radiometry pipeline. Multiplying it back into the MTF chain double-counts the same effect.

The piecewise Kopeika form here keeps only the proper $\nu^2$-rolloff for $\nu \le \nu_c$ and the $\exp(-\tau_\text{sc})$ floor above. Both are normalised so $\text{MTF}(0) = 1$.

**Rayleigh (molecular) scattering** is also explicitly **not** modelled in the MTF chain. Air molecules are small compared to the wavelength and scatter near-isotropically, so molecular scattering contributes pure veiling glare (frequency-flat attenuation, $\propto \lambda^{-4}$) — the same zero-frequency-only signature as aerosol absorption. It belongs in the radiometry tier alongside the absorption terms.

### Computing $\tau_\text{sc}$ from Visibility

Meteorological visibility is the most accessible aerosol input for an end user. The **Koschmieder relation** ties it to the extinction coefficient at 550 nm:

$$\beta_\text{ext}(550\,\text{nm}) = \frac{3.912}{V}$$

with $V$ the visibility (length). The wavelength scaling follows the **Ångström law**:

$$\beta_\text{ext}(\lambda) = \beta_\text{ext}(550) \cdot (550 / \lambda)^q$$

with $q \approx 1.3$ the default Ångström exponent for continental aerosol. The scattering optical thickness is then

$$\tau_\text{sc} = \omega_0 \cdot \beta_\text{ext}(\lambda) \cdot L$$

with $\omega_0 \approx 0.95$ the **single-scatter albedo** that converts total extinction to the scattering-only component (typical clean-air aerosol; soot has $\omega_0$ as low as 0.3).

`opticks` exposes this as `tau_from_visibility(visibility, path_length, wavelength, angstrom_exponent, single_scatter_albedo)`. The Ångström power law is valid in visible / NIR / SWIR where fine-mode aerosols dominate. In MWIR / LWIR the coarse mode (dust, sea salt) takes over and $q$ drops toward zero — the simple power law breaks down. In practice this rarely matters: aerosol MTF contribution at those wavelengths is typically negligible compared to gas absorption anyway.

### Clear-Air Short-Circuit

When ground visibility exceeds ~23 km (MIL-HDBK clear-air threshold), the aerosol MTF
contribution is $<0.5\%$ across the band and can be safely replaced by $\text{MTF} = 1$.
The `LAB_TABLETOP` and `DRONE_SHORT_RANGE` geometry presets already give this when
combined with `CLEAR_DRY` conditions.

## Combining the Conditions and the Path

Atmospheric MTF depends on two physically independent inputs:

1. **What the atmosphere is doing** — $C_n^2$ profile (turbulence strength), aerosol load, Ångström exponent, single-scatter albedo. This is the **state of the air** at the moment of the observation.
2. **Where the path goes** — horizontal vs slant, length, max altitude (for ground-to-aircraft / partial columns), zenith angle, and the default exposure regime. This is the **geometry of the observation**.

`opticks` separates these into two dataclasses (`AtmosphericModel` and `AtmosphericGeometry`) and two preset enums (`AtmosphericConditions` and `AtmosphericGeometryPreset`). The split avoids the combinatorial explosion of a 5 × 9 preset matrix and matches the user's mental model: *"It's a hazy day, and I'm imaging from a satellite at 20° off-nadir."*

### Conditions Presets (5)

| Preset | $C_n^2$ ground (m$^{-2/3}$) | HV wind (m/s) | $\tau_\text{sc}@550$ nm | $\nu_c$ (cy/rad) | Description |
| --- | --- | --- | --- | --- | --- |
| `CLEAR_DRY` | $5 \times 10^{-15}$ | 15 | 0.05 | $5 \times 10^4$ | Alpine / winter / desert at altitude. |
| `STANDARD` | $1.7 \times 10^{-14}$ | 21 | 0.15 | $3 \times 10^4$ | HV-5/7 + median continental aerosol — the "default day". |
| `SUNNY_DAYTIME` | $5 \times 10^{-14}$ | 21 | 0.10 | $5 \times 10^4$ | Strong daytime boundary-layer turbulence over warm ground. |
| `HAZY` | $1.7 \times 10^{-14}$ | 21 | 0.50 | $1.5 \times 10^4$ | Humid summer / urban. |
| `FOGGY` | $5 \times 10^{-15}$ | 10 | 2.0 | $5 \times 10^3$ | Heavy aerosol load; aerosol dominates. |

### Geometry Presets (9)

| Preset | Path | Path / max-altitude | Default $\zeta$ | Default exposure | Notes |
| --- | --- | --- | --- | --- | --- |
| `LAB_TABLETOP` | horizontal | 1 m | n/a | long | $r_0 \gg D$ → MTF ≈ 1. |
| `DRONE_SHORT_RANGE` | horizontal | 50 m | n/a | short | Frozen atmosphere at drone shutter speeds. |
| `DRONE_LONG_RANGE` | horizontal | 10 km | n/a | long | Aerosol becomes critical. |
| `GROUND_TELESCOPE` | slant (∞) | full column | 0° | long | Override zenith for off-zenith pointing. |
| `GND_TO_LO_ALT` | slant (partial) | 500 m | 60° | short | Low-flying targets (helicopters, UAS). |
| `GND_TO_MID_ALT` | slant (partial) | 3 km | 45° | short | Light aircraft. |
| `GND_TO_HI_ALT` | slant (partial) | 10 km | 30° | short | High-altitude aircraft. |
| `SATELLITE_LEO_HIRES` | slant (∞) | full column | 0° | short | LEO GSD < 70 m → ms dwell → frozen atmosphere. |
| `SATELLITE_LEO_LORES` | slant (∞) | full column | 0° | long | Larger GSD / longer dwell → time-averaged. |

The presets cover the common cases; for custom geometries (a drone at 200 m looking at a target at 7 km altitude, $\zeta = 55°$, for instance) the `AtmosphericGeometry.slant()` and `AtmosphericGeometry.horizontal()` classmethods produce a raw `AtmosphericGeometry` that the same builder functions accept.

For a worked example combining presets, see [Atmospheric MTF in opticks](opticks_mtf.md#atmospheric-mtf-turbulence-and-aerosol).

---

The topic of sharpness and contrast performance is [continued here](sharpness_pt5.md).

[^1]: Optical resolution through a randomly inhomogeneous medium for very long and very short exposures; D. L. Fried; Journal of the Optical Society of America, Vol. 56, No. 10, pp. 1372–1379, 1966.

[^2]: Modulation Transfer Function Associated with Image Transmission through Turbulent Media; R. E. Hufnagel & N. R. Stanley; Journal of the Optical Society of America, Vol. 54, No. 1, pp. 52–61, 1964.

[^3]: A System Engineering Approach to Imaging; N. S. Kopeika; SPIE Press, 1998.

[^4]: Forecasting optical turbulence strength on the basis of macroscale meteorology and aerosols: models and validation; D. Sadot & N. S. Kopeika; Optical Engineering, Vol. 31, No. 2, pp. 200–212, 1992.
