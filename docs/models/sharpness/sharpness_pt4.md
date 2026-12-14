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

The integrated effect is captured by a single length, **Fried's coherence length** $r_0$ (Fried 1966[^1]). For a star, whose light arrives as a plane wave, at zenith angle $\zeta$:

$$r_0 = \left[\,0.423 \left(\frac{2\pi}{\lambda}\right)^2 \sec\zeta \int_0^\infty C_n^2(h)\, dh\,\right]^{-3/5}$$

Physically, $r_0$ is the aperture diameter over which the integrated phase error reaches 1 radian RMS. A telescope with $D \le r_0$ is diffraction-limited; a telescope with $D \gg r_0$ is seeing-limited and its resolution is fixed at $\lambda / r_0$ (rad) regardless of how large the aperture is. At 500 nm, the HV 5/7 profile below gives $r_0 = 5$ cm, about 2″ of seeing: a poor night. Good astronomical sites have median seeing of 0.6 to 0.8″, an $r_0$ of 13 to 17 cm.

### Where the Turbulence Sits: the Viewing Direction

A scene at a finite distance sends a spherical wave, not a plane one. Each layer of turbulence then counts with a weight that grows from 0 at the object to 1 at the camera, as $(s/L)^{5/3}$, with $s$ the layer's distance from the object and $L$ the path length (Beland[^8], Eqs. 2.136–2.138; Kopeika[^3], section 16.4):

$$r_0 = \left[\,0.423 \left(\frac{2\pi}{\lambda}\right)^2 \sec\zeta \int_0^H C_n^2(h)\, w(h)\, dh\,\right]^{-3/5}$$

On a slant path to height $H$, over a flat Earth, the weight depends on which end the camera is at:

| Camera | Object | $w(h)$ | Example |
| --- | --- | --- | --- |
| on the ground, looking up | at infinity | $1$ | a telescope at a star |
| on the ground, looking up | at height $H$ | $\left((H - h)/H\right)^{5/3}$ | a ground camera at an aircraft |
| at height $H$, looking down | on the ground | $\left(h/H\right)^{5/3}$ | a satellite, an aircraft or a drone |

Most of the turbulence sits in the lowest kilometre or so. Looking up, it is next to the camera and counts in full. Looking down, it is next to the object and hardly counts, as text pressed against frosted glass stays readable while text held behind it does not. At 550 nm in the HV 5/7 profile, a telescope at zenith has $r_0 = 5.6$ cm, and so does a ground camera looking at a satellite overhead. The satellite at 500 km, looking down through the same air, has $r_0 = 12.3$ m, about 220 times larger. For a high-resolution satellite the turbulence MTF at Nyquist is then about 0.99, and the atmosphere's loss of contrast comes from the aerosol.

On a horizontal path the object sits at the far end and $C_n^2$ is constant along the path, so the weight integrates to $3/8$, and $r_0$ is $(3/8)^{-3/5} = 1.80$ times the plane-wave value.

In `opticks` the slant geometry carries a `view`: `ViewDirection.UP` (the default) for a camera at the bottom of the path, or `ViewDirection.DOWN` for one at the top, where `max_altitude` is the camera's height and is required. $\zeta$ is measured from the zenith looking up and from the nadir looking down.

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

Below the optics cutoff, $\lambda f F / D < 1$, the bracket lies between 0 and 1 and $\text{MTF}_\text{SE} \le 1$. For $\alpha = 1$ the bracket reaches 0 at the cutoff and turns negative beyond it, where the formula would grow without bound. The optics pass nothing there, so `opticks` sets the short-exposure MTF to 0 at and above the cutoff.

Fried's form is an approximation. Against the exact mean OTF of tilt-removed short exposures it is too low at mid frequencies (up to 3 times for $D/r_0 = 5$), and it rises falsely back towards 1 as it nears the cutoff, where its bracket goes to 0. Both matter only where the MTF is already small.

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
| `r0_from_horizontal_path(cn2, path_length, wavelength, spherical_wave=True)` | $r_0 = [0.423\,(2\pi/\lambda)^2 \cdot \tfrac{3}{8} C_n^2 L]^{-3/5}$; without the $3/8$ for `spherical_wave=False` | Drone, lab — uniform horizontal path. |
| `r0_from_hv_profile(zenith_angle, hv_a, hv_v, wavelength, max_altitude=None, view=ViewDirection.UP)` | $r_0 = [0.423\,(2\pi/\lambda)^2\sec(\zeta)\int_0^{H} C_n^2(h)\,w(h)\,dh]^{-3/5}$ | Telescope, satellite, ground-to-aircraft. |

The Hufnagel-Valley parameterisation[^2] of the vertical $C_n^2(h)$ profile used by the third helper is:

$$C_n^2(h) = 0.00594 \left(\frac{v}{27}\right)^2\!\left(h \cdot 10^{-5}\right)^{10} e^{-h/1000}
           + 2.7 \times 10^{-16}\, e^{-h/1500}
           + A\, e^{-h/100}$$

with $h$ in metres, $v$ the upper-altitude (5–20 km) wind speed (m/s) and $A$ the ground-level $C_n^2$ (m$^{-2/3}$). The HV 5/7 baseline, named for its $r_0$ of 5 cm and isoplanatic angle of 7 µrad at 500 nm, uses $A = 1.7 \times 10^{-14}$ m$^{-2/3}$ and $v = 21$ m/s; at zenith it gives $r_0 = 4.96$ cm. Beland[^8] warns that its exponential fall-off in the first 3 km is unrealistic for the boundary layer, so a path that stays low (a drone, a ground-to-aircraft link) gets the profile's shape there, not a measured one. In many applications only the integrated values, $r_0$ and the isoplanatic angle, matter.

`max_altitude=None` integrates the full column for a star (a telescope at zenith or off it). Looking up at an object at a finite height, `max_altitude` is the object's height; looking down (`view=ViewDirection.DOWN`), it is the camera's height. In both, the weight $w(h)$ above applies. The integral stops at 100 km, above which the profile is negligible; a satellite's height enters through the weight. The $\sec(\zeta)$ factor delivers the off-vertical scaling $r_0(\zeta) = r_0(0) \cdot (\cos\zeta)^{3/5}$ automatically. The validator rejects $\zeta \ge 80°$ where the $\sec(\zeta)$ term blows up and the model is no longer trustworthy.

## Aerosol

### Physical Origin

Aerosols are suspended particles — dust, haze, smoke, water droplets, sea salt — with sizes typically comparable to or larger than the wavelength. They scatter incident light by **Mie scattering**, which is strongly forward-peaked for particle sizes near $\lambda$.

The forward-scattered light reaches the imager but with a small angular offset relative to the geometrically projected ray. Within the angular passband of the optics this manifests as a frequency-dependent loss of image contrast: low spatial frequencies are nearly unaffected (the scattered light still lands in the right pixel), while higher spatial frequencies are washed out (scattered light bleeds across pixel boundaries).

Aerosol extinction has two components: absorption (pure attenuation, frequency-flat) and scattering (the forward-peaked Mie term that produces the MTF rolloff). Only the scattering part appears in the MTF chain. The absorption part is wavelength-flat at each given $\lambda$ and is folded into transmission and SNR — it would be double-counted if included here.

### Kopeika Piecewise Model

The standard engineering model for aerosol MTF is Kopeika's practical, instrumentation-based piecewise form (Kopeika 1998[^3], Eq. 17.2.1; Sadot & Kopeika 1993[^4]). In angular frequency $\nu = f \cdot F$ (cycles/rad):

$$\text{MTF}_\text{aerosol}(\nu) =
\begin{cases}
\exp\!\left[-\tau_\text{sc}\left(\nu / \nu_c\right)^2\right], & \nu \le \nu_c \\
\exp\!\left(-\tau_\text{sc}\right), & \nu > \nu_c
\end{cases}$$

with two parameters:

- $\tau_\text{sc}$ — the **scattering optical thickness** along the path (dimensionless, equal to $\int \beta_\text{sc}\,dz$). Captures *how much* aerosol is in the path.
- $\nu_c$ — Kopeika's **practical cutoff frequency** $f^*$ (cycles/rad). It is roughly the reciprocal of the largest scatter angle the image records, so the optics' field of view and the imager's dynamic range set it, not the aerosol alone. Kopeika reports measured values of thousands to tens of thousands of cycles/rad. It is not the classical cutoff $a / \lambda$ of his Eq. 17.1.1, with $a$ the aerosol radius, which is only a few tens of cycles/rad. The presets' values sit in Kopeika's measured range; their order across the conditions is a choice, not a measurement.

Kopeika writes the exponent as $S^* L$, an effective scattering coefficient times the path length, slightly below the scattering optical thickness, since the instrument records only part of the scattered light. `opticks` uses $\tau_\text{sc}$ in its place, so its floor is slightly lower than his.

Asymptotes:

- $\text{MTF}(0) = 1$ (normalised to unity at zero spatial frequency; pure attenuation excluded).
- $\text{MTF}(\nu \to \infty) = \exp(-\tau_\text{sc})$ — finite floor, not zero.

The model has a derivative discontinuity at $\nu = \nu_c$. This is accepted as faithful to the textbook form — the corner is physically broadened by the real aerosol size distribution, but not modelled here.

### A Debated Model

Kopeika's form is debated. Sadot and Kopeika derived it and checked it against measurements[^4]. Bissonnette questioned it from small-angle scattering theory[^5], and Kopeika and Sadot replied[^6]. Radiative-transfer studies put the drop of the aerosol MTF at far lower frequencies, about 1 to 100 cy/rad. Guo et al.[^7] solve a turbid layer with DISORT and say that Kopeika "inappropriately relaxed" Lutomirski's small-angle model, valid at certain frequencies, to all frequencies.

The two views agree above the cutoff, where both give the floor $\exp(-\tau_\text{sc})$. They differ below it. With the presets' $\nu_c$, Kopeika's form puts the drop near the Nyquist frequency of short-focal-length cameras, and leaves their lower frequencies nearly untouched. In the radiative-transfer view, the drop sits far below any image frequency, so the aerosol acts across the whole image as the flat contrast factor $\exp(-\tau_\text{sc})$, with a halo at the lowest frequencies. To model that view, pass a low $\nu_c$, such as 100 cy/rad. For a high-resolution satellite the two agree at Nyquist, since Nyquist sits far above either cutoff.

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

| Preset | Path | Path / max-altitude | View | Default $\zeta$ | Default exposure | Notes |
| --- | --- | --- | --- | --- | --- | --- |
| `LAB_TABLETOP` | horizontal | 1 m | n/a | n/a | long | $r_0 \gg D$ → MTF ≈ 1. |
| `DRONE_SHORT_RANGE` | horizontal | 50 m | n/a | n/a | short | Frozen atmosphere at drone shutter speeds. |
| `DRONE_LONG_RANGE` | horizontal | 10 km | n/a | n/a | long | Aerosol becomes critical. |
| `GROUND_TELESCOPE` | slant (∞) | full column | up | 0° | long | Override zenith for off-zenith pointing. |
| `GND_TO_LO_ALT` | slant (partial) | 500 m, the target | up | 60° | short | Low-flying targets (helicopters, UAS). |
| `GND_TO_MID_ALT` | slant (partial) | 3 km, the target | up | 45° | short | Light aircraft. |
| `GND_TO_HI_ALT` | slant (partial) | 10 km, the target | up | 30° | short | High-altitude aircraft. |
| `SATELLITE_LEO_HIRES` | slant | 500 km, the camera | down | 0° | short | LEO GSD < 70 m → ms dwell → frozen atmosphere. Override `max_altitude` for another orbit. |
| `SATELLITE_LEO_LORES` | slant | 500 km, the camera | down | 0° | long | Larger GSD / longer dwell → time-averaged. |

The presets cover the common cases; for custom geometries (a drone at 2 km looking down at a target at $\zeta = 78°$, or a ground camera looking up at a balloon at 7 km at $\zeta = 55°$, for instance) the `AtmosphericGeometry.slant()` and `AtmosphericGeometry.horizontal()` classmethods produce a raw `AtmosphericGeometry` that the same builder functions accept. A camera partway up the path, looking at an object above or below it, is not covered: `opticks` puts one end of a slant path on the ground.

For a worked example combining presets, see [Atmospheric MTF in opticks](opticks_mtf.md#atmospheric-mtf-turbulence-and-aerosol).

---

The topic of sharpness and contrast performance is [continued here](sharpness_pt5.md).

[^1]: Optical resolution through a randomly inhomogeneous medium for very long and very short exposures; D. L. Fried; Journal of the Optical Society of America, Vol. 56, No. 10, pp. 1372–1379, 1966.

[^2]: Modulation Transfer Function Associated with Image Transmission through Turbulent Media; R. E. Hufnagel & N. R. Stanley; Journal of the Optical Society of America, Vol. 54, No. 1, pp. 52–61, 1964.

[^3]: A System Engineering Approach to Imaging; N. S. Kopeika; SPIE Press, 1998.

[^4]: Imaging through the atmosphere: practical instrumentation-based theory and verification of aerosol modulation transfer function; D. Sadot & N. S. Kopeika; Journal of the Optical Society of America A, Vol. 10, No. 1, p. 172, 1993.

[^5]: Imaging through the atmosphere: practical instrumentation-based theory and verification of aerosol modulation transfer function: comment; L. R. Bissonnette; Journal of the Optical Society of America A, Vol. 11, No. 3, p. 1175, 1994.

[^6]: Imaging through the atmosphere: practical instrumentation-based theory and verification of aerosol modulation transfer function: reply to comment; N. S. Kopeika & D. Sadot; Journal of the Optical Society of America A, Vol. 12, No. 5, pp. 1017–1023, 1995.

[^7]: Parametric Analytical Modulation Transfer Function Model in Turbid Atmosphere with Application to Image Restoration; Guo, Wu, Fan, Lu & Rao; Remote Sensing, Vol. 16, No. 21, 3998, 2024.

[^8]: Propagation through Atmospheric Optical Turbulence; R. R. Beland; in The Infrared and Electro-Optical Systems Handbook, Vol. 2, Atmospheric Propagation of Radiation, F. G. Smith (ed.); ERIM and SPIE Optical Engineering Press, 1993; chapter 2.
