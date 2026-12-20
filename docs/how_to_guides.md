# Examples and How-To Guides

Examples and How-To Guides demonstrate how `opticks` can be used to solve a fairly complex problem.

- [Drone Imager Geometry Example](examples/drone_imager_params.ipynb): Basic optical parameters of a drone camera, spatial sampling and data rates.
- [Pléiades Satellite Imager Geometry Example](examples/sat_imager_params.ipynb): Basic optical parameters of Pléiades satellite, spatial sampling and data rates.
- [Pléiades Satellite Imager MTF Example](examples/sat_mtf_budget.ipynb): MTF budget of the Pléiades PAN channel, from the optics and the detector to the platform motion and the atmosphere, checked against the MTF measured in orbit.
- [Defining a Wavefront and PSF](examples/optics_aperture_psf.ipynb): Initialising a complex aperture and Wavefront Error to compute the PSF and MTF.
- [Atmospheric MTF Scenarios](examples/atmospheric_mtf_scenarios.ipynb): How to set up and interpret the atmospheric (turbulence + aerosol) MTF for satellite, drone, ground-telescope and maritime use cases.

```{toctree}
---
maxdepth: 1
---
examples/drone_imager_params.ipynb
examples/sat_imager_params.ipynb
examples/sat_mtf_budget.ipynb
examples/optics_aperture_psf.ipynb
examples/atmospheric_mtf_scenarios.ipynb
```
