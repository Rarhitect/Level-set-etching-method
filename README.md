# Level-set etching and epitaxy

This repository reproduces the two-dimensional interface-evolution examples
from the bachelor thesis on surface morphology during plasma processing.
The examples are a silicon recess etched by TMAH and 3C-SiC growth on a pillar
with gas or plasma flux. The three-dimensional example initializes and plots an
extrusion of the Qin cross-section.

## Interface evolution

**Silicon wet etch · 30 s.** Amber marks the silicon removed as the recess deepens.

![Animation of the Qin silicon wet etch, with removed silicon shaded in amber and the initial interface dashed](docs/media/silicon-etch.gif)

**3C-SiC gas epitaxy · 20 min.** Teal marks the material added near the top of the pillar.

![Animation of 3C-SiC growth near the pillar top, with added material shaded in teal and the initial interface dashed](docs/media/sic-epitaxy.gif)

## Run the examples

From the repository root, use Python 3.10 or newer and create a fresh environment.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m Etch_package etch --compare --field qin.npz --plot qin.png
python -m Etch_package etch --model crystal --compare
python -m Etch_package epitaxy --compare --plot sic-gas.png
python -m Etch_package epitaxy --environment plasma --plot sic-plasma.png
python -m Etch_package.etch3D --output qin-3d.png
python -m unittest discover -s tests -v
```

Etch defaults to 30 s on a 0.25 nm grid. Epitaxy defaults to 1200 s on a
1/6 µm grid. Use `--duration` and `--spacing` to change those values.
Pass `--gif etch.gif` or `--gif epitaxy.gif` to export an animation.
`--compare` uses the digitized Qin profile at 30 s or the Toifl gas profiles
at 1200 and 3600 s. Comparisons measure both directions from the zero contour
to the reference polyline over the recorded extent. They report arclength-weighted
mean, RMS and 95th-percentile distances, plus a sampled Hausdorff distance.
The epitaxy references are digitized simulation results.

## Numerical conventions

- Grid rows increase with depth, columns increase with x, and the solid has
  negative level-set values. Time is in seconds. Distances are in nm for etching
  and µm for epitaxy.
- For Qin silicon etching, the horizontal, vertical and diagonal rates are
  24, 30 and 0.5 nm/min, respectively. This follows thesis Figure 2.1 and the
  original grid axes. The branch labels in thesis Eq. (2.1) interchange x and y.
  The optional `--model crystal` uses the [110]–[001] crystal slice and places
  the {111} facets at their crystallographic angle.
- The epitaxy model uses the distinct 3C-SiC crystal polarities and thesis
  flux functions. Physical time is passed directly to the solver.
- The two-dimensional solver evaluates the signed Hamiltonian on the full grid
  using vectorized first-order Lax–Friedrichs stencils and a CFL time step.
  Etching uses global derivative bounds with the thesis's Γ=3. These preserve
  the contour distance on the Qin benchmark to within 0.01 nm RMS compared with
  the local stencil and avoid recalculating dissipation on every step.
  Epitaxy uses maximum analytic derivatives on a 3×3 neighborhood with Γ=1.
  The benchmarks use linear continuation at domain edges. The field magnitude
  can drift away from signed distance during evolution.
- The three-dimensional initializer exploits the translational symmetry of the
  extrusion. The thesis's separate plasma transport calculation and full 3D
  time evolution are outside the example workflows.

Both 2D scripts can be run directly. Programmatic callers can use
`Etch_package.etch_code.etch` and `Etch_package.epitaxy_code.epitaxy`;
they accept an initialized signed field or load the bundled starting geometry.
`Etch_package.numerics.evolve` also accepts independently specified row and
column spacing and global directional bounds for the Hamiltonian.

## Sources

- Roman Alyaev, *Детальное моделирование морфологии поверхностей при плазменной
  обработке* (2023), §§1.1–1.5, §§2.3–2.4 and Chapter 3.
- C. Qin et al., *Study of sigma-shaped source/drain recesses for embedded-SiGe
  pMOSFETs*, Microelectronic Engineering 181 (2017), 22–28.
  [Paper](https://doi.org/10.1016/j.mee.2017.07.001)
- A. Toifl et al., *A Local Lax-Friedrichs Scheme for Anisotropic Etching
  Using Level-Set Methods* (2019), and A. Toifl, *Numerical Methods for Three
  Dimensional Selective Epitaxial Growth* (2021), for the discretization and
  growth model.
