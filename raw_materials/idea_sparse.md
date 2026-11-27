# Research Idea: Exciton Diffusion in Bilayer Organic Solar Cells

## Working title
Exciton Diffusion and Photocurrent in Bilayer Organic Solar Cells: A Reproduction and Parameter Study of the CuPc/M-PP Model

## Research question
How do absorption spectra, layer thickness, and exciton diffusion length affect the photocurrent predicted by a one-dimensional bilayer organic solar-cell model using CuPc and M-PP?

## Scope and model
Reproduce selected calculations from Wagner, Fritz, and Böttcher (1993), using the reference model's assumptions:
- Flat, parallel layers and one-dimensional transport.
- Beer–Lambert attenuation; neglect optical interference and reflection.
- Constant exciton diffusion length within each layer.
- Ideal interface quenching and ideal generation/dissociation yields for the baseline case.
- Exciton collection at the relevant layer interface.

## Current computational work
- Derive the steady-state exciton diffusion equation.
- Obtain the closed-form solution for exponential Beer–Lambert generation (non-resonant case).
- Implement a fourth-order Runge–Kutta (RK4) shooting solver and compare it against the analytical solution.
- Convert AM1.5G spectral irradiance to photon flux.
- Use digitized CuPc and M-PP absorption coefficients to calculate spectral generation and collection-weighted photocurrent.
- Sweep layer thickness and diffusion length; investigate wavelength-resolved response and integrated current.

## Working parameter ranges and provisional settings
- Diffusion lengths: 5, 10, 15, and 20 nm (reference-model sweep).
- Thickness sweep: 1–300 nm, unless the experiment log or source reproduction requires a narrower interval.
- Current provisional filter setting: CuPc thickness of 28 nm for the M-PP thickness sweep. This is a modeling choice, not claimed to be specified by the source paper.
- Illumination: AM1.5G, scaled to 950 W m^-2 where reproducing the source-paper condition.
- Wavelength window for the current digitized optical data: approximately 350–850 nm.

## Hypotheses to test (model predictions, not established facts)
1. The first-layer thickness may show an intermediate optimum because absorption and interface collection compete.
2. Increasing the second-layer thickness may increase photocurrent and eventually produce diminishing returns, depending on absorption and diffusion length.
3. Longer exciton diffusion lengths should generally improve collection of excitons generated farther from the collecting interface, subject to the model assumptions.

## Objectives
1. Reproduce and document the reference model's equations and assumptions.
2. Verify the numerical solver using analytical solutions and grid-refinement tests.
3. Calculate thickness-dependent photocurrent for both layers across diffusion-length settings.
4. Calculate wavelength-dependent photocurrent/EQE and integrate over the AM1.5G spectrum.
5. Quantify sensitivity to input digitization, thickness, diffusion length, and idealized boundary/collection assumptions.
6. Clearly separate model reproduction, numerical verification, and physical validation.

## Boundaries and exclusions
This is a computational reproduction/parameter study, not experimental validation. Do not claim measured performance, fabrication results, or predictive accuracy beyond what the available model and data support. Do not invent numerical results. Mark outputs as provisional until independently checked against the reference figures and code.
