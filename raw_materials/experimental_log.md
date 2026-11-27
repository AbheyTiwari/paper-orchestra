# Experimental Log and Status

## Source model
Wagner, J., Fritz, T., and Böttcher, H. (1993), "Computer Modelling of Organic Thin Film Solar Cells. I. Exciton Model of Photocurrent Generation," physica status solidi (a), 136, 423–432. DOI: 10.1002/pssa.2211360215.

## Completed / reported work (from project materials; independently recheck before manuscript use)
- Governing time-dependent continuity equation and steady-state reduction derived.
- Beer–Lambert source term introduced.
- Analytical solution derived for non-resonant exponential generation; resonant case alpha = beta requires a separate limiting solution.
- Constant-generation closed-form benchmark established.
- RK4 shooting method documented for the boundary-value problem.
- Collection-probability weighting integrated into photocurrent formulation.
- AM1.5G irradiance converted to photon flux; scaled to 950 W m^-2 for the source-paper condition.
- CuPc and M-PP absorption curves digitized from the reference figure, cleaned and interpolated.
- Preliminary thickness-dependent and wavelength-dependent calculations reported in the progress documents.

## Inputs and preprocessing notes
- Absorption coefficients are digitized approximations, not author-tabulated optical constants.
- Current digitized optical range is approximately 350–850 nm.
- Source spectrum is converted from spectral irradiance to photon flux with consistent units.
- No extrapolation outside digitized absorption range in the current implementation.
- The first-layer CuPc thickness of 28 nm used in the M-PP sweep is a project modeling assumption; the original figure caption reportedly does not specify it.

## Numerical verification plan
- Compare analytical and RK4 profiles on matching grids and parameters.
- Report boundary residuals and profile error metrics, not just visual overlays.
- Perform grid refinement and verify expected fourth-order convergence in the asymptotic regime.
- Check units, integration ranges, and limiting cases.
- Avoid using boundary residuals alone as proof of solver accuracy.

## Results
**No verified numerical values are supplied here.** Insert only results produced by rerunnable code and checked against the source. Maintain raw outputs and plots.

## Limitations
- Digitization uncertainty in absorption coefficients.
- Idealized generation and dissociation yields and boundary quenching.
- Neglected optical interference and reflection.
- Model reproduction and numerical verification are not experimental validation.
- Photocurrent/EQE results do not by themselves establish power-conversion efficiency.

## Next steps
1. Confirm solver implementation and independent numerical checks.
2. Compare recreated plots quantitatively with source figures where data can be extracted.
3. Conduct sensitivity/uncertainty analysis for digitized alpha(lambda), thickness, and diffusion length.
4. Document deviations from the source model and justify them.
5. Review all generated text, references, equations, figures, and claims manually.
