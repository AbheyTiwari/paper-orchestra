# Research Context and Source-Grounded Notes

This file summarizes the project's uploaded research report and October 2026 progress presentation. Treat these notes as project context, not as a replacement for reading the source documents.

## Physical picture
Absorption can create bound excitons. They diffuse through an organic layer while competing with recombination. In the simplified model, useful dissociation/collection is associated with interfaces. The bilayer is treated as two one-dimensional layers, CuPc and M-PP, with optical attenuation through the first layer affecting illumination entering the second.

## Governing model
The continuity equation used in the report is:
\[
\frac{\partial n}{\partial t}=D_{ex}\frac{\partial^2 n}{\partial x^2}-\frac{n}{\tau_{ex}}+G(x,t).
\]
At steady state:
\[
D_{ex}\frac{d^2n}{dx^2}-\frac{n}{\tau_{ex}}+G(x)=0.
\]
For monochromatic Beer–Lambert generation:
\[
G(x)=G_0e^{-\alpha x},\qquad G_0=\alpha\Phi_0\eta_g.
\]
The diffusion length is \(L_D=\sqrt{D_{ex}\tau_{ex}}\). With \(\beta=1/L_D\), the reduced equation is:
\[
n''-\beta^2n=-\frac{G_0}{D_{ex}}e^{-\alpha x}.
\]
The report derives the non-resonant closed-form solution and notes that the case \(\alpha=\beta\) requires a separate resonant solution.

## Boundary conditions and benchmark
The ideal-quenching conditions are \(n(0)=n(d)=0\). A constant-generation analytical solution is included as an independent benchmark. Analytical-versus-RK4 agreement supports numerical verification, not experimental validation.

## Collection and solar spectrum
The project uses collection-probability weighting to integrate generation events according to the probability of reaching the relevant interface. Optical transmission into layer 2 is modeled as:
\[
\Phi_{2,0}(\lambda)=\Phi_0(\lambda)e^{-\alpha_1(\lambda)d_1}.
\]
The spectral photocurrent combines weighted generation in both layers, and wavelength integration yields the model short-circuit current density. EQE is a collected fraction of incident photons, distinct from integrated current and power-conversion efficiency.

## Data
- AM1.5G spectral irradiance converted to photon flux.
- CuPc and M-PP absorption coefficients digitized from the reference paper's figure.
- Digitized optical coefficients are approximations.
- Current calculation window is approximately 350–850 nm.
- The progress report uses an illumination scale corresponding to 950 W/m².

## Reference
Wagner, J., Fritz, T., and Böttcher, H. (1993). Computer Modelling of Organic Thin Film Solar Cells. I. Exciton Model of Photocurrent Generation. *physica status solidi (a)*, 136, 423–432. DOI: 10.1002/pssa.2211360215.
