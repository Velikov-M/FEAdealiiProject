# Current crystallite model

## Scope

This document describes the formulation implemented in `resolvedGrainCooling/main.cpp` together with `resolvedGrainCooling/include/resolved_grain/` and `resolvedGrainCooling/src/`, and in the independent `hopgCooling/main.cpp` fork. It is not a claim that the idealizations are sufficient for nuclear graphite generally. The model is a three-dimensional, small-strain, displacement-based finite-element model with local scalar damage.

## Kinematics and constitutive law

The total small strain is

\[
\varepsilon(\mathbf u)=\operatorname{sym}\nabla \mathbf u,
\]

and, at prescribed uniform temperature \(T\), the local-frame elastic strain and stress are

\[
\varepsilon^e=\varepsilon-\alpha^{\mathrm{sec}}(T,\omega)(T-T_0),
\qquad
\sigma=\mathsf C(T,\omega):\varepsilon^e .
\]

\(T_0=\) `InitialTemperature` is both the CTE reference and the assumed stress-free temperature. There is no body force in the production cooling models. The same temperature-dependent constitutive functions are evaluated at quadrature points from the current scalar step temperature.

In the local crystal frame, axis 3 is the c-axis. Undamaged transverse isotropy is parameterized by \(C_{11},C_{12},C_{13},C_{33},C_{44}\), with

\[
C_{66}=(C_{11}-C_{12})/2.
\]

Damage changes the axial stiffness, axial-transverse coupling, two c-axis shear moduli, and axial CTE:

\[
C_{13}(\omega,T)=(1-\omega)C_{13}^{0}(T),
\qquad
C_{33}(\omega,T)=(1-\omega)C_{33}^{0}(T),
\qquad
C_{44}(\omega,T)=(1-\omega)C_{44}^{0}(T),
\qquad
\alpha_{33}^{\mathrm{sec}}(\omega,T)=(1-\omega)\alpha_{33}^{0,\mathrm{sec}}(T).
\]

The other elastic constants \(C_{11}\), \(C_{12}\), and \(C_{66}\), and the basal CTE \(\alpha_{11}=\alpha_{22}\) are not directly degraded. This is an idealized oriented Mrozowski-crack representation, not a resolved crack model.

The implementation converts the local Voigt constants to a Kelvin matrix before constructing the fourth-order tensor. The shear diagonal is \(2C_{44},2C_{44},2C_{66}\). `checkTransverseIsotropy()` checks both component consistency and rotational invariance about the c-axis.

### Secant versus instantaneous CTE

The constitutive code expects secant CTE:

\[
\alpha^{\mathrm{sec}}(T;T_0)
=\frac{1}{T-T_0}\int_{T_0}^{T}\alpha^{\mathrm{inst}}(\theta)\,d\theta .
\]

Thus `alpha33_functionOfTemperature` and `alpha11_functionOfTemperature` describe a normalized **secant** multiplier when fitted CTE data are used. They must be regenerated/re-referenced if \(T_0\) changes. `hopgCooling/configure_input.py` enforces this for its Marsden data. The tracked resolved-grain baseline instead uses constant CTEs.

With no damage and fixed secant data, the thermoelastic state at a given \(T\) is path-independent; temperature steps then control output resolution. With damage, the backward-Euler kinetic update makes step size part of the numerical approximation.

## Damage kinetics

Each quadrature point stores scalar \(\omega\). At a cooling step of positive magnitude \(\Delta T_c\), the implicit backward-Euler residual is

\[
R(\omega)=
\omega-\omega_{old}
-A\Delta T_c
\left[
\frac{\big(\sigma_{33}(\omega)-\sigma_{th}\big)_+}
{\sigma_{th}(1-\omega)}
\right]^m=0,
\qquad (x)_+=\max(x,0).
\]

The stress is reevaluated at the trial damage, so stiffness degradation and stress relaxation are included in the local root problem. The root search uses `[old_damage, 0.999]`. It retains the historical analytic partition when that partition brackets a valid root and otherwise scans the actual coupled residual for the first sign-changing bracket before calling Boost `toms748`. The analytic partition assumes stress frozen at old damage; the fallback is required because the true stress depends on trial damage. The scan is a numerical bracketing procedure, not a proof that arbitrary new kinetic laws have a unique root.

Consequences of the implemented law:

- only local tensile `sigma_33` above `StressThreshold` activates damage;
- shear, basal slip, and other inelastic mechanisms do not drive damage;
- damage does not heal;
- stiffness loss is bilateral: there is no crack-closure or tension/compression distinction;
- the production model rejects heating rather than treating it as a sign reversal;
- approaching `omega = 1` makes the kinetic term singular and the root bracket narrow; the warning threshold is not a validity proof;
- let `d = 1-omega`. With `C13`, `C33`, and `C44` all scaled by `d`, the coupled normal-subspace determinant factor is `d*(C33^0*(C11+C12) - 2*d*(C13^0)^2)`. For an undamaged positive-definite material this remains strictly positive for every `0 < d <= 1`; the other basal and shear eigenvalue conditions are also positive. At `omega=1`, the damaged modes are zero while the basal modes remain positive, so the local tensor is positive semidefinite. `checkPositiveDefiniteness()` deliberately rejects that singular endpoint, and the evolving production law still caps damage at 0.999.

For prescribed-state experiments, `InitialDamage` initializes both current and old damage at every quadrature point. `DamageEvolutionEnabled=false` skips kinetic updates and Aitken relaxation, holding that state fixed; exact `InitialDamage=1` is accepted only in this mode. `UndamagedBoundaryCellLayer=true` instead assigns zero damage to cells touching the geometric boundary and `InitialDamage` elsewhere. These options do not implement terminal integration, regularize the local semidefinite tensor, or guarantee that the global constrained matrix is nonsingular. Existing mesh transfer still clamps damage to 0.999, so fixed-damage experiments reject `AdaptiveRefinementInterval > 0` rather than silently changing the prescribed state.

When every point has fixed damage 1, the damaged CTE becomes isotropic, `alpha11*I`, in every grain. Consequently `Ebar=alpha11*(T-T0)*I` with zero periodic fluctuation is an exact zero-stress free-cooling solution even though the local stiffness tensors remain orientation dependent. This analytical solution explains the uniform-stress result in the dated fixed-damage study; it does not establish uniqueness or general solvability.

The singular denominator is a phenomenological Kachanov–Rabotnov-like effective-stress choice, not a consequence of the anisotropic elastic degradation or a law established for cooling-induced basal cracks in graphite. Classical Kachanov–Rabotnov models were developed for accelerating tertiary creep and require material-specific calibration. The present thresholded cooling law has no coupled creep-strain equation, and its parameters are not yet identifiable from experimental data. Retaining the singularity or replacing it with a nonsingular bounded law therefore remains an open scientific decision; the current implementation is unchanged.

The former `C33`/`alpha33`-only elastic constitutive structure was discussed in `resolvedGrainCooling/thermodynamic_potential.md`. That dated derivation does not include the energy-release terms from the newly degraded `C13` and `C44`; it is not a current description of the complete damage driving force or a general proof of thermodynamic consistency for every input or state.

## Coupling and time advancement

The displacement and damage problems are solved in a staggered fixed-point iteration at each temperature step. Convergence uses displacement increment, damage increment, and equilibrium-residual criteria. Optional Aitken/Irons–Tuck relaxation accelerates damage iterates and is clamped to admissible values.

The resolved-grain tracked baseline enables damage evolution with zero initial damage. HOPG adds `DamageParameters/DamageEnabled`; its tracked baseline sets it to `false`, making damage identically zero and requiring one mechanical pass per temperature step.

Refinement cycles are independent runs: each cycle restarts the complete temperature history and resets damage to its configured initial state. Optional in-history adaptation is separate and transfers damage as described below. `InitialGlobalRefinements` is applied before a run; this is distinct from both `NumberOfRefinementCycles` and `AdaptiveRefinementInterval`.

## Geometry, grains, and orientations

The archived mesh is a 10 by 10 by 10 base grid of cubic cells. Grain identity is assigned by cell centroid on a `GrainsPerSide^3` lattice, independently of subsequent mesh refinement. With the tracked `GrainsPerSide = 10`, there are 1,000 crystallites. `LengthOfTheBody` defines the expected `[0,L]^3` geometry for boundary/grain assignment, but the mesh reader does not rescale nodal coordinates. To model another absolute domain size, supply an identical-topology mesh whose coordinates are scaled to that size; changing only the parameter does not change the mesh and will normally fail the boundary check.

| `InitialGlobalRefinements` | Elements per grain | Total cells on the tracked geometry |
|---:|---:|---:|
| 0 | 1 | 1,000 |
| 1 | 8 | 8,000 |
| 2 | 64 | 64,000 |

The elements are three-dimensional vector Q1 elements with `QGauss(fe.degree+1)`, hence eight quadrature points per cell.

For `resolvedGrainCooling`, orientations are sampled uniformly on the sphere unless `UniformOrientation` is selected. Setting `UseOrientationFile` instead reads one explicit global-to-local rotation per grain from `InputFiles/OrientationFile`; this is used for reproducible microstructures and the analytical two-phase laminate. HOPG adds `OrientationDistribution = mosaicGaussian`: two independent zero-mean Gaussian tilt components rotate the c-axis away from global z. `MosaicSpreadDeg` is the standard deviation of **each one-dimensional component**, not the FWHM. For a one-dimensional Gaussian, FWHM is approximately `2.355*sigma`.

Orientation matrices map global to local coordinates. Their rows are the local basis vectors; row index 2 is the c-axis. Reports of local normal stress must therefore use `sigma_33`, not `sigma_zz`.

## Boundary conditions and periodic homogenization

The resolved-grain program supports `zeroDisplacement`, `freeSurface`, and `periodic`. Both current tracked baselines use periodic boundary conditions.

The periodic displacement decomposition is

\[
\mathbf u=\bar{\mathsf E}\,\mathbf x+\widetilde{\mathbf u},
\qquad \widetilde{\mathbf u}\ \text{periodic},
\]

with unknown macroscopic strain \(\bar{\mathsf E}\) chosen to enforce zero volume-average stress:

\[
\langle\sigma\rangle=0.
\]

At frozen damage and temperature, the exact static-condensation path uses one thermal/right-hand-side solve and six unit-macroscopic-strain solves against the same matrix. It constructs \(\bar{\mathsf C}\) from quadrature averages of the six stress responses and obtains the macroscopic strain from the zero-average-stress condition. Effective CTE follows from the resulting macroscopic strain history.

`FrozenCbarQuasiNewton` instead reuses a frozen \(\bar{\mathsf C}\) only for the macroscopic update direction. Each pass still uses the current mechanical matrix and exact quadrature residual. If convergence stalls, \(\bar{\mathsf C}\) is rebuilt and the step retried. A reported frozen \(\bar{\mathsf C}\) is not necessarily the converged instantaneous homogenized stiffness; rebuild it before quoting that quantity as a result.

## Mesh adaptation and history transfer

The resolved-grain program supports optional adaptation after converged temperature steps. `AdaptiveRefinementInterval=0` disables this behavior. A positive interval N adapts after every Nth converged step except the final one and transfers the displacement, current damage, and old damage before continuing the same cooling history. Independently, `NumberOfRefinementCycles` continues to run each mesh level from the initial temperature with zero damage; it is not an accumulated-damage continuation.

Current and old damage are packed separately into `FE_DGQArbitraryNodes` fields whose support points coincide with the existing two-point Gauss quadrature in each direction. Serial `SolutionTransfer` therefore provides trilinear interpolation inside each parent cell without imposing continuity between cells or materials. Persistent cells retain their data. Coarsening uses deal.II's finite-element restriction and L2 projection, not a simple cell average. Transferred damage is clamped to [0, 0.999], and old damage is limited by current damage to preserve their ordering. Projection of a non-representable discontinuous field during coarsening is still a modeling/numerical approximation and is not guaranteed to preserve local maxima or integrated damage.

deal.II's `ContinuousQuadratureDataTransfer` is not used: it targets distributed triangulations, does not support coarsening, and warns against discontinuous constitutive state. `CellDataTransfer` remains suitable for cellwise constant data but does not provide the required within-cell interpolation.

The current adaptive implementation uses `KellyErrorEstimator` on displacement as a **gradient-jump indicator**, followed by fixed-number refinement/coarsening. Displacement is continuous but its gradient and stress can be physically discontinuous at ideal material interfaces. Consequently, Kelly can flag an interface even when its discrete representation is accurate; its scalar coefficient option does not represent the anisotropic elastic tensor. Boundary residual terms are not supplied for the cooling problem. These values guide refinement but are not rigorous error bounds.

For quantitative composite adaptivity, the appropriate next step is a residual-based indicator containing anisotropy/compliance-weighted traction jumps and cell equilibrium residuals, with consistent treatment of material interfaces, hanging faces, periodic faces, and Neumann boundaries. Goal-oriented indicators may be preferable if a specific homogenized quantity is the target. The smooth adaptive MMS comparison tests mesh mechanics and convergence, not the reliability of Kelly indicators at material interfaces.

## HOPG stress statistics

HOPG adds volume-weighted statistics for rotation-invariant local measures:

- local `sigma_33`;
- maximum and minimum basal-plane principal stresses;
- basal shear magnitude `tauBasal = hypot(sigma_13, sigma_23)`;
- von Mises stress.

The CSV files contain means, RMS values, percentiles, and extrema. These statistics avoid dependence on arbitrary rotations of the basal 1–2 axes.

## Deliberate exclusions and validity limits

- Cubic grains/crystallites and ideal interfaces are geometrical idealizations; no real pore, domain, binder/filler, or QI-particle morphology is represented.
- No irradiation or chemical mechanisms are modeled.
- Small strain is questionable when thermal eigenstrain becomes large. The HOPG report specifically cautions about approximately 5% c-axis contraction over its full cooling interval.
- HOPG's assumed stress-free 2500 K state is an initial-condition hypothesis, not an established stress-free history for real material.
- Linear elasticity plus this scalar damage law does not represent crack closure, frictional contact, basal slip, or general inelasticity.
- Material inputs are fitted/digitized model data with limited temperature ranges; see [material-data.md](material-data.md).
- The crystallite model alone does not yet constitute a mechanical definition of a graphite domain. The observables and criteria for that step remain a research decision.
