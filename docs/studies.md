# Study and verification evidence, performance, and documentation status

## How to use archived studies

Files under `results/`, run records under `verification-runs/`, and most folder READMEs are dated study or verification reports. Their values apply only to the archived input, material data, code revision, seed, mesh, and solver path. Preserve them as scientific evidence; do not rewrite them into timeless model properties.

The curated current-state documents describe present code. A study report can remain scientifically useful even where its future-work recommendations are obsolete. Current test definitions and acceptance criteria belong in [verification.md](verification.md); this document indexes their dated supporting evidence rather than redefining the suite.

## Verification run history

This section records dated outcomes for specific source states. It is evidence, not the definition of the current test suite; see [verification.md](verification.md) for test setups, oracles, and acceptance criteria. Each `verification-runs/<run-id>/` directory is the primary record when it is available locally. These directories are Git-ignored, so the summaries below preserve the run index and key results without implying that old evidence covers later source changes.

### Effective Young modulus over ten orientation seeds: 2026-11-26

At Git HEAD `59b25b141f6a` with the cumulative uncommitted changes, the fully prescribed-damage case was repeated for seeds 20260905 through 20260914. Every run used 1,000 cells/one element per grain, fixed damage 1 everywhere, periodic exact seven-solve condensation, serial UMFPACK, the same full-range material expressions, and one 2500–300 K step. An optional `WriteHomogenizedStiffness` parameter was added to archive the full 6x6 Kelvin Cbar as JSON; its default is false and existing CSV/VTU schemas are unchanged. The ten runs all passed with a 2 GiB address-space cap, two threads, sequential execution, and 180 s timeout. Total case wall time was about 25 s and the children peak RSS high-water mark was 327.2 MiB.

Directional Young moduli were computed from the full homogenized compliance `S=inv(Cbar)` as `E_x=1/S_xxxx`, `E_y=1/S_yyyy`, and `E_z=1/S_zzzz`, corresponding to uniaxial macroscopic normal stress with the other stress components zero. A scalar value was also constructed by Frobenius projection of the Kelvin Cbar onto the isotropic stiffness subspace:

`K = sum(Cbar[:3,:3])/9`, `G = (trace(Cbar)-3*K)/10`, `E_iso = 9*K*G/(3*K+G)`, and `nu = (3*K-2*G)/(2*(3*K+G))`.

| Seed | Ex (GPa) | Ey (GPa) | Ez (GPa) | E_iso (GPa) |
|---:|---:|---:|---:|---:|
| 20260905 | 311.655 | 293.482 | 302.631 | 302.968 |
| 20260906 | 320.635 | 289.330 | 309.207 | 303.623 |
| 20260907 | 322.553 | 281.718 | 314.525 | 302.614 |
| 20260908 | 306.019 | 306.103 | 304.192 | 305.767 |
| 20260909 | 280.188 | 317.575 | 302.584 | 301.397 |
| 20260910 | 293.628 | 319.780 | 300.917 | 303.145 |
| 20260911 | 302.267 | 315.748 | 326.647 | 307.604 |
| 20260912 | 295.715 | 309.067 | 306.106 | 302.331 |
| 20260913 | 305.806 | 315.848 | 305.995 | 306.057 |
| 20260914 | 302.505 | 324.424 | 299.067 | 303.120 |

The scalar `E_iso` mean was **303.862 GPa**, with sample standard deviation **1.954 GPa** and range **301.397–307.604 GPa**. The projected bulk modulus, shear modulus, and Poisson ratio means were `164.654 +/- 2.092 GPa`, `127.416 +/- 0.661 GPa`, and `0.19240 +/- 0.00220`, respectively (mean +/- sample standard deviation). Directional means were Ex=304.097 GPa, Ey=307.307 GPa, and Ez=307.187 GPa, but each finite realization retained anisotropy: the within-seed maximum/minimum directional-E spread ranged from 0.63% to 14.50%. Thus the near-constant scalar projection should not be misread as exact isotropy.

Every full Cbar was positive definite; minimum Kelvin eigenvalues ranged from 227.874 to 243.242 GPa, and relative asymmetry was at most `1.57e-15`. Each JSON diagonal agreed with the existing CSV diagonal to the required relative tolerance `1e-9`. Repeating seed 20260905 reproduced the prior macroscopic strain and Cbar diagonal exactly at CSV written precision. Focused `./scripts/verify.sh build-resolved unit-resolved uniform-resolved --memory-gib 2 --jobs 1 --threads 2` passed all three targets in `verification-runs/20261126T141658.537809Z-59b25b141f6a-95615/`; Doxygen also passed.

These are residual effective moduli for the fixed complete-damage constitutive state at 300 K, not undamaged graphite moduli or experimental predictions. The scalar isotropic projection is a reporting convention, not an additional homogenization solve. Only the 1,000-cell mesh was used; the earlier uniform 8,000-cell complete-damage case failed its Cbar symmetry check, so mesh convergence remains unproven. Exact matrices, analysis script, and machine-readable results are archived in `verification-runs/20261126T141801Z-59b25b141f6a-effective-youngs-10seeds/`, including `effective_youngs_moduli.csv` and `effective_youngs_moduli.json`.

### Fixed prescribed complete-damage cooling: 2026-11-26

At Git HEAD `59b25b141f6a` with the cumulative uncommitted constitutive changes, resolved-grain gained opt-in `InitialDamage`, `DamageEvolutionEnabled`, and `UndamagedBoundaryCellLayer` parameters. Their defaults preserve the tracked evolving, zero-initial-damage baseline. With evolution disabled, current and old damage remain prescribed and no kinetic root update or Aitken relaxation occurs. Exact damage 1 is accepted only for this fixed-state experiment; no terminal integration algorithm was added. HOPG and the copied-source verification programs were not changed.

The scientific cases reused the exact full-range Polewczyk elastic and 2500 K-referenced Marsden secant-CTE expressions from the [earlier orientation comparison](#random-polycrystal-versus-hopg-cooling-2026-11-23). They used the same 1,000 random grains and seed 20260905, periodic boundaries, exact seven-solve condensation, and one step from 2500 to 300 K. The run archive is `verification-runs/20261126T135033Z-59b25b141f6a-fixed-damage/`.

- **1,000 cells, damage 1 everywhere:** serial UMFPACK completed in 0.94 s of program wall time. Mean/max damage remained exactly 1. The normal macroscopic strains were all `-1.8592418984e-3`, macroscopic shear was below `1e-18`, mean-stress norm was `3.7553e-6 Pa`, and Cbar asymmetry was `1.51e-15`. Local `sigma_33` and basal shear were exactly zero in the log; decoded Float32 VTU stress components were at most `1.42e-5 Pa`, and the periodic fluctuation magnitude was at most `4.5e-18 m`. This is the exact free-basal-thermal-strain solution: at complete damage the CTE is `alpha11*I` in every grain, so zero elastic strain and zero stress are compatible despite orientation-dependent residual basal stiffness. It is not evidence that the displacement solution is unique.
- **8,000 cells, damage 1 everywhere:** UMFPACK returned six unit-strain responses, but the reconstructed Cbar had relative asymmetry `1.0`, so the independent symmetry check correctly aborted the run before a temperature-step result. The failed attempt took 27.8 s and peaked at 2,422.9 MiB RSS. This demonstrates that the smaller successful case does not generalize to this refined constrained system. It does not by itself distinguish an exact global nullspace from severe factorization ill-conditioning. Reducing the temperature interval would not change the fixed-damage matrix or its six unit-strain solves.
- **8,000 cells, proposed undamaged border with UMFPACK:** the first attempt was interrupted after initialization when the notebook crashed; no solver process survived. It is archived as incomplete, not as a numerical failure or successful result.
- **8,000 cells, damage 1 in the interior and zero in boundary-touching cells:** the replacement AMG run used two WorkStream/solver threads, a 2 GiB address-space cap, a 180 s timeout, and 170/180 s soft/hard CPU limits. It completed in 20.55 s with 349.7 MiB peak RSS and 1,204 total CG iterations over 14 right-hand sides. Exactly 2,168 of 8,000 cells were undamaged, giving mean damage 0.729 and maximum 1. Local `sigma_33` ranged from -1.71423 to 3.47184 GPa; these axial stresses belong to undamaged border points because fully damaged points have zero `C13` and `C33`. Macroscopic normal strains were `(-2.8276803093e-3, -2.9428405809e-3, -2.9523758568e-3)`, mean-stress norm was `2.7571e-6 Pa`, and Cbar asymmetry was `3.19e-10`.

The border case is a different material state, not a regularized continuation of the all-damaged case, and its GPa stresses are conditional small-strain results with no damage integration. No 64,000-cell case was attempted. These runs do not demonstrate mesh convergence or general solvability at complete damage; the failed 8,000-cell uniform case is retained as a central result. After the interruption, subsequent experiment policy was sequential execution, at most two solver threads, 2 GiB address space, and 180 s per case; no further large UMFPACK run was attempted.

Focused default-behavior verification before the boundary-layer option used `./scripts/verify.sh build-resolved unit-resolved smoke-resolved`: all three targets and all 18 unit tests passed in `verification-runs/20261126T134652.416183Z-59b25b141f6a-93387/`.

The first resource-limited full gate, `./scripts/verify.sh check --memory-gib 2 --jobs 1 --threads 2`, passed 18 targets but failed the resolved-grain build when `mold` could not `mmap` the VTK library under 2 GiB (`verification-runs/20261126T135812.907849Z-59b25b141f6a-94355/`). Every executed numerical target passed; this was a linker resource failure, not a test failure. A 3 GiB single-job build linked production and the unit tests but not the MMS executable. The remaining build completed with `ulimit -v 4194304; cmake --build resolvedGrainCooling/build --parallel 1`.

The final `./scripts/verify.sh check --memory-gib 2 --jobs 1 --threads 2` then passed all 19 targets in 143.9 s with 421.1 MiB peak child RSS (`verification-runs/20261126T140355.726295Z-59b25b141f6a-94943/`). All 18 GoogleTests and all analytical/MMS/adaptive checks passed; standard and adaptive final mean/max damage remained `0.12130735474/0.16952697092` and `0.40376029187/0.49997237159`. Doxygen passed with `ulimit -v 4194304; cmake --build resolvedGrainCooling/build --target docs --parallel 1`. Release builds used deal.II 9.9.0-pre, protected files were unchanged, and no historical A/B reference was supplied. The reduced targets continue to defer the 64,000-cell copied-source MMS level and 80/160-step uniaxial cases.

### C13 damage coupling and kinetic-law review: 2026-11-25

At Git HEAD `59b25b141f6a` with the cumulative uncommitted constitutive changes, `C13` joined `C33` and `C44` in being scaled by `d=1-omega`. Both optimized assembly paths now include the rotated normal-coupling damage tensor. For an undamaged positive-definite material, the coupled normal determinant is `d*(C33^0*(C11+C12)-2*d*(C13^0)^2)>0` for every `0<d<=1`. At `omega=1`, axial/coupling/c-axis shear modes vanish and the remaining basal modes stay positive, giving a positive-semidefinite but singular local tensor. Production still rejects the singular endpoint and retains the 0.999 cap.

The independent SymPy material oracle now includes all three damaged stiffness couplings. The revised stability test compares the near-complete normal determinant, checks positive definiteness at 0.999 and immediately below 1, and verifies the zero and positive modes at complete damage. The kinetic law was not changed.

Final verification used `./scripts/verify.sh check ab-resolved` and `cmake --build resolvedGrainCooling/build --target docs`. All 26 targets passed in 205.5 s with 420.4 MiB peak child RSS (`verification-runs/20261125T100728.087079Z-59b25b141f6a-61704/`); Doxygen passed. The 18 unit tests, full gate, adaptive damage case, and additional resolved-grain cases passed. Serial and WorkStream damage histories matched exactly over ten rows and 27 CSV columns. Final mean/max damage was 0.12130735474/0.16952697092 for the standard damage case and 0.40376029187/0.49997237159 for the adaptive case. Release builds used deal.II 9.9.0-pre and two solver threads; protected files were unchanged. No historical reference was supplied because damaged outputs intentionally changed. Reduced-target deferrals are unchanged.

The kinetic review found no general argument that the singular factor must be used for this cooling problem. Classical Kachanov–Rabotnov laws combine net-section effective stress with accelerating tertiary-creep damage and require material-specific calibration; see [Askes et al. (2020)](https://cris.vtt.fi/files/34252783/rm.82528.pdf) and the [Kachanov–Rabotnov formulation and calibration review](https://pmc.ncbi.nlm.nih.gov/articles/PMC8509217/). The present thresholded cooling model has no coupled creep-strain law and uses one exponent for both stress nonlinearity and the singular damage dependence.

For constant positive stress, write the current continuous law as `d(omega)/dc=K/(1-omega)^m`. It gives `(1-omega)^(m+1)=(1-omega_old)^(m+1)-(m+1)*K*(c-c_old)`, hence finite-interval approach to 1. This is a useful accelerating-rupture hypothesis, not validation for graphite. It is also not necessary for finite terminal damage: a nonsingular constant-`K` law reaches 1 in finite interval. A nonsingular threshold law with explicit saturation is therefore a defensible minimal baseline if exact terminal damage is required. If asymptotic approach is acceptable, multiplying a nonsingular stress rate by `(1-omega)` instead gives bounded exponential-like saturation without an endpoint singularity. Selecting between these laws requires a separate scientific task and sensitivity/calibration evidence.

### C44 damage coupling and near-cap integration: 2026-11-25

At Git HEAD `59b25b141f6a` with the uncommitted constitutive changes, resolved-grain damage began scaling both `C33` and `C44` by `1-omega`. The optimized serial and WorkStream assembly caches were extended with the corresponding rotated c-axis shear tensor so the matrix, macroscopic coupling, thermal load, and direct stress evaluation use the same law. HOPG and the copied-source verification programs were not changed.

The shear factor does not restore positive definiteness near complete damage. With `C13` unchanged, the normal-subspace determinant remains `(1-omega)*C33^0*(C11+C12)-2*C13^2`; the tracked baseline's critical damage remains approximately 0.96791077577. At `omega=1`, the tensor can at best be positive semidefinite. The requested terminal integration algorithm was deliberately deferred: production and the standalone law still use the 0.999 cap, and no persistent damage-1 state is claimed.

A new production-linked unit test performs two successive constant-stress, `m=1` updates from 0.998 to independently generated SymPy roots 0.9989 and 0.99895. It checks root accuracy, residuals, monotonicity, and the existing upper bound. The material stress oracle now includes shear degradation, and the Kelvin test evaluates a damaged tensor. Current test definitions and tolerances are in [verification.md](verification.md#implemented-tests-setup-oracle-and-pass-criteria).

The first full `check` (`verification-runs/20261125T083514.255679Z-59b25b141f6a-12424/`) passed 18 of 19 targets but failed `adaptive-resolved` during the post-transfer `Cbar` rebuild with relative asymmetry about 4e-6. A direct-solver diagnostic reproduced the failure, ruling out CG error; inspection identified the stale C33-only assembly cache. After the cache correction, `build-resolved unit-resolved adaptive-resolved` passed all three targets (`verification-runs/20261125T084222.188178Z-59b25b141f6a-16672/`), with post-adaptation `Cbar` asymmetry about 2.3e-10.

Final verification used:

```bash
./scripts/verify.sh check ab-resolved
cmake --build resolvedGrainCooling/build --target docs
```

The combined run passed all 26 targets in 199.4 s with 420.1 MiB peak child RSS (`verification-runs/20261125T084507.550528Z-59b25b141f6a-18324/`): the full 19-target gate plus the additional resolved-grain A/B cases. It included 18 unit tests and both serial and WorkStream full damage histories. Their ten rows and 27 CSV columns matched exactly at written precision. The final mean/max damage was 0.11721385622/0.16630577282 for the standard damage case and 0.39063549526/0.4899392668 for the adaptive case. Doxygen passed with warnings as errors. Release builds used deal.II 9.9.0-pre and two solver threads; protected inputs and archived results were unchanged. No historical reference was supplied because damaged outputs intentionally changed. The 64,000-cell copied-source MMS level and 80/160-step uniaxial cases remained deferred by the reduced targets.

### Adaptive refinement and quadrature-state transfer: 2026-11-24

At Git HEAD `28cf1fbfc894` with the uncommitted adaptive-refinement changes, the resolved-grain program gained optional in-history adaptation using serial `SolutionTransfer`, cell-wise discontinuous trilinear Gauss-point fields for current/old damage, and displacement transfer. `AdaptiveRefinementInterval=0` preserves the tracked baseline. Existing refinement cycles still restart each full history with zero damage. The selected indicator is Kelly's displacement-gradient jump indicator, not a rigorous composite error estimator; its limitations and the recommended residual-based future work are defined in [model.md](model.md#mesh-adaptation-and-history-transfer).

Three production-linked unit tests independently checked trilinear refinement with discontinuous material offsets, persistent cells, representable trilinear coarsening, and physical bounds/history ordering for non-representable coarsening. During development these tests caught and fixed a multi-vector `SolutionTransfer` input-lifetime error. The adaptive MMS driver also initially exposed missing hanging-node constraints; adding them was necessary before interpreting adaptive errors. Current acceptance criteria are listed in [verification.md](verification.md#implemented-tests-setup-oracle-and-pass-criteria).

The production active-damage case used two 20 K steps from 2000 K and an isolated 5 MPa threshold. The first converged state had mean/max damage 0.144343/0.186881. Kelly adaptation refined 1,000 to 3,100 cells; the second solve used the adapted mesh and completed with mean/max damage 0.390646/0.486116. Damage remained bounded and monotone, two output fields were written, and no warning/non-convergence marker occurred. This is an integration test of transfer and continuation, not a validated damage prediction or an adaptivity-efficiency study.

The production-source MMS retained its global 64/512/4096-cell sequence and added four adaptive solves with 30% fixed-number refinement and no coarsening. Results were:

| Sequence | Cells | DoFs | L2 error | H1 error | Kelly indicator norm |
|---|---:|---:|---:|---:|---:|
| Global | 64 | 375 | 1.024236e-7 | 1.579951e-6 | 1.752796e-6 |
| Global | 512 | 2187 | 2.686982e-8 | 7.888607e-7 | 9.918340e-7 |
| Global | 4096 | 14739 | 6.805899e-9 | 3.935805e-7 | 5.119200e-7 |
| Adaptive | 64 | 375 | 1.024236e-7 | 1.579951e-6 | 1.752796e-6 |
| Adaptive | 197 | 1029 | 7.247669e-8 | 1.302705e-6 | 1.344178e-6 |
| Adaptive | 610 | 2901 | 3.277821e-8 | 8.451063e-7 | 9.550263e-7 |
| Adaptive | 1891 | 7434 | 1.246548e-8 | 5.064007e-7 | 6.047498e-7 |

The global L2 rates were 1.9305/1.9811 and H1 rates 1.0020/1.0031. Adaptive L2, H1, and indicator norms all decreased strictly. The final adaptive mesh used 50.44% of the 4096-cell global DoFs with 1.2867 times its H1 error and 1.8316 times its L2 error. Relative to the 512-cell global mesh, it used 3.399 times the DoFs and reduced L2/H1 errors to 0.4639/0.6419 times the global values. Thus this smooth MMS demonstrates working adaptive convergence but no universal efficiency advantage. It does not test physical strain jumps at composite interfaces.

Verification commands were:

```bash
./scripts/verify.sh build-resolved ab-resolved \
  --reference-run verification-runs/20261118T112247.213937Z-8536acf704b1-84891
./scripts/verify.sh check
cmake --build resolvedGrainCooling/build --target docs
```

The A/B build and nine cases passed in 59.0 s with zero scaled CSV difference, all 27 VTU files identical except timestamps, and identical convergence histories (`verification-runs/20261124T102228.344711Z-28cf1fbfc894-81431/`). The expanded unified gate passed all 19 targets in 140.9 s with 416.7 MiB peak child RSS (`verification-runs/20261124T102351.693772Z-28cf1fbfc894-83374/`). This included 17 unit tests, adaptive/global MMS, and active-damage adaptation. Doxygen passed with warnings as errors. The Release builds used deal.II 9.9.0 and the runner's default two solver threads. Protected inputs and archived results were unchanged; the intentional addition of the default-zero `AdaptiveRefinementInterval` parameter preceded these protected-file checks.

### Characteristic-length similarity: 2026-11-23

The study tested whether absolute domain size affects stress in the length-independent small-strain model. The expected similarity is `x,u ~ L`, with strain, stress, orientations, and damage invariant. All runs used the same 1,000-cell topology and group assignment, seed 20260905, periodic boundaries, current materials, frozen-`Cbar` quasi-Newton, Aitken coupling, SSOR CG at two threads, and relative linear tolerance `1e-8`. The complete ten-step history from 2000 to 1800 K was run at each length with both the tracked 200 MPa threshold and the isolated 60 MPa active-damage threshold.

`LengthOfTheBody` does not rescale the current mesh reader's coordinates. Instead of changing production code, the study generated identical-topology copies of the archived mesh with only nodal coordinates scaled. `verification-runs/length-study-assets-v1/manifest.json` records the source and scaled-mesh hashes and identical element sections. Exact run inputs reference these meshes.

| `L` (m) | 200 MPa run | 60 MPa run |
|---:|---|---|
| 0.01 | `verification-runs/20261123T101056.467475Z-01949bb31a6b-38171/` | `verification-runs/20261123T101101.911066Z-01949bb31a6b-38244/` |
| 0.1 | `verification-runs/20261123T101110.383853Z-01949bb31a6b-38348/` | `verification-runs/20261123T101115.637280Z-01949bb31a6b-38425/` |
| 1 | `verification-runs/20261123T101124.252746Z-01949bb31a6b-38522/` | `verification-runs/20261123T101129.609972Z-01949bb31a6b-38591/` |
| 10 | `verification-runs/20261123T101138.108503Z-01949bb31a6b-38690/` | `verification-runs/20261123T101143.460366Z-01949bb31a6b-38763/` |
| 100 | `verification-runs/20261123T101152.032362Z-01949bb31a6b-38864/` | `verification-runs/20261123T101157.341873Z-01949bb31a6b-38947/` |

All ten runs passed convergence and artifact checks with unchanged protected files. Relative to `L=1 m`, every physical macroscopic CSV column matched **exactly at written precision** for every length and both thresholds. All 36 invariant decoded VTU arrays also matched exactly: orientation, damage, scalar mechanical fields, macroscopic strain, and every full local/global stress and strain component. Coordinates and both displacement fields scaled by `L` with maximum relative error `8.1e-8`, attributable to Float32 VTU output. The acceptance tolerance was `2e-6`; the measured physical-field difference was zero.

Outer iterations and total CG iterations were also identical across lengths: 20 passes/2,891 iterations for 200 MPa and 29/3,360 for 60 MPa. Small differences remained only in near-zero mean-stress residuals and asymmetry diagnostics, which are not the physical similarity targets. Detailed per-case and per-field metrics are in `verification-runs/length-study-assets-v1/comparison.json`.

This supports the expected length independence for the tested four-decade range and model assumptions. It is not evidence for length-dependent fracture, gradient plasticity, surface physics, or sizes outside that range. The scaled-mesh experiment did not modify production code, the tracked input, material data, seed, or solver settings.

### Output-block refactor: 2026-11-23

At Git revision `01949bb31a6b` with the focused uncommitted output changes, `output_results()` was reduced to block orchestration and cell-field ownership/evaluation was separated from `DataOut` attachment. Field names, insertion order, values, and schemas were intentionally preserved.

Verification used:

```bash
./scripts/verify.sh build-resolved ab-resolved \
  --reference-run verification-runs/20261118T112247.213937Z-8536acf704b1-84891
./scripts/verify.sh check
cmake --build resolvedGrainCooling/build --target docs
```

The nine-case A/B build and all cases passed with zero scaled CSV difference and all 27 VTU files identical except timestamps (`verification-runs/20261123T100120.639694Z-01949bb31a6b-32411/`). The unified gate passed all 18 targets (`verification-runs/20261123T100249.425334Z-01949bb31a6b-33394/`), and Doxygen passed with warnings as errors. Protected inputs and archived results were unchanged.

### Solver profiling and benchmarks: 2026-11-20

This study measures the instrumented resolved-grain solver at Git revision `964c60474f241056824e9aa5240f70b5fb4ce96b` with the current uncommitted source changes. The host was the **current Ryzen 5 4500U** (6 physical cores, 8 MiB L3, 7.2 GiB RAM), not the older Ryzen 5 7500F/15 GiB machine used in `scaling_options.md`. The build was Release with deal.II `9.9.0-pre` and Trilinos ML. Do not compare these absolute times directly with archived runs using other hosts, materials, damage states, or output settings.

Common conditions were periodic boundaries, seed 20260905, frozen-`Cbar` quasi-Newton, Aitken coupling, relative linear tolerance `1e-8`, current Polewczyk elastic fits and constant secant CTEs, one final reduced field output, and sequential cases. Active-damage cases used the isolated 60 MPa threshold. AMG used two smoother sweeps unless explicitly marked otherwise; SSOR used relaxation 1.2. Process wall time is the primary timing. Timer sections can be nested and must not be summed as disjoint costs. Every accepted case below passed completion/convergence/artifact checks and left protected files unchanged. Each configuration was run once, so the tables contain measurements, not statistical timing distributions.

Instrumentation preservation was checked before benchmarking:

- nine-case A/B plus build: `verification-runs/20261120T113951.299836Z-964c60474f24-93961/`; all ten targets passed, every case had zero scaled CSV difference, identical convergence histories, and VTU equality except timestamps;
- unified gate: `verification-runs/20261120T114103.494302Z-964c60474f24-94164/`; all 18 targets passed, and Doxygen generation passed with warnings as errors.

#### Two-step 8,000-cell solver/thread sweep

All cases had 27,783 DoFs, four outer passes, and 22 linear solves. The 200 MPa threshold produced zero damage.

| Solver | Threads | Wall s | Setup s | Solve s | Total CG iterations | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| SSOR CG | 1 | 21.10 | 0.006 | 13.60 | 2254 | 267.9 |
| SSOR CG | 2 | 18.80 | 0.006 | 12.70 | 2254 | 271.6 |
| SSOR CG | 4 | **17.58** | 0.006 | 12.30 | 2254 | 277.3 |
| SSOR CG | 6 | 18.33 | 0.006 | 13.30 | 2254 | 280.8 |
| AMG CG | 1 | 19.19 | 3.86 | 7.70 | 620 | 341.1 |
| AMG CG | 2 | 17.12 | 3.67 | 7.37 | 620 | 353.2 |
| AMG CG | 4 | 15.67 | 3.50 | 6.91 | 620 | 361.5 |
| AMG CG | 6 | **15.13** | 3.49 | 6.75 | 620 | 364.9 |
| AMG CG, one sweep | 6 | 16.53 | 3.62 | 7.98 | 1000 | 360.7 |
| UMFPACK | 6 | 42.20 | 31.90 | 5.31 | 0 | 1574.0 |

AMG reduced CG work by 3.64x but required substantial setup. Its best case was 1.16x faster than the best SSOR case. One smoother sweep was not beneficial. UMFPACK was excluded from larger cases because factorization setup and memory already dominated at this size. CG/AMG macroscopic strain components agreed to approximately `5e-14` absolute; mean-stress residuals were below 0.06 Pa and should not dominate a physical comparison.

Evidence: `verification-runs/20261120T114343.938665Z-964c60474f24-94546/` for the eight two-sweep cases and `verification-runs/20261120T114720.541134Z-964c60474f24-94718/` for UMFPACK and one-sweep AMG.

#### Full active-damage 8,000-cell history

| Solver | Threads | Wall s | Setup s | Solve s | Linear solves | Total CG | Outer passes | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SSOR CG | 4 | **151.66** | 0.12 | 72.6 | 217 | 13733 | 70 | 276.4 |
| AMG CG | 6 | 166.14 | 60.1 | 40.6 | 198 | 3681 | 70 | 362.8 |

AMG reduced solve time by 1.79x but was 9.6% slower overall because hierarchy setup consumed 60.1 s. SSOR/AMG final mean damage was 0.09862998 and maximum damage 0.2948745; final mean/max damage agreed to approximately `1.2e-10`/`7.7e-9`. The complete histories agree in physical quantities to solver-level tolerances; near-zero mean-stress residuals and last-CG counters are not physical model outputs for this comparison.

Evidence: `verification-runs/20261120T115215.113932Z-964c60474f24-94825/` and `verification-runs/20261120T115446.910324Z-964c60474f24-94824/`. An earlier SSOR run (`20261120T114849.938559Z-964c60474f24-94777`) completed numerically but was marked `FAIL` by the benchmark harness because reduced output conflicted with a ten-PVD-snapshot baseline assertion. The driver was corrected to test active damage independently of output frequency and both cases were rerun; this was not a solver failure.

#### Two-step 64,000-cell finalists

All cases had 206,763 DoFs, four outer passes, and 22 linear solves. The 200 MPa threshold produced zero damage. These compare the best-known thread configuration for each solver from the 8,000-cell sweep, not preconditioners at equal thread count.

| Solver | Threads | Wall s | Setup s | Solve s | Total CG | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| SSOR CG | 4 | 252.13 | 0.09 | 222.0 | 5346 | 715.7 |
| AMG CG | 6 | **156.60** | 14.0 | 113.0 | 1333 | 1371.2 |

AMG gave a 1.61x overall speedup and reduced combined setup-plus-solve time from 222.1 to 127.0 s. Its CG count dropped by 4.01x, while peak RSS approximately doubled. Macroscopic `Ebar` differences were at most approximately `5e-13` absolute.

Evidence: `verification-runs/20261120T115832.268043Z-964c60474f24-94895/` and `verification-runs/20261120T120244.506868Z-964c60474f24-94894/`.

#### Full active-damage 64,000-cell history

| Solver | Threads | Wall s (min) | Setup s | Solve s | Linear solves | Total CG | Outer passes | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SSOR CG | 4 | 2186.26 (36.4) | 1.15 | 1360 | 271 | 32951 | 101 | 714.3 |
| AMG CG | 6 | **1817.73 (30.3)** | 349.0 | 771 | 269 | 9431 | 101 | 1418.7 |

AMG gave only a 1.20x overall speedup in the full history: solve time fell by 1.76x and total CG work by 3.49x, but setup consumed 349 s (19.2% of AMG wall time). Both solvers had six `Cbar` rebuilds and identical outer-pass counts by temperature step: `2, 2, 2, 2, 2, 4, 8, 22, 29, 28`. Steps 8–10 therefore account for 79 of 101 passes and are the primary outer-acceleration target.

Final mean damage was 0.08100395 and maximum damage 0.4572455. Across complete histories, maximum damage agreed within `5.1e-9`; excluding residual norms, asymmetry diagnostics, and last-CG counters, the largest scaled physical CSV difference was `7.2e-9`. This supports solver equivalence within the configured nonlinear/linear tolerances, not bitwise identity.

The practical next solver candidate is **safeguarded AMG hierarchy reuse across nearby damage states**, not merely enabling AMG. Even eliminating all AMG setup would reduce this run only from 1818 to about 1469 s (1.24x additional); setup reuse must therefore be combined with solve or outer-iteration improvements for a larger gain. Linear setup plus solve remains about 62% of wall time in both full 64,000-cell cases, so solver-only changes have a strict Amdahl ceiling of roughly 2.6x before other work. High-damage outer acceleration and the substantial damage/stress-integration costs remain independent targets.

Evidence: `verification-runs/20261120T120636.452421Z-964c60474f24-94973/` and `verification-runs/20261120T124302.840951Z-964c60474f24-94972/`. No production default, material input, seed, tolerance, or archived result was changed. No matrix-free, MPI, monolithic-Newton, or adaptive-tolerance implementation was benchmarked.

### Fresh local bootstrap: 2026-11-17

The final unified bootstrap gate passed at Git revision `8536acf704b18734fb5032841e38bdfe1cf160b9` with the new uncommitted workflow files and the pre-existing uncommitted `AGENTS.md` session-protocol edit. No C++ source, tracked input, or archived result was changed.

Environment recorded inside the existing container:

- Ubuntu 22.04.5 LTS, GCC 11.4.0, CMake 3.28.3, and Python 3.10.12;
- deal.II `9.9.0-pre`, short revision `20f665c7ab`, installed at `/usr/local`; this satisfies the CMake minimum of 9.8.0 and is not a 9.8.0 build;
- MPI, TBB, UMFPACK, Trilinos, and Trilinos ML enabled;
- NumPy 1.21.5, SciPy 1.8.0, and Matplotlib 3.5.1.

Actual final command:

```bash
./scripts/verify.sh env build mms-small uniaxial-small smoke-resolved smoke-hopg
```

Evidence: `verification-runs/20261117T141315.087543Z-8536acf704b1-1806/`. This directory is intentionally Git-ignored local evidence; its `summary.json`, `manifest.json`, `commands.json`, logs, exact inputs, CSV files, and plots are the primary run record.

| Target | Fresh result |
|---|---|
| Four builds | PASS, Release; incremental builds in the final gate, after successful clean builds in the earlier bootstrap invocation |
| `mms-small` | PASS in 22.2 s; 20 completed rows, 1,000/8,000 cells; L2/H1/L-infinity rates 1.9996/1.0196/1.9674; largest relative final-error difference from the archived rows was 0.000324% |
| `uniaxial-small` | PASS in 51.4 s; 10/20/40 steps completed; final damage 0.687177/0.688889/0.689688; fitted order 1.0779; maximum spatial spread 6.06448e-12; maximum algebraic stress mismatch 0.00211972 Pa |
| `smoke-resolved` | PASS in 2.5 s; 1,000 cells, two converged steps to 1960 K; consistent CSV/PVD output; zero damage in this short interval |
| `smoke-hopg` | PASS in 3.8 s; 1,000 cells, two steps to 2400 K; consistent macroscopic/stress-statistics CSV and PVD output; damage identically zero |

The final run used two build jobs, two solver threads, and sequential tests. Its largest-child RSS high-water mark was 248,396 KiB; this is not a measurement of aggregate host memory use. The earlier clean-build invocation reached 1,720,580 KiB during compilation.

Explicitly skipped under the approved resource limit:

- the 64,000-cell MMS level;
- uniaxial step sizes 0.0125 and 0.00625 (80 and 160 steps);
- all large production baselines and refined damage studies.

These fresh results cover only the reduced configurations listed here. The resolved-grain smoke interval did not activate damage, and neither smoke test is experimental validation or a replacement for the copied-source MMS/uniaxial checks.

### Current-material active-damage baseline: 2026-11-18

The pre-refactor resolved-grain baseline is reproducible with:

```bash
./scripts/verify.sh damage-resolved
```

Evidence: `verification-runs/20261118T093735.134221Z-8536acf704b1-29756/`, at Git revision `8536acf704b18734fb5032841e38bdfe1cf160b9` with uncommitted workflow changes. The isolated input preserves the tracked periodic 1,000-cell configuration, seed, current Polewczyk elastic fits, constant secant CTEs, solver settings, and ten 20 K steps from 2000 to 1800 K. Its only scientific change is `StressThreshold = 60 MPa`, approved to activate damage with the current materials; the tracked input remains at 200 MPa.

The target passed in 12.7 s using two threads, with a 225,088 KiB largest-child RSS high-water mark. All ten steps converged without warnings, all ten PVD fields and the macroscopic CSV were consistent, no protected files changed, and damage was finite and monotone. Damage first appeared at 1860 K; at 1800 K the mean and maximum damage were 0.117217 and 0.166286. The 60 MPa threshold is a numerical baseline choice, not a calibration or experimental validation.

An initial otherwise-identical 200 MPa run also completed all ten steps but had zero damage, with maximum local `sigma_33 = 88.98 MPa`; its evidence is retained in `verification-runs/20261118T093504.373533Z-8536acf704b1-28404/`. The archived active-damage run under `resolvedGrainCooling/results/bc-resolution-sweep-cte-qn/periodic_01cpg_seed20260905/` used both constant CTEs and older constant elasticity, so it is historical context rather than a numerical regression target for this baseline. The run manifest, exact input, commands, logs, and numerical artifacts hold the detailed evidence.

### Resolved-grain modular refactor A/B: 2026-11-18

The accepted pre-refactor reference is `verification-runs/20261118T112247.213937Z-8536acf704b1-84891/`, generated at Git revision `8536acf704b18734fb5032841e38bdfe1cf160b9` with:

```bash
./scripts/verify.sh ab-resolved
```

All nine reference cases passed in 68.968 s with two solver threads, sequential tests, and an 8 GiB per-process address-space limit. Its largest-child RSS high-water mark was 288,572 KiB. No protected files changed.

The final modular source was built and compared against that unchanged reference with:

```bash
./scripts/verify.sh build-resolved ab-resolved \
  --reference-run verification-runs/20261118T112247.213937Z-8536acf704b1-84891
```

Final evidence: `verification-runs/20261118T114600.232456Z-8536acf704b1-97289/`. The Release build and all nine cases passed in 95.9 s total. The combined invocation's largest-child RSS was 1,295,340 KiB during compilation; the preceding run-only modular comparison peaked at 289,000 KiB. The run used the same resources and deal.II installation as the reference. No protected input or archived result changed.

Across all cases, the comparator covered 34 macroscopic CSV rows and 27 VTU fields. Every CSV value matched exactly at the written precision (`max_scaled_csv_difference = 0`), integer columns and convergence/macroscopic iteration histories were identical, PVD sequences matched, and every VTU byte matched except the independently varying deal.II generation timestamp line. Both active-damage cases ended at mean/max damage `0.11721722717` / `0.16628639651`; the refinement case completed with 8,000 cells. The uniform-orientation case also passed its independent analytical `Ebar` and Kelvin `Cbar` checks.

Doxygen 1.9.1 documentation was generated successfully with warnings treated as errors:

```bash
cd resolvedGrainCooling
cmake --build build --target docs
```

The resulting HTML is under `resolvedGrainCooling/build/doxygen/html/`. Graphviz output is disabled because `dot` is not installed. This gate covers the refactor configurations only: HOPG and the separate MMS/uniaxial programs were not changed or rerun, large production studies remain excluded, and no experimental validation or new physical verification is implied.

#### Orchestration and interface-documentation follow-up: 2026-11-19

At Git revision `964c60474f241056824e9aa5240f70b5fb4ce96b`, `ElasticProblem::run()` was reduced to four orchestration calls, helpers were moved to their responsible modules, and all resolved-grain method declarations received Doxygen contracts. The project policy is `docs/development-policy.md`; the accompanying development skill is `.kimi-code/skills/fea-development/SKILL.md`.

The same nine-case command and accepted reference were rerun:

```bash
./scripts/verify.sh build-resolved ab-resolved \
  --reference-run verification-runs/20261118T112247.213937Z-8536acf704b1-84891
```

Evidence: `verification-runs/20261119T111607.415971Z-964c60474f24-75769/`. The Release build and all nine cases passed in 126.8 s, including 57.2 s of compilation. Two build jobs and two solver threads were used with an 8 GiB per-process limit; largest-child RSS was 1,291,900 KiB during compilation. Every case again reported `max_scaled_csv_difference = 0`, with identical convergence histories and all 27 VTU fields matching apart from generation timestamps. No protected files changed. Doxygen generation also passed with warnings treated as errors.

This follow-up does not extend scientific verification coverage or modify HOPG, the copied MMS/uniaxial programs, tracked inputs, material data, or numerical settings.

### Unified production-linked verification: 2026-11-19

At Git revision `964c60474f241056824e9aa5240f70b5fb4ce96b` with the then-current uncommitted source changes, the authoritative command was:

```bash
./scripts/verify.sh check
```

Evidence: `verification-runs/20261119T135752.200296Z-964c60474f24-163993/`. All 18 required targets passed in 132.2 s of summed command wall time, with two build jobs, two solver threads, sequential tests, and an 8 GiB per-process limit. The largest-child RSS high-water mark was 1,321,104 KiB during compilation. No target was skipped and no protected file changed. The run contains `summary.json`, `junit.xml`, GoogleTest XML, exact inputs, logs, and numerical artifacts.

The gate included 14 production-linked GoogleTest cases, production-source temperature-dependent MMS, the reduced copied-source MMS and uniaxial suites, active resolved-grain damage, HOPG smoke, and seven direct analytical resolved-grain cases. The new MMS used 64, 512, and 4096 cells. L2 errors were `1.024236e-7`, `2.686982e-8`, and `6.805899e-9`, with successive rates 1.9305 and 1.9811; H1 errors were `1.579951e-6`, `7.888607e-7`, and `3.935805e-7`, with rates 1.0020 and 1.0031. SymPy generated the displacement, analytic gradients, spatial temperature, and forcing from the full temperature-dependent thermoelastic stress divergence.

The two-phase laminate used prescribed orthogonal grain orientations and independently solved strain compatibility, interface traction continuity, and zero average stress with SymPy. Its final mean-stress norm was `1.224e-5 Pa` using exact periodic condensation and the direct solver. Clamped, traction-free, periodic-uniform, and exact zero-CTE cases also passed. In the zero-CTE cases, all reported macroscopic strain components were zero to `1e-12`, mean-stress norms were below `1e-6 Pa`, and damage was exactly zero under periodic, free-surface, and clamped boundaries. The checker did not compare every nodal displacement to zero.

The damage-kernel regression covered the coupled-stress counterexample from the audit, for which the old frozen-stress partition missed both admissible roots. The implementation retained the old path when valid and used a coupled-residual bracketing fallback otherwise. Zero-norm convergence and positive-definiteness checks were added without changing previously valid baseline results.

The final nine-case A/B command was:

```bash
./scripts/verify.sh build-resolved ab-resolved \
  --reference-run verification-runs/20261118T112247.213937Z-8536acf704b1-84891
```

Evidence: `verification-runs/20261119T140136.363117Z-964c60474f24-166352/`. The build and all nine cases passed in 54.0 s; every case reported `max_scaled_csv_difference = 0`, convergence and macroscopic iteration histories matched, and all VTU fields matched except timestamps. Largest-child RSS was 290,132 KiB and protected files were unchanged. Doxygen generation and all 15 discovered CTest tests (14 unit plus production MMS) also passed.

A final combined invocation on the delivered driver,

```bash
./scripts/verify.sh check \
  --reference-run verification-runs/20261118T112247.213937Z-8536acf704b1-84891
```

passed all 18 required targets in 109.0 s with a 480,844 KiB largest-child RSS high-water mark; its JUnit report contains 31 tests with zero failures or skips. Evidence: `verification-runs/20261119T140812.883855Z-964c60474f24-170195/`. Existing uniform/damage A/B comparisons again had zero scaled CSV difference, while new analytical cases correctly reported that no historical A/B counterpart was available.

This remains reduced-scale verification. The 64,000-cell copied-source MMS level, 80/160-step uniaxial cases, and large production studies remain explicitly deferred. The copied-source MMS/uniaxial tests do not replace the production-linked tests; experimental validation, general nonuniform-damage analytical solutions, and full HOPG migration remain outside this gate.

### Archived copied-source MMS convergence

At the final temperature step, the archived `mmsSandbox/mms_convergence_data.json` contains:

| Cells | L2 displacement error | H1 seminorm error | L-infinity error |
|---:|---:|---:|---:|
| 1,000 | 1.23566e-6 | 2.70120e-5 | 2.79240e-6 |
| 8,000 | 3.09003e-7 | 1.33240e-5 | 7.14046e-7 |
| 64,000 | 7.71554e-8 | 6.63367e-6 | 1.79742e-7 |

Observed rates across the two successive refinements are:

| Norm | 1,000 to 8,000 | 8,000 to 64,000 | Expected Q1 trend |
|---|---:|---:|---:|
| L2 | 2.000 | 2.002 | 2 |
| H1 seminorm | 1.020 | 1.006 | 1 |
| L-infinity | 1.967 | 1.990 | Approximately 2 here |

These results support correctness of the archived assembled stiffness and thermal-load terms for the manufactured, temperature-independent problem. They do not verify current temperature-dependent elastic/CTE functions, damage, periodic homogenization, random orientations, or the HOPG fork. The reduced regression target compares against the 1,000/8,000-cell values; see [verification.md](verification.md#other-targets-in-the-unified-gate) for current acceptance criteria.

### Archived uniaxial damage convergence

The independent reference gives final damage `0.6904145198`. Archived finite-element results are:

| Pseudo-time step | Final damage | Absolute final error | Observed order from previous row |
|---:|---:|---:|---:|
| 0.1 | 0.687177 | 3.23752e-3 | — |
| 0.05 | 0.688889 | 1.52552e-3 | 1.086 |
| 0.025 | 0.689688 | 7.26520e-4 | 1.070 |
| 0.0125 | 0.690062 | 3.52520e-4 | 1.043 |
| 0.00625 | 0.690241 | 1.73520e-4 | 1.023 |

The least-squares observed order over all five step sizes is approximately 1.056, consistent with backward Euler. The largest archived spatial damage spread is below `1e-11`. The largest absolute algebraic stress mismatch is approximately `3.61e-3 Pa`, about `1.8e-11` times the 200 MPa threshold, using the test's tight linear-solver tolerance.

These results support the archived damage update and stress–damage coupling in a self-limiting, displacement-controlled homogeneous test. They do not verify load-controlled response, general multiaxial damage, shear-driven mechanisms, heating/crack closure, nonuniform damage fields, or physical calibration. The reduced current target uses only the first three step sizes; see [verification.md](verification.md#other-targets-in-the-unified-gate).

## Random-polycrystal versus HOPG cooling: 2026-11-23

This study compared one damage-free thermoelastic step from 2500 to 300 K for the same 1,000 crystallites with uniform-sphere random orientations and the existing HOPG-like `mosaicGaussian` distribution. The HOPG spread was 0.5 degrees standard deviation per tilt component (not FWHM); the realized component deviations were 0.5044 and 0.5037 degrees. Both cases used seed 20260905, periodic boundaries, exact seven-solve periodic condensation, AMG with two smoother sweeps, four WorkStream threads, relative linear tolerance `1e-8`, and 1, 8, or 64 elements per grain (1,000, 8,000, or 64,000 cells). Resolved-grain damage was disabled exactly with `a_kineticParam=0`; HOPG used `DamageEnabled=false`. Every completed CSV row has mean and maximum damage exactly zero.

Both forks used identical material expressions in each paired run. To avoid extrapolation below 1000 K, this run-specific study selected full-range fits rather than copying either tracked baseline unchanged: Marsden `einstein1c_full` for basal CTE and `einstein2_full` for c-axis CTE, both secant and referenced to 2500 K; Polewczyk `quadratic_full` for C13/C44 and the recommended full-range fits for C11/C12/C33. The selected c-axis fit has maximum relative instantaneous-fit error 0.601% over 300–2500 K. The basal fit has maximum absolute error 0.0244e-6/K, but large relative error near its CTE zero crossing. The full-range C13/C44 selections have maximum relative errors 17.6% and 24.0%, respectively, against the digitized MD data; their use avoids extrapolation but does not make the material inputs highly accurate.

At 300 K, the independent secant quantities are:

| Quantity | Basal (`a`) | c-axis (`c`) |
|---|---:|---:|
| Secant CTE (1/K) | 8.45110e-7 | 3.442394e-5 |
| Free-crystal strain from 2500 to 300 K | -0.001859242 | -0.075732671 |

The c-axis contraction is approximately 7.57%, outside a reassuring small-strain regime. The following GPa-scale residual stresses are therefore conditional results of the current small-strain, damage-free constitutive model and digitized fits, not validated predictions for real graphite cooled over this interval.

The comparison used the same post-processing for both forks: each cell's stress tensor was averaged over its eight quadrature points, scalar measures were derived from that averaged tensor, and unweighted statistics were formed over cells. All cells have equal volume in each mesh. deal.II replicates each cell value at eight VTU vertices; this equal replication does not change the distribution. Percentiles below use the first sorted sample reaching the requested cumulative fraction. These are cell-averaged statistics, not the HOPG-only quadrature-point statistics. All stresses in the table are MPa.

| Cells | Orientations | `sigma_33` RMS | `sigma_33` p01–p99 | Basal-shear RMS | von Mises RMS |
|---:|---|---:|---:|---:|---:|
| 1,000 | Random | 1971.9 | 1793.2 to 2106.9 | 1.138 | 3491.6 |
| 1,000 | HOPG | 0.355 | -0.761 to 0.902 | 0.396 | 8.425 |
| 8,000 | Random | 1838.5 | 1421.8 to 2119.7 | 2.514 | 4024.6 |
| 8,000 | HOPG | 0.567 | -1.366 to 1.334 | 0.391 | 6.789 |
| 64,000 | Random | 1726.3 | 1023.2 to 2155.4 | 4.642 | 4507.9 |
| 64,000 | HOPG | 0.660 | -1.724 to 1.694 | 0.386 | 6.476 |

At 64,000 cells, the random/HOPG RMS ratios are 2613.7 for local c-axis normal stress, 12.02 for basal shear, and 696.0 for von Mises stress. Random `sigma_33` has mean 1711.4 MPa and is almost entirely tensile at quadrature points; HOPG `sigma_33` has mean 0.010 MPa and a nearly symmetric tension/compression distribution. In contrast, the basal-shear contrast is modest because the selected C44 is only 0.223 GPa at 300 K. A simple scale estimate using C33 = 28.98 GPa and the approximately 0.068 unaccommodated random-polycrystal c-axis strain gives about 2 GPa, consistent with the computed normal-stress RMS.

The 64,000-cell macroscopic normal strains were `(-0.006900, -0.007729, -0.007538)` for random orientations and `(-0.0018546, -0.0018545, -0.0757417)` for HOPG. HOPG therefore remains close to free-crystal contraction, with axial/transverse differences of approximately 0.012%/0.26% from the independent thermal strains. Random-orientation macroscopic strain changes substantially with mesh resolution and should not be approximated by the simple orientation average of eigenstrain, -0.0264837. Across all six runs, macroscopic mean-stress norms were at most 8.0e-5 Pa and Cbar asymmetry at most 1.38e-10. Near-zero macroscopic stress is a periodic free-cooling equilibrium condition, not evidence of low local residual stress.

From 8,000 to 64,000 cells, random RMS `sigma_33`, basal shear, and von Mises stress changed by -6.10%, +84.65%, and +12.01%; the corresponding HOPG changes were +16.45%, -1.14%, and -4.61%. Thus the orientation contrast is unambiguous, but the random stress fields—especially shear and point extrema—are not demonstrated to be mesh converged. HOPG quadrature-point RMS values at 64,000 cells were 0.784 MPa for `sigma_33`, 0.386 MPa for basal shear, and 6.871 MPa for von Mises stress; these use a different sampling definition from the paired table.

Runs used Release executables with deal.II 9.9.0 at Git HEAD `01949bb31a6b` plus the uncommitted output-refactor state recorded in each manifest. All six passed completion, final-temperature, zero-damage, artifact, and log-warning checks; protected inputs/material files were unchanged. Resources were:

| Cells | Random wall (s) | Random peak RSS (MiB) | HOPG wall (s) | HOPG peak RSS (MiB) |
|---:|---:|---:|---:|---:|
| 1,000 | 2.88 | 225.8 | 3.52 | 231.8 |
| 8,000 | 10.87 | 349.3 | 30.23 | 350.8 |
| 64,000 | 118.50 | 1256.5 | 297.76 | 1316.2 |

Evidence and reproduction artifacts:

- small-level run: `verification-runs/20261123T141349Z-01949bb31a6b-orientation-cooling/`;
- large-level run: `verification-runs/20261123T141624Z-01949bb31a6b-orientation-cooling/`;
- consolidated data: `verification-runs/orientation-cooling-2500-300-comparison.json` and the corresponding CSV;
- plot: `verification-runs/orientation-cooling-2500-300-comparison.png`;
- drivers and exact per-case inputs/logs are preserved in the run directories and `verification-runs/orientation_cooling_driver.py` / `summarize_orientation_cooling.py`.

An initial 64,000-cell attempt with a 2 GiB address-space cap failed during setup with `std::bad_alloc` before a solve (`verification-runs/20261123T141519Z-01949bb31a6b-orientation-cooling/`). Both cases passed when rerun sequentially with a 3 GiB cap. This was a resource-limit failure, not a numerical non-convergence result. No production source, tracked baseline input, material data, orientation seed, or solver tolerance was changed for this study.

## Latest HOPG mosaic-spread study

Primary report: `hopgCooling/results/mosaic-spread/summary.md`

Configuration and scope:

- archived at HEAD `67dd766`, 2026-10-12;
- 1,000 crystallites, 64 elements per crystallite, 64,000 cells;
- periodic boundary conditions;
- cooling from 2500 to 1000 K;
- Polewczyk temperature-dependent elastic fits and Marsden secant CTE fits referenced to 2500 K;
- damage disabled;
- mosaic component standard deviations 0.25, 0.5, and 1 degree;
- one shared orientation seed, so the tilt realization is scaled rather than independently resampled.

At 1000 K, the archived RMS-stress-versus-sigma log-log exponents are:

| Stress measure | Fitted exponent |
|---|---:|
| Basal shear `tauBasal` | 0.999 |
| Local `sigma33` | 1.135 |
| Maximum basal-plane principal stress | 1.861 |
| Minimum basal-plane principal stress | 1.883 |
| von Mises stress | 1.833 |

These support approximately linear basal-shear scaling and near-quadratic scaling of the basal-plane principal and von Mises RMS stresses for this small-tilt, shared-realization study. Local `sigma33` grew more weakly, with exponent 1.135. None of these are universal HOPG laws: realization scatter, mesh sensitivity, larger tilts, damage, and experimental calibration remain separate questions.

The full report contains percentile/extrema tables and links to the archived per-run inputs, logs, and CSV data. `hopgCooling/README.md` supplies additional scientific interpretation and limitations.

## Resolved-grain numerical and performance evidence

### Frozen-`Cbar` quasi-Newton

Report: `resolvedGrainCooling/results/quasi-newton-verification.md`

In the dated nine-run comparison, exact and frozen-`Cbar` paths agreed to a reported worst output disagreement of `6.9e-7`, against a damage fixed-point tolerance of `1e-5`. The largest reported case showed a 7.8-times speedup at 64 elements per grain, with fewer linear solves and one `Cbar` rebuild in that run.

This is configuration-specific performance evidence, not a guaranteed scaling law. The reported `Cbar` can be the frozen value; rebuild it before quoting converged homogenized stiffness.

### Aitken acceleration

Report: `resolvedGrainCooling/results/aitken-study/README.md`

The archived high-damage case reported approximately 2.05-times fewer solves and 2.16-times lower wall time, with nearly identical converged fields. The study found the benefit grew as accumulated damage made the fixed point dominate cost. This does not establish the same benefit in low-damage or damage-free HOPG runs.

### HOPG solver selection

`hopgCooling/configure_input.py` and `hopgCooling/README.md` record short measured comparisons that motivated AMG and exact seven-solve condensation for the near-single-crystal HOPG case. Frozen-`Cbar` iteration performed poorly there because temperature-dependent stiffness changed enough between steps to trigger rebuilds. Do not generalize this ranking to the resolved random polycrystal, where the tracked baseline uses CG and frozen-`Cbar` quasi-Newton.

### Boundary, resolution, seed, and CTE-coupling studies

- `resolvedGrainCooling/results/README.md` and the sweep subfolders contain boundary-condition, resolution, and realization studies.
- `resolvedGrainCooling/results/cte-coupling-README.md` examines damage coupling to `alpha_33` and its weak homogenized-CTE response in those configurations.
- `resolvedGrainCooling/plot_cte_comparison.py` plots that comparison.

Several headline results predate the current elastic fits or the present tracked CTE baseline. Earlier claims about damage localization and effective CTE were explicitly corrected in the reports; do not resurrect the superseded interpretations.

## Current documentation-status index

| Existing document | How to use it now |
|---|---|
| `hopgCooling/README.md` | Valuable detailed companion to the 2026-10-12 HOPG study. Use with its configuration and limitations; root `AGENTS.md`/`docs/` govern current-state conventions. |
| `resolvedGrainCooling/README.md` | Useful solver, grain/mesh, and uniform-orientation notes. Statements that later features are inherited unchanged are historically scoped. |
| `polycrystalCooling/README.md` | Early model rationale and project history. Contains older material data, performance estimates, and plans; not current operational guidance. |
| `resolvedGrainCooling/homogenization.md` and `polycrystalCooling/homogenization.md` | Byte-identical detailed periodic derivation. Retain as mathematical background. Their recovery section uses stale local `sigma_zz` notation; current convention is local `sigma_33`. Historical temperature-independent statements are not current baseline descriptions. |
| `resolvedGrainCooling/optimization_review.md` | Dated 2026-09-23 design review. Its frozen-`Cbar` recommendation has since been implemented and verified; it is not a pending-task list. |
| `resolvedGrainCooling/scaling_options.md` | Long-term performance/MPI/matrix-free background. Some projections and recommendations were superseded by the optimization review and later quasi-Newton work. |
| `resolvedGrainCooling/thermodynamic_potential.md` | Useful constitutive-potential derivation and discussion of dissipation/crack closure. Section 7's temperature-independent description is outdated for current elastic data and HOPG CTE; archived consistency observations are not universal proofs. |
| `resolvedGrainCooling/cte_integrated_thermal_strain.md` | Parked proposal dated 2026-10-02. Current code still uses total secant thermal strain; do not describe integrated thermal strain as implemented. |
| `materialData/*/README.md` | Primary detailed provenance companions, summarized and corrected for current baseline usage in [material-data.md](material-data.md). |
| `polycrystalCooling/results/2026-09-11-baseline/README.md` | Historical baseline using older/placeholder CTE data. |

## Conclusions that should not be drawn from the archive

- Adequate-looking residual-stress fields are not experimental validation.
- Mesh convergence in MMS does not verify damage or temperature-dependent production data.
- One orientation seed does not quantify realization uncertainty.
- One solver timing does not establish performance on another boundary condition, anisotropy regime, mesh, or damage state.
- Damage growth under the assumed kinetic law does not establish physical Mrozowski-crack evolution.
- Effective-property trends from older constant/placeholder CTE runs are not automatically current-model results.

## Research and engineering priorities requiring explicit selection

The documentation audit does not assign these priorities itself:

1. Define the observables by which crystallite simulations will formalize a mechanical graphite domain.
2. Decide the resolved-grain CTE baseline and complete its provenance.
3. Calibrate or bound damage parameters and define validation data.
4. Establish a shared regression architecture so verification executes current production code rather than drifting copies.
5. After behavior-preserving cleanup, consider deliberate deduplication of the resolved-grain/HOPG solver lineage.
6. Revisit integrated thermal strain, crack closure, shear/inelastic mechanisms, and geometric realism only as separately approved scientific developments.
