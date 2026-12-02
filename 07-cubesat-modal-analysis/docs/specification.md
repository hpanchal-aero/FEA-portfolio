# Project 07 Specification: CubeSat Modal Analysis

Status: scope and baseline geometry approved 2026-11-28. Decisions D10 (payload rotary inertia, 2026-11-29) and D11 (variant C window pattern, 2026-11-30) were taken during implementation and are recorded in section 2 and section 4. Verification results are in section 9.1.

## 1. Research question and objective

Research question: how does the structural architecture of a 1U CubeSat influence its natural frequencies and mode shapes?

Objective: determine the first 20 natural frequencies, the mode shapes and the effective modal masses of five structural variants, for three total-mass cases, and compare them. Every number is backed by the verification plan in section 9.

## 2. Decisions

| ID | Topic | Chosen | Declined |
|---|---|---|---|
| D1 | Geometry basis | An actual 1U CubeSat structure built to the CubeSat Design Specification Rev. 14.1 | A simplified rail-and-panel model |
| D2 | Payload | A simple payload mass is included, because a real CubeSat's response depends on its internal mass | Bare structure only |
| D3 | Role of the published standard | Confirms the geometry is a legitimate 1U CubeSat (geometry compliance); it does not validate the frequencies | Validating the frequencies against published papers |
| D4 | Architectures | Variants A, B and C plus a panel thickness sweep (section 4) | A, B and C only; two architectures only |
| D5 | Total mass | 1.33 kg baseline with 1.0 kg and 2.0 kg sensitivity cases | 2.00 kg only; 1.00 kg only |
| D6 | Payload mount | A lumped mass at the centre held by four tie rods between the two end plates | Lumped mass tied to the inside of the rails; rigid payload block bonded to the end plates |
| D7 | Independence | The project is built from scratch; no geometry, files or pipeline are reused from earlier projects | Reusing earlier geometry |
| D8 | Baseline geometry (variant A) | Four square rails, two notched end plates recessed behind the rail ends, four flush side panels, all bonded into one body (section 3) | Different standoff or end-plate thickness; panels recessed behind the rails |
| D9 | Tie rods | Four M3 (3 mm) stainless steel rods, 100 mm long, at (+/-35, +/-35) mm | M2 and M4 rods |
| D10 | Payload rotary inertia (2026-11-29) | Eight point masses of one eighth of the payload mass each, at the corners of a box scaled to the rotary inertia of a uniform 90 mm x 90 mm x 80 mm block (the block envelope is an assumption), rigidly tied to the rod group at z = 0. Replaces the single translation-only point mass, which placed the payload torsion mode far too high in the first coarse run | A single point mass; a solid payload block of elements |
| D11 | Variant C window pattern (2026-11-30) | One centred rectangular window in each of the four side panels, all identical, end plates closed, sized to remove about half of each panel's area. The CDS prescribes no pattern | A grid of circular lightening holes; windows on two opposing panels only |
| D12 | Reading of V5 | The criterion (15 %) applies to every case as written: met for A and C, not met for B, and reported that way | Scoping V5 to A and C only; loosening the limit to 20 % |
| D13 (2026-12-02) | Effective modal mass | Computed by an own script from the eigenvectors and lumped nodal masses, verified on the isolated rail cantilever; the table printed by CalculiX is not used (section 9.1) | Dropping effective modal mass; diagnosing the CalculiX table first |

Assumptions made by the author (not review decisions):

- A1: boundary condition. The headline results use a fixed base: the contact areas of the four rail ends on the -Z side (6.5 mm x 6.5 mm, CDS 2.2.8) are fully fixed. This is a provisional idealisation of the launch interface and is finalised once the geometry exists. A free-free solve is used for verification only.
- A2: material properties are typical values (section 6).
- A3: toolchain. Gmsh 4.15.2 through its Python API builds the geometry and mesh; CalculiX 2.23 solves; Python post-processes.

## 3. Geometry basis

The structure is built to the CubeSat Design Specification Rev. 14.1 (CP-CDS-R14.1, February 2022) and its 1U drawing (CDS-14-001, Rev. 14). Coordinates follow the drawing: the origin is the geometric centre, Z runs along the long axis and the -Z face enters the dispenser first.

### 3.1 Envelope (drawing CDS-14-001)

- 100.0 mm x 100.0 mm across the rails and 113.5 mm overall in Z. The title block gives the tolerance on one-decimal dimensions as +/-0.1 mm.
- Rail width at least 8.5 mm (Detail B) and rail end contact at least 6.5 mm x 6.5 mm on the +/-Z faces (Detail A).
- Standoff dimension "(0.5 - 7.0)" at the +/-Z faces, read here as the recess between the rail end and the body face; the range 0.5 mm to 7.0 mm is treated as allowed. This is an interpretation of the drawing.

### 3.2 Baseline geometry (variant A, 2 mm panels)

| Item | Value |
|---|---|
| Rails | four square bars, 8.5 mm x 8.5 mm, 113.5 mm long, at the corners (outer faces at +/-50.0 mm); the outer corner long edge of each rail (at x, y = +/-50.0 mm) is rounded to r = 1 mm; the other rail edges are joined to plates and panels and stay sharp |
| End plates | two, 3 mm thick, 100 mm x 100 mm with the four rail corners (8.5 mm x 8.5 mm) notched out; outer faces at z = +/-53.0 mm, so the standoff is 3.75 mm and the body between the plate outer faces is 106.0 mm |
| Side panels | four, 83 mm x 100 mm x 2 mm, between adjacent rails and between the end plates (z = +/-50.0 mm), flush with the rail outer faces (zero protrusion) |
| Joints | rails, end plates and panels are fused into one solid |
| Tie rods | four, 3 mm diameter, 100 mm long, at (x, y) = (+/-35, +/-35) mm, between the inner faces of the end plates |
| Payload | eight point masses (D10) at the corners of a box representing a uniform 90 mm x 90 mm x 80 mm block centred at the origin, rigidly coupled to the four rods at z = 0 |

### 3.3 CDS rules checked by script

| Rule | Strength | Requirement | Check |
|---|---|---|---|
| 2.2.3 | shall | no component on the yellow sides protrudes more than 6.5 mm from the rail plane | measured on the model (0 mm in the baseline) |
| 2.2.5 | shall | rail width at least 8.5 mm | measured on the model |
| 2.2.8 | shall | rail end contact at least 6.5 mm x 6.5 mm on the +/-Z faces (waivable under 2.2.8.1) | measured on the model |
| 2.2.11 | shall | centre of gravity within +/-2 cm of the geometric centre on X, Y and Z (Table 2, 1U) | computed from the model |
| 2.2.7 | should | rail edges rounded to a radius of at least 1 mm | measured on the model: met on the corner edge, not on the edges of the 3.75 mm standoff stubs |
| 2.2.9 | should | at least 75 % of the rail length in contact with the dispenser | measured (the rails are continuous, so 100 %) |
| 2.2.10 | note | typical maximum mass 2.00 kg for 1U (Table 1); larger masses may be accepted per mission | computed from the model |
| 2.2.12 | should | aluminium alloy structure (7075, 6061, 6082, 5005 and 5052 are typical) | by specification |
| 2.2.6 | should | surface roughness below 1.6 um | not modelled |
| 2.2.13 | shall | hard anodizing of external aluminium surfaces that touch the dispenser | not modelled |

## 4. Architectures

The rails and end plates are identical in every variant; only the side panels change.

| Variant | Side panels |
|---|---|
| A | four closed panels, 2 mm baseline |
| A (1 mm) | four closed panels, 1 mm |
| A (3 mm) | four closed panels, 3 mm |
| B | none (open frame: rails and end plates only) |
| C | four panels of 2 mm, each with one centred rectangular window of 57 mm (width) x 74 mm (height, along Z): 13 mm margin to the rails and end plates, 50.8 % of the 83 mm x 100 mm panel area removed, sharp corners; end plates closed (D11) |

## 5. Mass and payload model

- The total satellite mass is the structure, the tie rods and the lumped payload mass together: 1.33 kg baseline, with 1.0 kg and 2.0 kg sensitivity cases on variant A (2 mm). The lumped mass is the total minus the structure and rod masses; a case is invalid if that difference is not positive.
- The baseline 1.33 kg is an assumption. CDS Table 1 (Note 2.2.10) gives a typical maximum of 2.00 kg for a 1U CubeSat, and larger masses may be accepted per mission.
- The payload is eight point masses of one eighth of the payload mass each (D10), arranged to give the rotary inertia of a uniform 90 mm x 90 mm x 80 mm block centred at the origin, and rigidly coupled to the four tie rods at z = 0. In the model each point mass is a small, very dense C3D4 element tied into a CalculiX rigid body, because a CalculiX mass element carries no rotary inertia and cannot be a dependent node of a rigid body. The rods run between the inner faces of the two end plates.
- The model is symmetric, so the centre of gravity is at the origin, inside the +/-2 cm range of the CDS.

## 6. Materials

Units are mm, tonne, s, N and MPa.

Structure: aluminium 6061-T6.

| Property | Value | Note |
|---|---|---|
| Young's modulus E | 68,900 MPa | Aluminum Association typical value, average of tension and compression |
| Poisson's ratio | 0.33 | the datasheet's estimate from trends in similar aluminium alloys |
| Density | 2.7e-9 tonne/mm3 (2.7 g/cm3) | typical value |

Tie rods: stainless steel AISI 304.

| Property | Value | Note |
|---|---|---|
| Young's modulus E | 193,000 MPa | low end of the datasheet range of 193 GPa to 200 GPa |
| Poisson's ratio | 0.29 | datasheet |
| Density | 8.0e-9 tonne/mm3 (8.0 g/cm3) | datasheet |

The aluminium datasheet labels its Aluminum Association data "not for design", and the stainless steel datasheet cites no source and gives no typical-value label. The study compares architectures and uses no strength property. Frequencies scale with the square root of E, so a 1 % change in E shifts structure-dominated frequencies by about 0.5 %. The spread of 193 GPa to 200 GPa in the rod modulus changes the rod bending stiffness by 3.6 % and the payload-mode frequency by about 1.8 %.

## 7. Analysis and boundary conditions

- Linear modal analysis in CalculiX (`*FREQUENCY`), first 20 modes, quadratic tetrahedra (C3D10). No preload, no damping.
- The parts of the structure are treated as one bonded body: bolts, fasteners and contact are not modelled.
- Boundary condition: assumption A1 for the headline results; free-free for verification V1.

## 8. Required outputs

- Frequency table for every variant and mass case.
- Mode-shape figures made with PyVista.
- Translational effective modal mass (own computation, D13) and displacement-based participation measures.
- Frequency against mass, and the thickness and mass sensitivities.
- Mesh convergence study.
- CDS compliance report.

## 9. Verification plan

Acceptance criteria are fixed here, before any run.

| ID | Check | Criterion |
|---|---|---|
| V1 | Free-free solve of one variant | six rigid-body modes, each below 0.1 % of the first elastic frequency; the method used to handle the singular matrix is documented |
| V2 | Isolated rail as a cantilever against the Euler-Bernoulli closed form | first bending frequency within 2 % |
| V3 | Mesh convergence on three meshes | modes 1 to 6 change by less than 1 % between the two finest meshes |
| V4 | Model mass against geometry volume times density | within 0.1 %, and total mass within 0.1 % of the target |
| V5 | Tie-rod payload mode against a one-mass-on-a-spring estimate | within 15 % (the estimate idealises the end plates as rigid) |
| V6 | CDS compliance script (section 3) | every numeric rule satisfied |
| V7 | Effective modal mass script on the isolated rail cantilever (the V2 meshes) | sum over the first bending pair within 2 % of 0.6131 of the beam mass, sum over the second pair within 5 % of 0.1884, lumped mass within 0.01 % of rho W^2 L (added 2026-12-02 after V1 to V6 had been run; the criteria were fixed before this check was run) |

### 9.1 Results

Every number is reproduced by a script in `scripts/` from a record in `results/`.

| ID | Result | Verdict | Record |
|---|---|---|---|
| V1 | Free-free solve of variant A (2 mm panels, h = 4 mm mesh): the equivalent frequencies sqrt(abs(eigenvalue))/(2 pi) of modes 1 to 6 are 0.00044 to 0.00196 Hz, at most 9.2e-4 % of the first elastic frequency (213.19 Hz). No special handling of the singular matrix: the input has no boundary block and a plain `*FREQUENCY` step, and CalculiX 2.23 returned the rigid-body modes as eigenvalues of magnitude below 1.6e-4 against 1.79e6 for the first elastic mode | met (limit 0.1 %) | `results/verification_V1_free_free.csv` |
| V2 | Isolated rail cantilever, first bending frequency against the Euler-Bernoulli closed form (meshes of 2,227, 5,963 and 21,247 nodes): +0.097 %, +0.035 % and -0.001 %. The third mode, which is outside the criterion, is 2.4 to 2.5 % below Euler-Bernoulli and 0.36 to 0.49 % below the shear-corrected (Timoshenko) estimate | met (limit 2 %) | `results/verification_V2_rail_cantilever.csv` |
| V3 | Mesh convergence of variant A (global size 4, 3 and 2.5 mm; rod size 1.5, 1.0 and 0.85 mm): modes 1 to 6 change between the two finest meshes by 0.21, 0.26, 0.23, 0.26, 0.22 and 0.31 %, every frequency decreasing on refinement. A 2 mm level (1,118,625 equations) could not be solved (section 12). Grid convergence index of the finest mesh for modes 1 to 6: 0.31, 0.64, 0.51, 1.14, 0.43 and 1.10 % | met (limit 1 %) | `results/convergence_A_t2mm_fixed_b8.csv`, `results/solver_limit_h2_level.txt` |
| V4 | Structure mass, mesh against CAD volume times density, ten cases: -0.0014 to -0.0033 % at 3 and 2.5 mm, -0.0084 % at 4 mm. Static 1 g reaction at the fixed base against total mass times 9.81 N, five cases (1.0, 1.33 and 2.0 kg; variants A, B and C): -0.0106 to -0.0212 %, a constant shortfall of 0.0021 N (0.21 g) whose cause is not identified. The payload mass is the total minus the structure mass, so the total equals the target by construction and the gravity check is the independent test of the assembled input | met (limit 0.1 %) | `results/verification_V4_mass.csv`, `results/verification_V4_gravity.csv` |
| V5 | Tie-rod payload mode against a one-mass-on-a-spring estimate (four fixed-fixed rods, rigid end plates, 192 E I / L^3 per rod): the FE frequency is 6.91 to 8.27 % below the estimate in all eight A and C cases (variant A baseline 7.11 %) and 15.55 % (3 mm mesh) and 15.74 % (2.5 mm mesh) below it for variant B | met for A and C, not met for B (limit 15 %, decision D12) | `results/verification_V5_tie_rod_spring.csv` |
| V6 | CDS compliance of five models (A at 1, 2 and 3 mm, B, C): every shall rule met; 2.2.7 partial (rail edges rounded on the four long corner edges only), 2.2.9 met on a proxy (continuous rail edge length 100 %), 2.2.6 and 2.2.13 not modelled | met | `results/verification_V6_cds_compliance.csv` |
| V7 | Effective modal mass script on the isolated rail cantilever (the three V2 meshes): the lumped mass equals rho W^2 L to the printed precision; the sum over the first bending pair is -0.28, -0.23 and -0.20 % from 0.6131 of the beam mass; the sum over the second pair is +0.79, +1.04 and +1.14 % from 0.1884 (see the effective modal mass note below) | met (limits 2 % and 5 %) | `results/effective_mass_v2_rail_h4p0.csv`, `results/effective_mass_v2_rail_h2p5.csv`, `results/effective_mass_v2_rail_h1p5.csv` |

V3 note: among modes 1 to 6 the observed order of convergence is below 1 for mode 6, so an order of 2 is assumed there and flagged in the file (the rule is in section 12). By Richardson extrapolation the 3 mm headline frequencies of modes 1 to 6 are 0.5 to 1.2 % above the extrapolated values.

V5 note: in the lateral mode the top end plate moves at 0.346 of the maximum displacement in B against 0.046 in C and 0.006 in A (`results/participation.csv`), so the rigid-plate idealisation of the estimate does not hold for the open frame; this does not by itself identify the mechanism. In A the deviation of about 7 % occurs with a nearly stationary top plate, so it is not caused by global plate motion; local end fixity of the rods in the 3 mm plates is a candidate and has not been tested.

Effective modal mass note: CalculiX 2.23 prints an effective-modal-mass table in the `.dat` file, but for the baseline A case (h = 3 mm) its rows do not correspond to the frequency-ordered modes: x and y mass of about 0.49 and 0.51 appear in modes 5 and 6 and about 0.0009 in modes 1 and 2 (where the verified payload lateral pair lies), z mass of 1.17 appears in mode 3 (the payload z-torsion), and the translation totals are unequal (1.0677 in x and y, 1.1928 in z). The table is therefore not used (decision D13). Effective modal mass is computed instead by `scripts/effective_modal_mass.py` from the eigenvectors and lumped nodal masses, m_eff,d = (sum m_j phi_jd)^2 / (sum m_j |phi_j|^2), for a fixed base and a unit base translation in direction d. The quadratic tetrahedra use HRZ lumping (corner 6/216, mid-edge 32/216 of the element mass; the consistent-matrix diagonals behind these weights are asserted exactly in the script), and each payload tetrahedron carries m/4 per node. Verification on the isolated rail cantilever (the three V2 meshes): the lumped mass equals rho W^2 L to the printed precision; the effective mass summed over the first bending pair is 0.6114, 0.6117 and 0.6119 of the beam mass against the closed form 0.6131 (-0.28, -0.23 and -0.20 %), and over the second pair 0.1899, 0.1904 and 0.1906 against 0.1884 (+0.79, +1.04 and +1.14 %); the acceptance limits of 2 % and 5 % were fixed before the run (`results/effective_mass_v2_rail_h4p0.csv`, `_h2p5.csv`, `_h1p5.csv`). The two bending modes of the square section are degenerate, so only sums over the pair are meaningful. Results for the CubeSat baselines (h = 3 mm, fixed base, 1.33 kg) are in `results/effective_mass_<case>.csv`; the lumped mass reproduces the total of 1330.0000 g to a relative 2e-8. Over the 20 computed modes the cumulative translational effective mass is 0.911 (x and y) and 0.801 (z) of the total mass in A, 0.916 and 0.926 in B and 0.903 and 0.864 in C, so completeness of the 20 modes is not demonstrated. The fractions printed by CalculiX for case A (0.954, 0.954 and 0.982) do not agree with these values; the cause of the CalculiX anomaly is not identified.

## 10. Validation

Validation of the frequencies against test data is not claimed. Published 1U CubeSat first-mode frequencies span a wide range because designs, masses and constraints differ, so any comparison with them is a reasonableness check only. The CDS compliance check (V6) confirms conformance to the standard; it does not validate the model.

## 11. Predictions

The predictions are registered after the geometry is fixed and before each modal run, and are scored after the study, including the misses. The register is a private working record and is not part of this repository; its scored summary is given in the README.

## 12. Known limitations

- No bolted joints, fasteners or contact; the structure is one bonded body.
- The payload is eight point masses (D10) with the rotary inertia of an assumed 90 mm x 90 mm x 80 mm block, rigidly coupled to the rods at their mid-plane. The block envelope is an assumption, and a real payload is not rigid and has its own modes.
- The element-size ladder stops at 2.5 mm: a 2 mm level exceeded the capacity of the direct solver (SPOOLES) in this environment, which failed at about 1.1 million equations.
- The windows of variant C have sharp corners.
- Effective modal mass is computed with an own script (D13), verified on the isolated cantilever only (translational, first and second bending), not against an independent solver for the CubeSat models. The 20 computed modes capture 80 to 93 % of the translational mass, so the mass in higher modes is not characterised.
- The cause of the anomaly in the effective-modal-mass table printed by CalculiX was not diagnosed (D13).
- V5 is not met for variant B (decision D12): the rigid-end-plate idealisation of the estimate does not hold for the open frame.
- The gravity-reaction check shows a constant shortfall of 0.0021 N (0.21 g) in every case, independent of the total mass and of the variant; its cause is not identified.
- The convergence-order rule of the V3 analysis (the observed order is used when it lies between 1 and 4, otherwise an order of 2 is assumed and flagged) was added after the first run, which gave unreliable error bars for modes with an observed order below 1.
- The V2 rail cantilever is solved with its own input writer, not the writer used for the CubeSat cases.
- An early version of the region classification used in the mode post-processing (`modes_summary.regions`) labelled nodes on the rail inner faces as side panel. It was corrected (a tolerance on the 41.5 mm limit) and the mode summaries were regenerated; only the region columns changed, and frequencies, payload and rotation columns and displacement maxima are unchanged.
- The base is an idealised fixed support, not the real deployer contact.
- No printed circuit boards, solar panels or other hardware.
- Linear analysis with no damping.
- Typical, not design, material properties.
- The model is nominal: the +/-0.1 mm drawing tolerance and manufacturing tolerances are not exercised.
- No test data are available for the frequencies.

## 13. References

- CubeSat Design Specification Rev. 14.1 (CP-CDS-R14.1), February 2022, including the 1U drawing CDS-14-001 in Appendix B: https://www.nasa.gov/wp-content/uploads/2018/01/cubesatdesignspecificationrev14_12022-02-09.pdf
- Aluminum 6061-T6 / 6061-T651 datasheet, Aerospace Metals (Aluminum Association typical values): https://www.aerospacemetals.com/wp-content/uploads/2023/06/Aluminum-6061-T6-6061-T651.pdf
- AISI Type 304 Stainless Steel datasheet, Aerospace Metals: https://www.aerospacemetals.com/wp-content/uploads/2023/07/AISI-Type-304-Stainless-Steel.pdf
- Blevins, R. D., Formulas for Natural Frequency and Mode Shape (Euler-Bernoulli cantilever frequencies).
- Dhondt, G., CalculiX CrunchiX User's Manual (`*FREQUENCY`).
- Geuzaine, C. and Remacle, J.-F., Gmsh: a three-dimensional finite element mesh generator with built-in pre- and post-processing facilities, International Journal for Numerical Methods in Engineering 79(11), 2009.
