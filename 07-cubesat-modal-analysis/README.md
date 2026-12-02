# Project 07: Modal analysis of a 1U CubeSat primary structure

Natural frequencies, mode shapes and effective modal masses of a 1U CubeSat primary structure built to the CubeSat Design Specification (CDS) Rev. 14.1, solved with open-source tools (Gmsh, CalculiX 2.23, Python). Five structural variants, three total-mass cases, a mesh-convergence study and seven verification checks. Frequency validation against test data is not claimed.

## Research question

How does the structural architecture of a 1U CubeSat (closed side panels, no panels, panels with windows) change its natural frequencies, mode shapes and effective modal masses, for a payload of 1.0, 1.33 and 2.0 kg total mass held by four tie rods between the end plates?

## Models

| Variant | Description |
|---|---|
| A | Four closed 2 mm side panels; panel thickness also swept to 1 and 3 mm |
| B | No side panels: rails, end plates and tie rods only |
| C | 2 mm side panels, each with one centred 57 mm x 74 mm window (13 mm margin, 50.8 % of the panel area removed, sharp corners); end plates closed |

- **Geometry** (CDS 1U envelope 100 x 100 x 113.5 mm): four square rails of 8.5 mm with a 1 mm fillet on the four long outer corner edges; two 3 mm end plates at |z| = 50 to 53 mm, recessed 3.75 mm from the rail ends; side panels flush with the rails; four stainless steel tie rods of 3 mm diameter and 100 mm length at (+/-35, +/-35) mm, fixed into the end plates. All parts are one bonded body: no joints, fasteners or contact.
- **Materials** (typical values): aluminium 6061-T6 for the structure (E = 68,900 MPa, nu = 0.33, density 2,700 kg/m^3); AISI 304 for the rods (E = 193,000 MPa, nu = 0.29, density 8,000 kg/m^3).
- **Payload**: the total mass is 1.33 kg (baseline) and the payload mass is the total minus the structure and rods, so the total equals the target by construction. The payload is eight point masses of one eighth of the payload mass each, at the corners of a box that reproduces the rotary inertia of a uniform 90 x 90 x 80 mm block (the block envelope is an assumption), rigidly coupled to the rods at mid-length. In CalculiX each point mass is carried by one tiny dense tetrahedron, because mass elements cannot be dependent nodes of a rigid body.
- **Boundary condition**: fixed base. The four rail-end contact areas on the -Z side (6.5 mm x 6.5 mm, CDS 2.2.8) are fixed in all three directions. This is an idealised launch interface. A free-free solve is used for verification only.
- **Solver and mesh**: Gmsh 4.15.2 quadratic tetrahedra (C3D10), CalculiX 2.23 `*FREQUENCY` for the first 20 modes, linear and undamped. Headline results use a global element size of 3 mm and a rod size of 1 mm; the convergence ladder uses 4 / 1.5, 3 / 1 and 2.5 / 0.85 mm.

## Verification

Acceptance criteria were fixed before the runs (V7 was added afterwards, with its criteria fixed before it was run). Details and records: `docs/specification.md`, section 9.

| ID | Check | Result | Verdict |
|---|---|---|---|
| V1 | Free-free solve, rigid-body modes | Equivalent frequencies 0.00044 to 0.00196 Hz, at most 9.2e-4 % of the first elastic frequency (213.19 Hz) | met |
| V2 | Isolated rail cantilever against Euler-Bernoulli | First bending frequency +0.097 %, +0.035 %, -0.001 % on three meshes | met (limit 2 %) |
| V3 | Mesh convergence, three levels | Modes 1 to 6 change by 0.21 to 0.31 % between the two finest meshes; grid convergence index 0.31 to 1.14 % | met (limit 1 %) |
| V4 | Mass against CAD volume times density; static 1 g reaction | Mass -0.0014 to -0.0084 %; reaction -0.0106 to -0.0212 % (constant 0.21 g shortfall, cause not identified) | met (limit 0.1 %) |
| V5 | Tie-rod payload mode against a spring estimate | 6.91 to 8.27 % below for A and C; 15.55 % and 15.74 % below for B | met for A and C, not met for B (limit 15 %) |
| V6 | CDS compliance script | Every shall rule met; 2.2.7 partial, 2.2.6 and 2.2.13 not modelled | met |
| V7 | Effective modal mass script on the isolated cantilever | First bending pair sum -0.28 to -0.20 % from the closed form, second pair +0.79 to +1.14 % | met (limits 2 % and 5 %) |

Validation: not claimed. Published 1U CubeSat frequencies vary widely with design, mass and constraints, so a comparison with them would be a reasonableness check only.

## Results

All tables below are generated from `results/` by `scripts/readme_tables.py`.

### Mesh statistics (quadratic tetrahedra; SICN = signed inverse condition number)

| Mesh | Variant | Panel t (mm) | h / rod h (mm) | Nodes | Tetrahedra | Min SICN | Median SICN | Failed checks |
|---|---|---|---|---|---|---|---|---|
| A_t1mm_h2.5_hr1 | A | 1 | 2.5 / 1 | 221,977 | 114,881 | 0.239 | 0.786 | 0 |
| A_t1mm_h3_hr1 | A | 1 | 3 / 1 | 158,469 | 80,163 | 0.287 | 0.731 | 0 |
| A_t2mm_h2.5_hr0.85 | A | 2 | 2.5 / 0.85 | 227,615 | 118,117 | 0.230 | 0.860 | 0 |
| A_t2mm_h2_hr0.7 | A | 2 | 2 / 0.7 | 373,897 | 201,512 | 0.201 | 0.881 | 0 |
| A_t2mm_h3_hr1 | A | 2 | 3 / 1 | 149,163 | 75,171 | 0.301 | 0.850 | 0 |
| A_t2mm_h4_hr1.5 | A | 2 | 4 / 1.5 | 79,431 | 39,822 | 0.260 | 0.858 | 0 |
| A_t3mm_h3_hr1 | A | 3 | 3 / 1 | 143,607 | 72,217 | 0.306 | 0.845 | 0 |
| B_h2.5_hr0.85 | B | 0 | 2.5 / 0.85 | 171,996 | 91,912 | 0.239 | 0.813 | 0 |
| B_h3_hr1 | B | 0 | 3 / 1 | 116,294 | 59,708 | 0.199 | 0.798 | 0 |
| C_t2mm_m13_h2.5_hr0.85 | C | 2 | 2.5 / 0.85 | 197,529 | 103,373 | 0.230 | 0.820 | 0 |
| C_t2mm_m13_h3_hr1 | C | 2 | 3 / 1 | 128,649 | 65,075 | 0.299 | 0.820 | 0 |

The 2 mm level (A, 201,512 tetrahedra, 1,118,625 equations) could not be solved: the direct solver (SPOOLES) failed deterministically in its factorisation. The element-size ladder therefore stops at 2.5 mm; the record is `results/solver_limit_h2_level.txt`.

### Mass bookkeeping (h = 3 mm cases; payload mass = total minus structure and rods)

| Case | Total (kg) | Structure and rods (g) | Payload (g) |
|---|---|---|---|
| A_t1mm_h3_hr1_fixed_b8 | 1.33 | 357.87 | 972.13 |
| A_t2mm_h3_hr1_fixed_b8 | 1.33 | 447.51 | 882.49 |
| A_t2mm_h3_hr1_fixed_b8_M1kg | 1.00 | 447.51 | 552.49 |
| A_t2mm_h3_hr1_fixed_b8_M2kg | 2.00 | 447.51 | 1552.49 |
| A_t3mm_h3_hr1_fixed_b8 | 1.33 | 537.15 | 792.85 |
| B_h3_hr1_fixed_b8 | 1.33 | 268.23 | 1061.77 |
| C_t2mm_m13_h3_hr1_fixed_b8 | 1.33 | 356.40 | 973.60 |

### Frequencies by architecture (h = 3 mm, fixed base, 1.33 kg, Hz)

| Mode type | A | B | C | B / A | C / A |
|---|---|---|---|---|---|
| Payload lateral pair (mean of the two) | 120.8 | 100.1 | 113.8 | 0.829 | 0.942 |
| Payload z-torsion | 168.2 | 145.8 | 159.5 | 0.867 | 0.948 |
| Payload rocking pair (mean of the two) | 1473.2 | 1053.8 | 1370.2 | 0.715 | 0.930 |
| Payload axial (plate-controlled) | 1278.0 | 811.7 | 1146.7 | 0.635 | 0.897 |
| Lowest panel-dominated mode | 1687.7 | n/a | 3881.9 | n/a | 2.300 |
| Lowest other mode (not a payload mode) | 1687.7 | 417.9 | 977.4 | 0.248 | 0.579 |

![Frequencies by architecture](figures/summary_architecture_frequencies.png)

Mode shapes of the baselines (one 2 x 2 figure per variant, fixed base, h = 3 mm):

![Mode shapes, variant A](figures/modes_A_t2mm_h3_hr1_fixed_b8.png)
![Mode shapes, variant B](figures/modes_B_h3_hr1_fixed_b8.png)
![Mode shapes, variant C](figures/modes_C_t2mm_m13_h3_hr1_fixed_b8.png)

### Panel thickness sweep, variant A (frequency in Hz; ratio to the 2 mm panel)

| Panel thickness (mm) | Payload lateral | Ratio | Lowest panel mode | Ratio |
|---|---|---|---|---|
| 1 | 115.0 | 0.9518 | 1035.1 | 0.6133 |
| 2 | 120.8 | 1.0000 | 1687.7 | 1.0000 |
| 3 | 127.6 | 1.0558 | 2077.2 | 1.2308 |

![Panel thickness sweep](figures/summary_panel_sweep.png)

### Payload-mass sensitivity, variant A (total mass 1.0, 1.33 and 2.0 kg; frequency in Hz; ratio to the 1.33 kg baseline in brackets)

| Payload mass | lateral | torsion | axial | panel |
|---|---|---|---|---|
| 552.490 g | 152.2 (1.2601) | 211.5 (1.2572) | 1490.3 (1.1661) | 1687.7 (1.0000) |
| 882.490 g | 120.8 (1.0000) | 168.2 (1.0000) | 1278.0 (1.0000) | 1687.7 (1.0000) |
| 1552.490 g | 91.3 (0.7556) | 127.3 (0.7569) | 1012.4 (0.7922) | 1687.7 (1.0000) |

![Payload-mass sensitivity](figures/summary_mass_sensitivity.png)

### Structure participation (mean displacement of a group divided by the largest displacement of the mode)

| Mode and group | A | B | C |
|---|---|---|---|
| lateral top plate | 0.006 | 0.346 | 0.046 |
| torsion top plate | 0.002 | 0.145 | 0.016 |
| lateral rails | 0.003 | 0.150 | 0.023 |
| torsion rails | 0.002 | 0.110 | 0.014 |

![Structure participation](figures/summary_participation.png)

### Mesh convergence, variant A (h = 4, 3 and 2.5 mm; frequencies in Hz; * = assumed order 2)

| Mode | f (4 mm) | f (3 mm) | f (2.5 mm) | Change 3 to 2.5 mm (%) | Order used | f extrapolated | GCI fine (%) |
|---|---|---|---|---|---|---|---|
| 1 | 121.54 | 120.77 | 120.52 | -0.206 | 4.00 | 120.22 | 0.31 |
| 2 | 121.58 | 120.86 | 120.55 | -0.258 | 2.72 | 119.93 | 0.64 |
| 3 | 169.15 | 168.21 | 167.82 | -0.229 | 2.98 | 167.14 | 0.51 |
| 4 | 1284.44 | 1278.04 | 1274.69 | -0.262 | 1.68 | 1263.05 | 1.14 |
| 5 | 1480.71 | 1472.39 | 1469.16 | -0.219 | 3.29 | 1464.13 | 0.43 |
| 6 | 1481.09 | 1474.06 | 1469.53 | -0.307 | 2.00* | 1456.64 | 1.10 |

![Mesh convergence](figures/convergence_A_t2mm_fixed_b8.png)

The grid convergence index follows Celik et al. (2008) with a safety factor of 1.25. The observed order is used when it lies between 1 and 4; otherwise an order of 2 is assumed and flagged. By Richardson extrapolation the 3 mm headline frequencies of modes 1 to 6 are 0.5 to 1.2 % above the extrapolated values, which is the discretisation uncertainty to read into the headline tables.

### Effective modal mass (own computation, fixed base, 1.33 kg; fractions of the total mass)

| Case | Payload mass fraction | Lateral pair (modes) | Pair sum x | Pair sum y | Axial mode | Axial z fraction | Cumulative x / y / z over 20 modes |
|---|---|---|---|---|---|---|---|
| A_t2mm_h3_hr1 | 0.6635 | 1, 2 | 0.6765 | 0.6765 | 4 (1278.0 Hz) | 0.7610 | 0.911 / 0.911 / 0.801 |
| B_h3_hr1 | 0.7983 | 1, 2 | 0.8637 | 0.8637 | 7 (811.7 Hz) | 0.8631 | 0.916 / 0.916 / 0.926 |
| C_t2mm_m13_h3_hr1 | 0.7320 | 1, 2 | 0.7551 | 0.7551 | 6 (1146.7 Hz) | 0.8211 | 0.903 / 0.903 / 0.863 |

CalculiX prints its own effective-modal-mass table, but for the baseline case its rows do not follow the frequency order and its translation totals are unequal, so it is not used. The values above come from `scripts/effective_modal_mass.py`, which uses the eigenvectors and lumped nodal masses and was verified on the isolated rail cantilever (V7). The 20 computed modes hold 80 to 93 % of the translational mass, so completeness is not demonstrated.

## Engineering interpretation

- **The payload sets the lowest frequencies.** In every variant modes 1 and 2 are the payload lateral pair and mode 3 is the payload z-torsion, controlled by the tie rods. Lateral and torsion frequencies follow payload mass to the power -1/2 within 0.3 % (lateral) and 0.6 % (torsion) over the 1.0 to 2.0 kg range. The axial mode depends less strongly on mass (ratios 1.1661 and 0.7922 against 1.264 and 0.754 for the power -1/2), which is consistent with the end plates taking part in that mode.
- **Side panels stiffen the payload supports beyond their mass.** Removing the panels (B) lowers the payload lateral frequency to 0.829 of A, while the larger payload mass alone would give 0.912. The top end plate and rails take part in the lateral mode of B (participation 0.346 and 0.150 against 0.006 and 0.003 in A), which is consistent with extra compliance of the open frame in series with the rods. That mechanism is a hypothesis; it was not tested separately.
- **Windows cost little at the payload and a lot in the frame.** Variant C is 20 % lighter in structure and rods than A (356.40 against 447.51 g) and keeps 94 % of the lateral and 90 % of the axial frequency. Its lowest structure-controlled mode, however, falls from 1687.7 Hz (a panel mode in A) to 977.4 Hz, a frame sway mode of the rails and end plates; in B (40 % lighter, 268.23 g) that mode lies at 417.9 Hz. The lowest panel mode of C is at 3881.9 Hz, because the window frame strips are clamped along their whole length by the rails and plates.
- **Panel thickness matters for panel modes, little for the payload.** Between 1 and 3 mm the lowest panel mode changes by a factor 2.0 (1035.1 to 2077.2 Hz) with an effective thickness exponent of about 0.7 between 1 and 2 mm and 0.5 between 2 and 3 mm, below the value of 1 of a free plate because the rails and end plates are compliant. The payload lateral frequency changes by -4.8 % and +5.6 %, almost entirely through the payload mass.
- **Effective modal mass.** The lateral pair carries 0.68 (A), 0.86 (B) and 0.76 (C) of the total mass, which is more than the payload mass fraction (0.66, 0.80, 0.73) by 0.013, 0.065 and 0.023: the frame mass joins the payload mode most in the open frame. The payload axial mode carries 0.76 to 0.86 of the mass in z.
- **Uncertainty.** The convergence study puts the headline frequencies about 0.5 to 1.2 % above the extrapolated mesh-independent values. The payload envelope, the fixed base and the bonded-body assumption are stronger sources of uncertainty than the mesh; see the limitations.

## Prediction record

Predictions of the engineering results were registered before the runs and scored afterwards, misses included. Of 26 such predictions, 18 held, 4 held in part and 4 were missed. The misses were the payload torsion frequency (169 Hz against a registered 225 to 255 Hz; the estimate took its stiffness from the rod torsion mode of the first run, and why that was wrong was not established), the lateral ratio of B to A (0.829 against 0.88 to 0.92), the lowest panel mode of C (3881.9 Hz against 1000 to 1500 Hz, because the window strips were treated as free beams) and the panel thickness sweep ratios (0.6133 and 1.2308 against 0.45 to 0.60 and 1.25 to 1.50). The misses cluster where the compliance of supports (rods in the end plates, panel edges) controlled the answer; the predictions that held were those where mass scaling or bookkeeping was enough.

## Issues found and fixed

- **Payload torsion placed far too high.** The first coarse run used one translation-only point mass; its payload torsion mode appeared at 1,250 Hz carrying only the rods' inertia. The payload was replaced by eight point masses with the rotary inertia of a uniform block (the torsion mode is then at 169 Hz at h = 4 mm).
- **Rigid-body constraint.** CalculiX 2.23 rejects mass elements as dependent nodes of a rigid body, so each point mass is carried by a tiny dense tetrahedron.
- **Solver limit.** At 1.1 million equations the direct solver failed deterministically. The mesh ladder stops at 2.5 mm; a 32-bit overflow is consistent with the failure but was not proven.
- **Region labels in post-processing.** An early rule labelled nodes on the rail inner faces as side panel because of an exact-equality comparison at 41.5 mm. It was fixed with a tolerance and all mode summaries were regenerated; only the region columns changed, frequencies and displacements did not.
- **Convergence order.** The first convergence analysis gave unreliable error bars for modes with an observed order below 1; the rule that an order outside 1 to 4 is replaced by 2 and flagged was added after that first run.
- **V5 for variant B.** The tie-rod estimate idealises the end plates as rigid, which does not hold for the open frame; V5 is reported as not met for B instead of being re-scoped or loosened.
- **Effective modal mass.** The CalculiX table was found unusable (rows not in frequency order, unequal translation totals) and replaced by an own computation, verified on the cantilever. The cause of the CalculiX behaviour was not diagnosed.
- **Gravity check.** The static 1 g reaction is 0.21 g short of the total mass in every case; the cause was not identified.

## Limitations

The full list is in `docs/specification.md`, section 12. The main ones:

- No bolted joints, fasteners, contact, printed circuit boards or solar panels; the structure is one bonded body.
- The payload is an assumed 90 x 90 x 80 mm block, modelled as rigid; a real payload has its own modes. The 1.0, 1.33 and 2.0 kg totals are assumptions.
- The base is an idealised fixed support, not the deployer contact. The analysis is linear and undamped with typical, not design, material properties, and the nominal geometry does not exercise manufacturing tolerances.
- The mesh ladder stops at 2.5 mm; the 1 mm panel case has only two mesh levels and no convergence index.
- Effective modal mass is verified on the isolated cantilever only, and the 20 computed modes hold 80 to 93 % of the translational mass.
- V5 is not met for variant B, the static gravity check has an unexplained 0.21 g shortfall, and the windows of variant C have sharp corners.
- Frequencies are not validated against test data.

## Reproducing the study

Requirements: Python 3 with NumPy, Matplotlib, PyVista and the Gmsh Python API (4.15.2), and CalculiX 2.23. Meshes, solver output and STEP files are regenerated by the scripts and are not tracked (`simulation/`, `mesh/*.inp`, `geometry/*.step`); the result files in `results/` are tracked. Commands run from this directory. `CCX` is the path of the CalculiX executable.

```bash
# geometry (one STEP file per variant)
/usr/bin/python3 geometry/cubesat_geometry.py --variant A --panel-t 2.0
/usr/bin/python3 geometry/cubesat_geometry.py --variant B
/usr/bin/python3 geometry/cubesat_geometry.py --variant C --panel-t 2.0 --window-margin 13.0

# mesh, CalculiX input, solve and mode summary for the baseline A case
/usr/bin/python3 scripts/mesh_cubesat.py --variant A --panel-t 2.0 --h 3.0 --h-rod 1.0
/usr/bin/python3 scripts/write_ccx_modal.py mesh/A_t2mm_h3_hr1.inp --bc fixed
(cd simulation/A_t2mm_h3_hr1_fixed_b8 && "$CCX" -i A_t2mm_h3_hr1_fixed_b8 > ccx.log)
/usr/bin/python3 scripts/modes_summary.py A_t2mm_h3_hr1_fixed_b8

# variant C: add --window-margin 13 to the mesh command; variant B: --variant B
# post-processing
/usr/bin/python3 scripts/variant_table.py A_t2mm_h3_hr1_fixed_b8 C_t2mm_m13_h3_hr1_fixed_b8 B_h3_hr1_fixed_b8
/usr/bin/python3 scripts/participation.py A_t2mm_h3_hr1_fixed_b8 B_h3_hr1_fixed_b8 C_t2mm_m13_h3_hr1_fixed_b8
/usr/bin/python3 scripts/effective_modal_mass.py A_t2mm_h3_hr1_fixed_b8 B_h3_hr1_fixed_b8 C_t2mm_m13_h3_hr1_fixed_b8
/usr/bin/python3 scripts/make_summary_figures.py
/usr/bin/python3 scripts/readme_tables.py

# verification (the scripts read solver output: solve the free-free case first with
# write_ccx_modal.py ... --bc free, and the static gravity cases with
# CCX=$CCX bash scripts/mass_check_gravity.sh <case>)
/usr/bin/python3 scripts/verify_cds_compliance.py
/usr/bin/python3 scripts/verify_free_free.py
CCX=$CCX /usr/bin/python3 scripts/verify_rail_cantilever.py
/usr/bin/python3 scripts/verify_tie_rod_spring.py
/usr/bin/python3 scripts/verify_mass_gravity.py
/usr/bin/python3 scripts/effective_modal_mass.py v2_rail_h4p0 v2_rail_h2p5 v2_rail_h1p5
```

The mesh-convergence, panel-sweep, mass-sensitivity and mesh-cancellation analyses use `scripts/convergence_study.py`, `scripts/compare_cases.py` and `scripts/mesh_cancellation.py` on the corresponding cases; their usage is in each script's header.

## Repository layout

- `docs/specification.md`: research question, decisions, geometry basis, verification plan and results, limitations.
- `geometry/`: parametric CAD script.
- `scripts/`: meshing, CalculiX input writer, post-processing, verification and figure scripts.
- `results/`: result tables, mesh and case records, verification records, generated README tables.
- `figures/`: mode shapes, summary plots, mesh views and the convergence plot.

## References

- The CubeSat Program, Cal Poly. CubeSat Design Specification (CDS), Rev. 14.1.
- Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H., Raad, P. E. (2008). Procedure for estimation and reporting of uncertainty due to discretization in CFD applications. Journal of Fluids Engineering 130(7), 078001.
- Geuzaine, C., Remacle, J.-F. (2009). Gmsh: a three-dimensional finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering 79(11), 1309-1331.
- Dhondt, G. CalculiX CrunchiX user's manual.
