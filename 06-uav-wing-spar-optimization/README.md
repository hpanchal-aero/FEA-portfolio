# 06 UAV wing spar mass optimization

**Status:** metal study complete and verified against CalculiX (Al 2024-T3, Al 7075-T6, Ti-6Al-4V). The CFRP stage is deferred to a later addendum until a verified, cited lamina property source is available; see the CFRP section.

## Overview

A mass-optimization study of the load-carrying path (spar plus ribs) of a small UAV wing, built as a chain of computational steps that are each verified before the next is trusted:

1. A tapered Euler-Bernoulli I-spar model in Python (stress, tip deflection, web shear, flange outstand and lateral-torsional buckling).
2. Verification of the buckling formulas against CalculiX S8R shell models of spar segments.
3. A brute-force grid and a differential-evolution optimizer over the design space, for three metals.
4. Verification of selected optima against CalculiX shell (static and buckling) and C3D20 solid models.
5. Pareto, minimum-gauge, buckling-credit and local sensitivity studies, with engineering interpretation.

The problem definition and every decision are in [docs/specification.md](docs/specification.md); the model, equations, verification and interpretation are in [docs/report.md](docs/report.md).

## Research question

Which combination of spar section sizing, chordwise position, material and rib spacing minimizes the mass of the load-carrying path (spar plus ribs) of the UAV wing, while the stress, tip-deflection and local-buckling requirements are met at limit load?

## Engineering motivation

In a primary structure the lightest design is rarely set by the constraint one expects. A thin spar can satisfy stress and deflection with a large margin and still fail by buckling between ribs, and ribs that restrain the spar add their own mass. The study asks which constraint actually governs, how much mass each requirement costs, and how robust the optimum is to the assumptions behind it.

## Model and assumptions (summary)

- **Wing:** NACA 0012, chord 300 mm at the root to 150 mm at the tip, half-span 1000 mm (carried over from an earlier project in this portfolio).
- **Spar:** I-section with depth equal to the local airfoil depth; caps tapered linearly in thickness from root to tip. Web thickness, cap width, root and tip cap thickness, chordwise position (20 to 40 % chord), interior rib count N (0 to 10) and material are the design variables.
- **Ribs:** solid airfoil plates, 1.5 mm Al 2024-T3, at the root, the tip and N interior stations. They add mass and restrain the spar laterally; they add no bending stiffness.
- **Load case (author's choice, not a sourced requirement):** 10 kg MTOW, limit load factor n = 3.8, half-wing lift 186.39 N with an elliptical spanwise distribution, spar self-weight at n g.
- **Constraints at limit load:** von Mises stress at most yield / 1.5; tip deflection at most 50 mm (5 % of the half-span); web shear, flange outstand and lateral-torsional buckling factors at least 1.5.
- **Objective:** spar mass plus rib mass.
- **Materials:** Al 2024-T3, Al 7075-T6, Ti-6Al-4V, with typical yield values (sources in the references and in docs/report.md). An aluminium rerun with specification minimums is reported.
- **Minimum gauges (stated assumption):** web 0.5 mm, caps 1.0 mm.

## Headline results

Typical yield, minimum gauges as above. "DE" is the differential-evolution optimizer (best of 3 seeds, 3 restarts each); "grid" is the brute-force reference grid on the same space. The DE optima are 2.1 to 2.7 % lighter than the grid optima because the grid is coarse.

| Material | N | Mass, DE [g] | Spar [g] | Ribs [g] | Tip deflection [mm] | Mass, grid [g] |
|---|---|---|---|---|---|---|
| Al 2024-T3 | 2 | 204.640 | 130.935 | 73.705 | 26.674 | 210.380 |
| Al 7075-T6 | 2 | 206.643 | 132.938 | 73.705 | 27.033 | 211.662 |
| Ti-6Al-4V | 3 | 257.527 | 165.931 | 91.596 | 22.594 | 262.990 |

All three optima share the same character: web 0.5 mm, tip cap 1.0 mm, spar at 20 % chord (the bound), and a wide thin root flange (bc 18.5 mm for Al 2024-T3 with root cap 1.0 mm). Rib count has an interior minimum: for Al 2024-T3, N = 0 gives 251.1 g, N = 1 gives 219.3 g, N = 2 gives 204.6 g and N = 3 gives 207.2 g.

**Lateral-torsional buckling (LTB) governs every optimum.** Its margin is 1.001 at all three, while the other constraints have clear margins:

| Margin at the optimum | stress | deflection | web shear | cap local | LTB |
|---|---|---|---|---|---|
| Al 2024-T3 | 1.94 | 1.87 | 4.96 | 1.86 | 1.00 |
| Al 7075-T6 | 2.85 | 1.85 | 4.87 | 1.81 | 1.00 |
| Ti-6Al-4V | 3.79 | 2.21 | 7.73 | 4.28 | 1.00 |

A margin of 1.0 means exactly at the limit; 1.0 or more is feasible. Titanium is 26 % heavier than aluminium at the optimum (257.5 g against 204.6 g), because the optimizer is stability-limited, not stress-limited (the titanium stress margin at its optimum is 3.79): buckling depends on stiffness, and the specific stiffness E/rho of titanium (25.7 MN m/kg) is no better than that of Al 2024-T3 (26.3 MN m/kg; values from the materials table in docs/report.md), so its higher strength is not used and it has no stiffness-per-mass advantage. This is a qualitative reading of the result, not a derivation.

![Constraint margins at the optimum](figures/fig_margins_at_optimum.png)

![Optimum mass against rib count](figures/fig_mass_vs_N.png)

## Predictions and their scoring

Five predictions were written down before any study run (listed in [docs/specification.md](docs/specification.md)). They are scored here, including the misses:

| | Prediction | Result |
|---|---|---|
| P1 | Deflection, not stress, governs the metal optima | **Missed.** LTB governs every optimum. P1 was written before the LTB constraint was added and was not revised. |
| P2 | Optimized aluminium spar weighs 80 to 130 g, 30 to 50 % of the baseline spar | **Marginal miss.** 130.9 g and 132.9 g, 52 to 53 % of the baseline. |
| P3 | Ti-6Al-4V is not lighter than aluminium; CFRP is lightest | Metal half held (Ti is 26 % heavier). **CFRP half not tested (stage deferred, see the CFRP section).** |
| P4 | Rib count at or near the lower bound | Held: N = 2 (aluminium) and N = 3 (titanium); with N allowed from 0, an interior minimum. |
| P5 | Changing the aluminium yield basis from typical to minimum changes the optimum by less than 5 % | Held, change 0.000 %. The reason given in the prediction (deflection governs) was wrong; the real reason is that stress does not bind at the optimum, LTB does. |

## How sensitive is the optimum?

**To the constraint limits** (each row compared only with the baseline of its own method; grid baseline 210.380 g, DE baseline 204.640 g):

| Limit changed | Method | Mass change |
|---|---|---|
| Tip deflection limit 50 mm down to 30 mm | grid | +0.57 % (flat above about 30 mm) |
| Tip deflection limit 20 / 15 / 12 / 10 mm | grid | +5.00 / +14.74 / +24.74 / +46.33 % |
| Yield basis, typical to specification minimum (Al 2024-T3, Al 7075-T6) | grid | 0.00 % (stress does not bind) |
| Minimum web 0.8 mm | DE | +9.26 % |
| Minimum caps 1.5 mm | DE | +10.31 % |
| Both | DE | +18.51 % |
| LTB credit K = 1.5 / 2.0 / 2.3 on the beam LTB factor | grid | -7.53 / -10.63 / -13.41 % |
| LTB credit K = 2.3 | DE | -12.46 % (179.136 g, N = 1) |

The headline mass is therefore conditional on the minimum gauges and on the LTB constraint as modelled; the 50 mm deflection limit and the yield basis do not move it. Below about 6 mm tip deflection every front sits on design-variable bounds, so that range is bound-limited and not physical.

![Sensitivity of the optimum mass to the constraint limits](figures/fig_constraint_limits.png)

![Mass against LTB credit](figures/fig_ltb_credit.png)

**Local sensitivity around the optima** (one variable at a time, +5 %, others fixed; mass elasticity = (dm/m) / (dv/v)): cap width 0.41 to 0.43, cap thickness 0.22 to 0.25 per cap end, web thickness 0.16 to 0.21, chordwise position 0.05 to 0.06; one rib is worth about 7 to 9 % of the mass. The LTB margin changes about 2.7 to 3.0 times faster than the mass with cap width, so the optimum sits on the safe side of a sharp edge: a 5 % narrower flange saves about 2 % of the mass and is infeasible. The tip cap thickness barely helps LTB (+0.1 % margin for +1.2 % mass), consistent with the root region governing.

![Local mass sensitivity](figures/fig_sensitivity_elasticity.png)

&

*Grid-optimum mass against the allowed tip deflection (typical yield, minimum gauges). Mass is flat from 50 mm down to about 30 mm for the two aluminium alloys (about 19 mm for titanium), rises steeply below that, and is bound-limited below about 6 mm. Grid values are about 2 to 3 % above the optimizer at the plateau.*

## Methodology

**Beam model.** The spar is an Euler-Bernoulli cantilever. At each spanwise station the I-section (caps on the airfoil envelope, web between them) gives the second moment of area and the area. The bending moment comes from the elliptical lift distribution less the spar self-weight at n g; stress is evaluated at the cap and tip deflection by double integration. The model is solved in Python in milliseconds per design, which is what makes the optimization below possible.

**Buckling constraints.** Three closed-form constraints at limit load, each required to be at least 1.5:

- *Web shear panel* between rib stations, with a thickness-dependent knock-down fitted to CalculiX results.
- *Flange outstand* (cap local buckling), with a knock-down for thick strips.
- *Lateral-torsional buckling of the spar between ribs*, using a rectangle-section torsion constant and a flat 0.92 knock-down on the critical moment. It is valid only inside a stated domain (cap thickness to cap width at most 0.375, unbraced length at least three section depths); designs outside it are rejected as unverified.

Each formula was calibrated against CalculiX S8R shell *BUCKLE models of spar segments and then tested on blind cases (see Verification). Rib spacing is the panel length, so it enters the constraints; this is the only structural role ribs have in the model.

**Optimization.**

- *Grid:* 392,040 designs per material over the variable bounds with N = 0 to 10 (about 50 s on 16 cores). It serves as the reference and gives the Pareto fronts.
- *Differential evolution (DE):* five continuous variables per rib count, 3 independent restarts at population 40 x 5 = 200 individuals per seed, 3 seeds, constraint penalty 10^4, a feasibility margin target of 1.0005. A full run for the three metals took 3724 s on 16 cores. Checks: agreement with the grid, seed reproducibility, local optimality. The seed check is not three independent single runs, because each seed is already the best of its 3 restarts.

**CalculiX models used for verification.**

- *Shell (S8R):* the spar as a shell, root fixed, rib stations modelled as lateral restraints (forked supports, lateral displacement fixed), static and *BUCKLE steps, two mesh levels.
- *Solid (C3D20):* a structured hexahedral model of the real trimmed section for the baseline spar, static only, two mesh levels, lift applied half on each web face line at mid-height.

## Verification

| Stage | What was checked | Reference | Result |
|---|---|---|---|
| V1 | beam solver, prismatic cantilever, elliptical load | closed form | pass |
| V2 | beam solver, Project 03 spar section | Project 03 beam reference | pass: tip -0.117 %, volume +0.018 % on the trimmed-cap section. Not blind (this section was tried before the tolerances were written) and the -0.117 % is unexplained, so V2 is a regression guard, not independent proof |
| V3 web | shear-panel buckling formula | CalculiX S8R segment | blind cases within -0.34 to +0.72 % after the knock-down was fitted |
| V3 cap | flange-outstand formula | CalculiX S8R segment | D5 cases (two new thickness ratios, blind, plus one repeat of D1) within -2.04 to +0.63 % after the knock-down was fitted |
| V3 LTB | lateral-torsional formula with 0.92 knock-down | CalculiX S8R segment | worst FE/design ratio 1.011 on the calibration set; the first blind test **failed** on two sections (a stout section and a wide flange where the mode was local flange buckling), so the validity domain was restricted (see above) and re-tested at its edges |
| V4 S1 | shell static vs beam on the idealised shell section | CalculiX S8R | tip within 0.07 % (baseline), 0.27 % (headline optimum) and 0.26 % (gauge-limited optimum); top-flange stress within 0.9, 0.7, 0.5 %; two meshes within 0.01 % |
| V4 S2 | shell *BUCKLE against the beam buckling factors | CalculiX S8R | baseline and gauge-limited optimum: lowest FE LTB mode 2.46 and 2.33 times the beam LTB factor; headline optimum: first six FE modes are all local (root region), none LTB, so its LTB ratio is only a lower bound (at least 3.18), and the first local mode is 1.27 times the beam cap-local factor; mesh dependence of the first eigenvalue 0.16 to 0.69 % |
| V4 S3 | solid (C3D20) static, baseline | beam on the real section | tip -0.055 %, cap stress rows within 0.638 % |
| V5 | DE optimizer | brute-force grid | DE 2.1 to 2.7 % lighter than the grid optimum (finer resolution), all three checks pass |

**What the buckling comparison means.** The beam buckling constraints are conservative against the shell FE: the LTB factor by about 2.3 to 2.5 times, the local cap factor by about 1.27. This is why the headline optima are reported as upper bounds with respect to LTB, and why a beam-only study with the LTB requirement relaxed (the credit K above) is included. For K = 2.3 the DE optimum is 179.136 g (N = 1), 12.5 % lighter than the headline 204.640 g, and the CalculiX shell check of that design gives a first buckling factor of 1.647, which satisfies the required 1.5. The caveats: the FE rib stations are forked supports only, the design lies on the edge of the verified LTB domain, and other materials and load cases were not checked.

**Section idealisation.** The shell model uses an idealised section that is stiffer than the real trimmed section (for the headline optimum the beam tip deflection is 26.679 mm on the real section and 25.467 mm on the idealised one). Shell results are therefore compared with the beam on the idealised section (S1) and with the solid model on the real section (S3).

**Verification is not validation.** Every comparison above is a check that the formulas and the model are solved correctly. No test data exist for this spar, so no validation is claimed.

## CalculiX results (headline optimum and baseline)

![Headline optimum, static deformed shape at limit load](figures/fig3d_opt204_static.png)

*Headline optimum (204.6 g), CalculiX S8R shell model, static deformed shape at limit load (deformation drawn 3.9 times; tip displacement about 25.5 mm).*

![Headline optimum, first buckling mode](figures/fig3d_opt204_mode1_zoom.png)

*Headline optimum, first buckling mode (factor 3.5627): a local mode near the root. None of the first six modes is a lateral-torsional mode.*

![Baseline spar, first buckling mode (LTB)](figures/fig3d_baseline_mode1.png)

*Baseline spar (web 2 mm, caps 3 mm), first buckling mode (factor 5.4519), classified lateral-torsional.*

## CFRP stage (deferred)

The specification plans a separate final stage with a unidirectional carbon/epoxy spar, to complete prediction P3. **It has not been done and no CFRP result exists.** It was deferred deliberately: decision D14 requires one cited textbook lamina property set including all five strengths (Xt, Xc, Yt, Yc, S), and no complete source could be verified (a candidate handbook table could not be retrieved for checking, and a textbook table found gives stiffnesses, density and ply thickness but no strengths). No values were taken from memory. The decisions already taken are kept for a later addendum: one cited lamina set with no knock-down (D14); failure as maximum stress per ply in material axes at limit load with the 1.5 factor (D15); 0 degree unidirectional caps and plus/minus 45 degree web in whole plies (D16); lateral-torsional buckling from the beam formula with effective laminate stiffness, checked by a CalculiX shell buckling run (D17).

## Limitations

- **Spar-only model.** The skin, which carried nearly all of the bending in the earlier wing study, is not in the load path. The result is for a spar-sized structure with a non-structural cover, not for the complete wing.
- **One load case.** 10 kg MTOW and n = 3.8 are the author's choices. Static, symmetric, linear elastic, small displacement; no gust, fatigue, post-buckling or geometric nonlinearity.
- **Typical, not design-allowable, properties.** Yield values are typical: the aluminium data sheets mark them typical and "NOT FOR DESIGN"; the Ti-6Al-4V sheet (attributed to Allvac) labels them neither typical nor minimum. An aluminium rerun with specification minimums changes nothing; titanium has no citable minimum and was not rerun.
- **Minimum gauges are an assumption.** The headline mass depends on them (+9 to +19 % for the tested alternatives).
- **Torque path not modelled.** The lift acts at the quarter chord and the spar sits at 20 to 40 % chord. The resulting lift-line torque at the root is 2202.5 N mm, 2.78 % of the lift-only root bending moment (79106.4 N mm), and is reported, not constrained. An open-section torsion estimate for the spar alone is unphysical, because in the real wing the skin torque box carries the torque.
- **Buckling constraints are closed-form with calibrated knock-downs.** They are valid only inside the tested domain (cap thickness to cap width at most 0.375; unbraced length at least three section depths) and assume a uniform moment. They are conservative against the shell FE (LTB by 2.3 to 2.5 times, local cap by about 1.27 times). The relaxed-LTB result (179.136 g) sits on the edge of the verified domain.
- **What the CalculiX verification does not cover.** Web shear stress, stress at the flange-web junction and at the neutral axis, the region within 200 mm of the root, and torque. The FE rib stations are forked supports (lateral displacement fixed) and do not model rib flexibility or rib-spar interaction. For the headline optimum the first six shell modes are all local, so its LTB ratio is only a lower bound.
- **Global optimality is not proven.** The DE optimizer reproduces across seeds and is lighter than the grid, but it is a heuristic search; the grid is a coarse reference.
- **No validation.** No test data exist for this spar. Everything above is verification of a model against closed forms, a beam solution and CalculiX.
- **Toolchain.** The portfolio toolchain lists OpenSCAD and Gmsh. This project did not use them: the geometry is parametric in Python and the CalculiX meshes are written directly by structured Python generators.

## Reproduction

**Environment (as used):** Ubuntu 24.04 under WSL2, 16 cores, Python 3.12.3, NumPy 1.26.4, SciPy 1.11.4, Matplotlib 3.6.3, PyVista 0.48.4, CalculiX 2.23. The scripts read the CalculiX path from the environment variable `CCX`; the default is the author's machine, so set it for yours (`export CCX=/path/to/ccx`).

**Not in the repository** (regenerated by the scripts below): `results/*.npz` (the 16.5 MB design-space grids) and `simulation/` (solver inputs and outputs, 415 MB).

All commands are run from the project root unless stated. The tolerances and pass criteria were fixed before each run, except for V2 (its tolerances were written after the section had been tried; see the V2 row and section 8.1 of the report); the results files in `results/` are the committed outputs.

| Step | Command | Output |
|---|---|---|
| Beam, formulas, evaluator checks | `python3 scripts/check_v1.py`, `check_v2.py`, `check_v3a.py`, `check_v3a_design.py`, `check_v3a_ltb.py`, `check_j_series.py`, `check_ltb_design.py`, `check_evaluate.py` | `results/v1_*`, `v2_*`, `v3a_*`, `v5_evaluate_check.txt` |
| Buckling segment studies (CalculiX) | `gen_v3*.py` and `run_v3*.py`, run from `simulation/v3b` or `simulation/v3c` (see each script docstring) | `results/v3b_*`, `v3c_*` |
| Design-space grids | `python3 scripts/grid_search.py <material> full typ`; for the minimum-yield rerun `... full min` | `results/v5_grid_*` (about 50 s per material on 16 cores) |
| Optimizer | `python3 scripts/optimize.py` (arguments in the script docstring; the final run took about 62 minutes for the three metals) | `results/v5_optimizer_*` |
| Pareto front | `python3 scripts/pareto_grid.py` | `results/v5_pareto_grid.*`, Pareto figure |
| CalculiX verification V4 | `python3 scripts/run_v4_static.py`, `run_v4_buckle.py`, `run_v4_solid.py baseline`, `run_v4_relaxed.py` | `results/v4_*`, runs in `simulation/` |
| LTB credit study | `P06_LTB_CREDIT=<K> python3 scripts/grid_search.py Al2024T3 full typ`, and the same variable with `optimize.py` | `results/v5_grid_Al2024T3_typ_ltb*.txt`, `v5_optimizer_ltb2.3_Al2024T3.txt` |
| Sensitivity and torque | `python3 scripts/sensitivity_oat.py opt204` (and `relaxed23`, `al7075_opt`, `ti64_opt`; `relaxed23` needs `P06_LTB_CREDIT=2.3`), `scripts/constraint_sensitivity.py`, `scripts/torque_report.py` | `results/sens_oat_*`, `constraint_sensitivity.*`, `a1_torque_*` |
| Figures | `python3 scripts/plot_summary.py`, `scripts/plot_v4_pv.py <design> <static\|modeK>` | `figures/` |

## References

- Aluminum 2024-T3 data sheet, aerospacemetals.com: https://www.aerospacemetals.com/wp-content/uploads/2023/06/Aluminum-2024-T3.pdf
- Aluminum 7075 data sheet (quickparts.com copy): https://quickparts.com/wp-content/uploads/2024/05/Aluminum-7075.pdf
- Titanium Ti-6Al-4V Grade 5 annealed data sheet, aerospacemetals.com: https://www.aerospacemetals.com/wp-content/uploads/2023/07/Titanium-Ti-6Al-4V-Grade-5-Annealed.pdf
- The Aluminum Association, Aluminum Standards and Data, Table 11.1 (May 2009), specification minimums: https://www.aluminum.org/sites/default/files/2022-12/Table_11.1.pdf
- CalculiX, version 2.23 (finite element solver).
- Timoshenko, S. P. and Gere, J. M., Theory of Elastic Stability, equations 11.21 and 11.22, as reproduced in MIT OCW 2.080J Structural Mechanics (Fall 2013), Lecture 11: https://ocw.mit.edu/courses/2-080j-structural-mechanics-fall-2013/345c462fe40421ea0f795bd35d2e4af1_MIT2_080JF13_Lecture11.pdf and in Wierzbicki, Structural Mechanics, Section 10.3: https://eng.libretexts.org/Bookshelves/Mechanical_Engineering/Structural_Mechanics_(Wierzbicki)/10%3A_Buckling_of_Plates_and_Sections/10.03%3A_Effect_of_Boundary_Conditions
- Timoshenko, S. P. and Goodier, J. N., Theory of Elasticity, torsion of rectangular bars (series for the torsion constant; no page quoted).
- Derivations and calibration of the closed-form buckling formulas are described in [docs/report.md](docs/report.md).
