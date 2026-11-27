# Project 06 specification: UAV wing spar mass optimization

Consolidated 2026-11-27 from the original specification (approved 2026-11-05) and the author's dated working log of the study. This document states the final problem definition and decisions.

| Document | Content |
|---|---|
| [../README.md](../README.md) | Front page: results, figures, reproduction |
| [report.md](report.md) | Technical report: model, equations, verification, interpretation |
| specification.md (this file) | Final problem definition and decisions |

## 1. Research question

Which combination of spar section sizing, chordwise position, material and rib spacing minimizes the mass of the load-carrying path (spar plus ribs) of the UAV wing, while the stress, tip-deflection and buckling requirements are met at limit load?

## 2. Decisions (made by the author)

| # | Decision | Chosen | Declined |
|---|---|---|---|
| D1 | Model scope | Spar-only structural model; skin and ribs are non-structural weight. Tapered-beam sweep in Python, CalculiX verification of selected designs (refined by D12) | full spar + skin + ribs model; both compared |
| D2 | Design variables | Web and cap sizing, chordwise position, material, rib spacing | none |
| D3 | Load case | 10 kg MTOW, limit load factor n = 3.8, half-wing lift 186.39 N, elliptical; only spar self-weight applied (skin and rib weight relief neglected, conservative) | 5 kg; 20 kg as in Project 03 |
| D4 | Tip-deflection limit | 5 % of semi-span = 50 mm | not worse than the Project 03 spar; 10 % of semi-span |
| D5 | Objective | Spar mass + rib mass | spar mass only; two-objective Pareto |
| D6 | Materials | Al 2024-T3 (baseline), Al 7075-T6, Ti-6Al-4V, CFRP unidirectional (CFRP deferred by D18) | none |
| D7 | Yield basis | Typical values for all metals, plus an aluminium rerun with cited specification minimums (Al 2024-T3 290 MPa, Al 7075-T6 483 MPa) | typical only; minimums where cited |
| D8 | Role of ribs | Lateral-torsional buckling of the spar between ribs (unbraced length = rib spacing) added as a third local-buckling constraint | two panel modes only; dropping rib spacing |
| D9 | LTB torsion constant | Rectangle torsion constants (formula B) with a flat bounding knock-down 0.92 on the critical moment, confirmed blind; uniform moment kept | revised J only; moment-gradient factor C1 |
| D10 | LTB validity domain | Keep 0.92 and restrict validity to tc/bc <= 0.375 and L >= 3 hs; designs outside are rejected as unverified | lower knock-down to 0.88; both |
| D11 | Study bounds | Section 5 bounds with rib count widened to 0 to 10; minimum gauges (web 0.5 mm, caps 1.0 mm) and spar position 20 to 40 % chord kept as stated assumptions, with a documented gauge-sensitivity study | keep N >= 2; raise the gauge minima for the headline result |
| D12 | CalculiX verification model | S8R shell spar (rib stations as lateral restraints; static and *BUCKLE) for three designs, plus a C3D20 solid static check of the baseline | shell only; solid only |
| D13 | Beam buckling constraints found conservative against the shell FE | Keep the constraints and headline optima, report them as upper bounds with respect to LTB, add a beam-only study with the LTB requirement relaxed | recalibrate with a factor; upgrade the beam LTB physics |
| D14 | CFRP material | One cited textbook unidirectional carbon/epoxy lamina set, no knock-down | textbook plus knock-down case; pultruded or woven set |
| D15 | CFRP failure criterion | Maximum stress per ply in material axes at limit load with the 1.5 factor | Tsai-Wu; max stress governing plus Tsai-Wu reported |
| D16 | CFRP layup | 0 degree unidirectional caps and plus/minus 45 degree web, whole plies of one ply thickness | quasi-isotropic everywhere; ply counts as design variables |
| D17 | CFRP LTB | Beam formula with effective sideways-bending and torsion stiffness from the laminates, optimum checked by a CalculiX shell *BUCKLE run | shell buckling in the loop; omit LTB |
| D18 | CFRP stage | Deferred to a later addendum until a verified, cited lamina property set exists (D14 to D17 stand); the metal study is published first | keep searching now; supply a source |
| D19 | Reader-facing documentation | Standalone technical report (report.md) linked from the README | sections added to the README only; leave as is |
| D20 | Specification layout | One clean consolidated specification in the repository; the dated working log of the study is kept locally and is not published | publishing the log as a separate file; banner and reorder only |

Approved with the specification (2026-11-05):
- A1: spar position is a variable, but its effect on bending is expected to be weak (airfoil depth is 11.5 % of the chord at 20 %, 12.0 % at 30 %, 11.6 % at 40 %). The lift-line torque (lift at the quarter chord against the spar) is computed and reported, not constrained.
- A2: CFRP is a separate final stage, started only after the metal study is verified.

## 3. Wing and model (carried over from Project 03)

- NACA 0012, chord c(z) = 300 - 0.15 z mm, half-span b = 1000 mm, z measured from the root.
- I-spar, depth equal to the local airfoil depth at the spar position (caps lie on the airfoil envelope). Depth is therefore not an independent variable.
- Baseline spar (Project 03 spar v2): position 30 % chord, caps 8 x 3 mm, web 2 mm, Al 2024-T3, about 250 g.
- Ribs: solid airfoil plates, 1.5 mm thick, Al 2024-T3, at the root, the tip and N interior stations (rib material and thickness are not variables). Ribs add mass to the objective and set the unbraced length of the spar web and flanges; they add no bending stiffness.
- Beam model: Euler-Bernoulli, I(z) and A(z) from the actual section at each station, double integration for deflection.
- Verification FEA: CalculiX S8R shell and C3D20 solid models (D12).

## 4. Load case

- Half-wing lift L = n m g / 2 = 3.8 x 10 x 9.81 / 2 = 186.39 N.
- Elliptical spanwise distribution q(z) = q0 sqrt(1 - (z/b)^2) with q0 = 4 L / (pi b), so the integral equals L.
- Spar self-weight at n g acts against the lift. Skin and rib weight relief is neglected (conservative, stated assumption).
- Limit load as above; the ultimate factor 1.5 enters through the yield requirement in section 6.
- The 10 kg MTOW and n = 3.8 are the author's choices, not sourced requirements.

## 5. Design variables and bounds (bounds are implementation choices)

| Variable | Range | Grid step |
|---|---|---|
| Web thickness | 0.5 to 3 mm | 0.25 |
| Cap width | 6 to 20 mm | 2 |
| Cap thickness at the root, linear taper to the tip value | 1 to 5 mm | 0.5 |
| Cap thickness at the tip | 1 to 5 mm | 0.5 |
| Spar position | 20 to 40 % chord | 0.05 |
| Interior ribs N | 0 to 10 | 1 |
| Material (categorical) | Al 2024-T3, Al 7075-T6, Ti-6Al-4V | |

The grid has 392,040 designs per material. The differential-evolution optimizer searches the five continuous variables within the same ranges for each N.

## 6. Constraints (at limit load)

1. Stress: maximum von Mises stress at most yield / 1.5.
2. Tip deflection at most 50 mm.
3. Web shear buckling factor at least 1.5, with rib spacing as the panel length.
4. Cap (flange outstand) local buckling factor at least 1.5.
5. Lateral-torsional buckling factor at least 1.5, unbraced length equal to the rib spacing (D8).

A design outside the verified range of a buckling formula, including the D10 domain, is counted as infeasible ("unverified"). Material properties with their sources are in the report (section 4). Properties are typical values, not design allowables.

## 7. Objective

Minimize m = m_spar + m_ribs. The mass of each part is also reported separately.

## 8. Required outputs

- Mass against tip deflection Pareto front per material.
- The optimum design and the constraint that governs it.
- Sensitivity of mass to each variable.
- CalculiX verification of selected designs against the beam model.
- Torque about the spar from the lift line, reported.
- Figures, results files, README, report.

## 9. Verification plan (tolerances were fixed before each run)

| Stage | Check | Reference |
|---|---|---|
| V1 | Beam solver, prismatic cantilever, elliptical load | closed form |
| V2 | Beam solver, Project 03 spar v2, 24.5 N and n = 1 | Project 03 beam reference 2.157189 mm |
| V3 | Web shear, cap outstand and lateral-torsional buckling formulas | CalculiX S8R *BUCKLE on spar segments, calibrated then tested blind |
| V4 | Shell static and buckling (S1, S2) and solid static (S3) at selected designs | the beam model on the same section |
| V5 | Optimizer | brute-force grid over the same space |
| D13 study | Relaxed LTB requirement with a shell check of the relaxed optimum | CalculiX S8R *BUCKLE |

## 10. Validation

None. No test data exist for this spar, so no validation is claimed. All comparisons are verification.

## 11. Predictions written before any study run (scored afterwards)

All five were written down on 2026-11-05, before any study run. Scoring: report section 2.

- P1: deflection, not stress, governs the metal optima.
- P2: the optimized aluminium spar weighs about 80 to 130 g, 30 to 50 % of the baseline.
- P3: Ti-6Al-4V is not lighter than aluminium (E/rho about equal); CFRP is the lightest.
- P4: the rib count sits at or near its lower bound.
- P5: changing the aluminium yield basis from typical to minimum changes the optimized mass by less than 5 %.

## 12. Known limitations

- Spar-only model: the skin, which carried nearly all of the bending in Project 03, is not in the load path.
- One load case; MTOW, load factor and yield values are the author's assumptions or typical values.
- Buckling constraints are closed-form with calibrated knock-downs, valid inside a stated domain, and conservative against the shell FE; they were checked on segments and selected designs, not on every design.
- No validation against test data.
- The CFRP stage is not done (D18). The full list is in the report and the README.

## 13. Provenance

Comments in some scripts cite "Amendment N". These refer to the author's dated working log of the study (decisions, pass criteria fixed before each run, results and corrections), which is kept locally and is not published. Its decisions and criteria are summarized in this document and in the report.
