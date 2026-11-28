# Spar mass optimization for a small UAV wing: technical report

Project 06 of the FEA portfolio. Status 2026-11-27: metal study (Al 2024-T3, Al 7075-T6, Ti-6Al-4V) complete and verified against CalculiX; the carbon-fibre stage is deferred (see the README). The README is the short front page; this report gives the model, the equations, the verification and the interpretation. The problem definition and decisions are in `specification.md`.

## 1. Summary and engineering decision

**Question.** Which spar section, chordwise position, material and rib spacing minimize the mass of the load-carrying path (spar plus ribs) of the wing, with stress, tip deflection and buckling requirements met at limit load?

**Method.** A tapered Euler-Bernoulli I-spar model in Python with closed-form buckling constraints, calibrated and tested against CalculiX S8R shell buckling models; a brute-force grid and a differential-evolution optimizer; selected optima re-checked in CalculiX with shell (static and buckling) and C3D20 solid models.

**Result.**

| Material | Interior ribs N | Mass [g] | Spar [g] | Ribs [g] | Tip deflection [mm] | Grid mass [g] |
|---|---|---|---|---|---|---|
| Al 2024-T3 | 2 | 204.640 | 130.935 | 73.705 | 26.674 | 210.380 |
| Al 7075-T6 | 2 | 206.643 | 132.938 | 73.705 | 27.033 | 211.662 |
| Ti-6Al-4V | 3 | 257.527 | 165.931 | 91.596 | 22.594 | 262.990 |

The Al 2024-T3 optimum is web 0.5 mm, cap width 18.511 mm, root and tip cap thickness 1.0 mm, spar at 20 % chord, N = 2. All three optima sit at the minimum gauges and at the 20 % chord bound. Lateral-torsional buckling (LTB) is the binding constraint at every optimum (margin 1.001); stress and deflection have clear margins:

| Margin at the optimum | stress | deflection | web shear | cap local | LTB |
|---|---|---|---|---|---|
| Al 2024-T3 | 1.94 | 1.87 | 4.96 | 1.86 | 1.00 |
| Al 7075-T6 | 2.85 | 1.85 | 4.87 | 1.81 | 1.00 |
| Ti-6Al-4V | 3.79 | 2.21 | 7.73 | 4.28 | 1.00 |

**Engineering decision (draft interpretation, within this model only).**

1. Use aluminium. Al 2024-T3 and Al 7075-T6 differ by less than 1 % in mass, and titanium is 26 % heavier. Stress never binds, so the higher strength of 7075-T6 and of titanium earns nothing.
2. The mass lever is stability, not strength. The LTB requirement and the minimum gauges set the mass: raising both minimum gauges costs 18.51 %, and crediting the beam LTB factor by 2.3 (the shell FE found it conservative by 2.3 to 2.5 times) lowers the optimum by 12.46 % to 179.136 g, with a CalculiX shell check giving a first buckling factor of 1.647 (at least 1.5 required) under the caveats in section 12.
3. The 50 mm tip-deflection limit is slack: optimum mass is flat from 50 mm down to about 30 mm for the aluminium alloys.

This is a model-based preliminary result for a spar-only structure with one load case and typical material properties. It is not a design allowable and not validated against test data.

## 2. Predictions

Five predictions were written down before any study run (listed in the specification) and are scored here, including the misses. P1 is the working hypothesis of the study and was wrong.

| | Prediction | Result |
|---|---|---|
| P1 | Deflection, not stress, governs the metal optima | **Missed.** LTB governs every optimum. P1 was written before the LTB constraint was added and was not revised. |
| P2 | Optimized aluminium spar weighs 80 to 130 g, 30 to 50 % of the baseline spar | **Marginal miss.** 130.9 g and 132.9 g, 52 to 53 % of the baseline. |
| P3 | Ti-6Al-4V is not lighter than aluminium; CFRP is lightest | Metal half held (Ti is 26 % heavier). CFRP half not tested (stage deferred). |
| P4 | Rib count at or near the lower bound | Held: N = 2 (aluminium) and N = 3 (titanium); with N allowed from 0, an interior minimum. |
| P5 | Changing the aluminium yield basis from typical to minimum changes the optimum by less than 5 % | Held, change 0.000 %. The reason given in the prediction (deflection governs) was wrong; stress does not bind at the optimum, LTB does. |

## 3. Problem definition

**Note.** This section describes the final model; the decisions behind it (D1 to D20) are tabulated in the specification.

**Wing.** NACA 0012, chord c(z) = 300 - 0.15 z mm, half-span b = 1000 mm, z measured from the root (carried over from an earlier project in this portfolio). The spar is an I-section whose depth equals the local airfoil depth at the spar position, so depth is not a variable. Caps lie on the airfoil envelope.

**Ribs.** Solid airfoil plates, 1.5 mm Al 2024-T3, at the root, the tip and N interior stations spaced b / (N + 1). They add mass and set the unbraced length of the spar; they add no bending stiffness. Rib material and thickness are not variables.

**Load case (the author's choice, not a sourced requirement).** 10 kg maximum take-off mass, limit load factor n = 3.8, half-wing lift L = n m g / 2 = 186.39 N with an elliptical spanwise distribution q(z) = q0 sqrt(1 - (z/b)^2), q0 = 4 L / (pi b), so that the integral of q equals L. Spar self-weight acts at n g against the lift. Skin and rib weight relief is neglected (conservative).

**Design variables.**

| Variable | Range | Grid step |
|---|---|---|
| Web thickness tw | 0.5 to 3 mm | 0.25 |
| Cap width bc | 6 to 20 mm | 2 |
| Cap thickness at the root, tcr | 1 to 5 mm | 0.5 |
| Cap thickness at the tip, tct | 1 to 5 mm | 0.5 |
| Spar position xc | 20 to 40 % chord | 0.05 |
| Interior ribs N | 0 to 10 | 1 |
| Material | Al 2024-T3, Al 7075-T6, Ti-6Al-4V | categorical |

Cap thickness varies linearly from tcr at the root to tct at the tip. The bounds are implementation choices. The minimum web gauge 0.5 mm and minimum cap gauge 1.0 mm are stated assumptions whose effect is quantified in the sensitivity study. The differential-evolution optimizer searches the same ranges continuously.

**Constraints at limit load** (margin = capacity / requirement; a design is feasible when every margin is at least 1):

1. Stress: maximum von Mises stress at most yield / 1.5.
2. Tip deflection at most 50 mm (5 % of the half-span).
3. Web shear buckling factor at least 1.5, with rib spacing as the panel length.
4. Cap (flange outstand) local buckling factor at least 1.5.
5. Lateral-torsional buckling factor at least 1.5, unbraced length equal to the rib spacing.

A design outside the verified range of a buckling formula is counted as infeasible ("unverified"); section 5 gives the ranges.

**Objective.** Minimize m = m_spar + m_ribs. Both parts are reported separately.

## 4. Materials

Typical values, not design allowables. The aluminium data are the Aluminum Association values as reproduced on the aerospacemetals.com data sheets, which mark them typical and "NOT FOR DESIGN". The Ti-6Al-4V sheet (attributed to Allvac) labels them neither typical nor minimum. Sources are in the references.

| Material | E [GPa] | Poisson | Density [kg/m3] | Yield, typical [MPa] | Ultimate, typical [MPa] | Yield, specification minimum [MPa] | E/density [MN m/kg] |
|---|---|---|---|---|---|---|---|
| Al 2024-T3 | 73.1 | 0.33 | 2780 | 345 | 483 | 289.6 | 26.29 |
| Al 7075-T6 | 71.7 | 0.33 | 2810 | 503 | 572 | 482.6 | 25.52 |
| Ti-6Al-4V (annealed) | 113.8 | 0.342 | 4430 | 880 | 950 | none citable | 25.69 |

The specification minimums are the Aluminum Standards and Data, Table 11.1 limits for extruded products up to 0.249 in thickness (2024-T3 42 ksi, 7075-T6 70 ksi). Titanium has no citable minimum and was not rerun on a minimum basis. The three materials have almost the same specific stiffness E/density, which matters for the stability-limited optimum (section 11).

## 5. Theory and governing equations

Everything below is what `scripts/beam.py`, `scripts/local_buckling.py`, `scripts/ltb_design.py` and `scripts/evaluate.py` implement. Units are mm, N, MPa, tonne and s.

### 5.1 Section geometry

Chord, with the spanwise coordinate $z$ running from the clamped root ($z = 0$) to the tip ($z = b = 1000$ mm):

$$c(z) = 300 - 0.15\,z$$

NACA 0012 half-thickness as a fraction of the chord at $x_c$, the spar position as a fraction of the chord:

$$\frac{y_t}{c} = 0.6\left(0.2969\sqrt{x_c} - 0.1260\,x_c - 0.3516\,x_c^2 + 0.2843\,x_c^3 - 0.1015\,x_c^4\right)$$

The spar depth equals the airfoil depth, $H(z) = 2\,(y_t/c)\,c(z)$. The cap thickness tapers linearly, $t_c(z) = t_{cr} + (t_{ct} - t_{cr})\,z/b$, and the clear web height is $h_w = H - 2\,t_c$ (a design with $h_w \le 0$ is rejected). The caps have width $b_c$; their inner faces are flat at $y = \pm(H/2 - t_c)$ and their outer faces follow the airfoil envelope across the cap width (trimmed caps, as in the Project 03 CAD). The area $A$, the second moment $I$ about the neutral axis, the outer-fibre distance $y_{max}$ and the first moment $Q_j$ of one cap are integrated numerically from this section. The buckling formulas below treat the caps as flat plates, which is a stated limitation.

### 5.2 Loading and beam response

Elliptical lift, normalised so that its integral equals the half-wing lift $L = n\,m\,g/2 = 186.39$ N:

$$q(z) = q_0\sqrt{1 - (z/b)^2}, \qquad q_0 = \frac{4L}{\pi b}$$

Spar self-weight per unit length, with $g = 9810$ mm/s$^2$ and load factor $n = 3.8$:

$$w(z) = A(z)\,\rho\,g\,n$$

Shear force, bending moment, slope and deflection of the clamped-free Euler-Bernoulli beam, all by trapezoidal integration along the span:

$$V(z) = \int_z^{b} \left(q - w\right) d\zeta, \qquad M(z) = \int_z^{b} V\,d\zeta$$

$$\theta(z) = \int_0^{z} \frac{M}{E\,I}\,d\zeta, \qquad v(z) = \int_0^{z} \theta\,d\zeta$$

The tip deflection is $v(b)$ and the spar mass is $m_{spar} = \rho\int_0^b A\,dz$. The evaluator uses 401 stations along the span.

### 5.3 Stress

Three stresses are evaluated at every station and the largest von Mises value over the span is used:

$$\sigma_{outer} = \frac{|M|\,y_{max}}{I}$$

$$\sigma_j = \frac{|M|\,h_w/2}{I}, \qquad \tau_j = \frac{|V|\,Q_j}{I\,t_w}, \qquad \sigma_{vm,j} = \sqrt{\sigma_j^2 + 3\,\tau_j^2}$$

$$Q_{na} = Q_j + \frac{t_w\,(h_w/2)^2}{2}, \qquad \sigma_{vm,na} = \sqrt{3}\,\frac{|V|\,Q_{na}}{I\,t_w}$$

These are the outer fibre of the cap (uniaxial bending), the flange-web junction (bending plus shear) and the neutral axis (shear only). The allowable stress is the yield stress divided by 1.5.

### 5.4 Buckling constraints

The critical-stress formulas are the classical thin-plate results (Timoshenko and Gere, equations 11.21 and 11.22), with knock-downs fitted to and tested against CalculiX S8R shell models (section 8). The rib spacing $a = b/(N+1)$ is the panel length. At every station along the span the buckling factor is the critical value of the local section divided by the applied value at that station, and the smallest factor over the span is the design's factor for that mode. The applied values are the web shear stress at the neutral axis, $\tau = |V|\,Q_{na}/(I\,t_w)$, the cap bending stress at the cap mid-thickness, $\sigma_{cap} = |M|\,(h_w/2 + t_c/2)/I$, and, for LTB, the bending moment $|M|$ against the capacity of the local section. The cap outstand width is $b = (b_c - t_w)/2$.

**Web shear panel**, simply supported on four edges, $s$ the short and $l$ the long side of the panel:

$$\tau_{cr,thin} = k\,\frac{\pi^2 E}{12\,(1-\nu^2)}\left(\frac{t_w}{s}\right)^2, \qquad k = 5.35 + 4\,(s/l)^2$$

$$\tau_{cr} = \frac{\tau_{cr,thin}}{1 + 14\,(t_w/h_w)^2}$$

The factor 14 was fitted to CalculiX results and verified for $a/h_w \ge 2.8$ and $t_w/h_w$ from 0.027 to 0.1.

**Cap outstand**, one edge free and the other simply supported, uniform compression, $b$ the outstand width and $t$ the cap thickness:

$$\sigma_{cr} = \left[\frac{6\,(1-\nu)}{\pi^2} + \left(\frac{b}{a}\right)^2\right]\frac{\pi^2 E}{12\,(1-\nu^2)}\left(\frac{t}{b}\right)^2\left(1 - 0.72\,\frac{t}{b}\right)$$

The first bracket term equals the thin-plate constant 0.456 for $\nu = 0.25$ and 0.4073 for $\nu = 0.33$ (the aluminium value). The knock-down $1 - 0.72\,t/b$ accounts for shear deformation in thick strips. It was verified for $t/b$ from 0.025 to 0.2 and $a/b$ from 4 to 20; $t/b$ is capped at 0.2 and a design beyond that range is flagged.

**Lateral-torsional buckling (LTB)** of the I-section between ribs, doubly symmetric, uniform moment, forked ends, unbraced length $L$ equal to the rib spacing:

$$M_{cr} = \frac{\pi}{L}\sqrt{E\,I_y\,G\,J}\;\sqrt{1 + \frac{\pi^2 E\,C_w}{G\,J\,L^2}}$$

$$I_y = \frac{2\,t_c\,b_c^3}{12} + \frac{h_w\,t_w^3}{12}, \qquad h_s = h_w + t_c, \qquad C_w = \frac{I_y\,h_s^2}{4}, \qquad G = \frac{E}{2\,(1+\nu)}$$

The torsion constant is the sum over the two caps and the web of the rectangle value

$$J = 2\,J_{rect}(b_c, t_c) + J_{rect}(h_w, t_w), \qquad J_{rect}(b,t) = b\,t^3\left[\frac13 - 0.21\,\frac{t}{b}\left(1 - \frac{t^4}{12\,b^4}\right)\right]$$

where $b$ is the long side. This form agrees with the exact St Venant series within 0.261 % for $t/b$ from 0.005 to 1. The thin-wall form $J = (2\,b_c t_c^3 + h_w t_w^3)/3$ was found by CalculiX to be up to 11 % non-conservative for stout sections and is not used. The design capacity is

$$M_{cr,design} = 0.92\,M_{cr}$$

with the clear web height $h_w$. The factor 0.92 bounds the worst CalculiX/formula ratio observed inside the verified domain. The formula is valid only for $t_c/b_c \le 0.375$ and $L \ge 3\,h_s$; a design outside this domain is rejected as unverified. A uniform moment is conservative where the moment decreases along the bay.

**Range flags.** Besides the LTB domain, a design is flagged as outside the verified range of a formula when the cap outstand has $t/b > 0.2$, the web has $t_w/h_w > 0.1$, or the web panel has $a/h_w < 2.8$, and the corresponding factor is below 3; a flagged design is counted as infeasible (unverified). The LTB domain is checked at every station, and a section with a rectangle thicker than it is wide gets an LTB factor of zero.

### 5.5 Margins and feasibility

Each constraint is expressed as a margin, capacity divided by requirement:

| Constraint | Margin |
|---|---|
| Stress | $(\sigma_y/1.5)\,/\,\max\sigma_{vm}$ |
| Tip deflection | $50\ \text{mm}\,/\,\lvert v(b)\rvert$ |
| Web shear | $f_{web}/1.5$ |
| Cap outstand | $f_{cap}/1.5$ |
| LTB | $K\,f_{LTB}/1.5$ |

with $f$ the buckling factors and $K = 1$ in every published result except the relaxed-LTB study of section 10, where $K$ is a credit applied to the beam LTB factor. A design is feasible when every margin is at least 1, it lies inside the LTB domain and no formula range flag is raised. The binding constraint is the one with the smallest margin.

### 5.6 Rib mass

Ribs are solid airfoil plates of thickness $t_{rib} = 1.5$ mm in Al 2024-T3, at the root, the tip and $N$ interior stations $z_i = i\,b/(N+1)$, $i = 0 \ldots N+1$:

$$m_{rib} = \rho_{rib}\,t_{rib}\sum_{i=0}^{N+1}\kappa\,c(z_i)^2$$

with $\kappa$ the NACA 0012 airfoil area per unit chord squared (a constant in `evaluate.py`). The total mass minimized is $m = m_{spar} + m_{rib}$.

## 6. Optimization method

### 6.1 Brute-force grid

The grid evaluates every combination of $t_w$ (11 values), $b_c$ (8), $t_{cr}$ (9), $t_{ct}$ (9), $x_c$ (5) and $N$ (11), which is 392,040 designs per material (steps in section 3). It takes about 50 s per material on 16 cores. It serves as the reference optimum, supplies the Pareto fronts of mass against tip-deflection limit, and drives the constraint-limit sweeps of section 10. The grid optimum is coarse: its step sizes cap how close it can get to the continuous optimum.

### 6.2 Differential evolution

For each material and each $N = 0 \ldots 10$, SciPy's differential evolution searches the five continuous variables $(t_w, b_c, t_{cr}, t_{ct}, x_c)$ within the section 3 ranges to minimize

$$m_{spar} + m_{rib} + 10^4\ \text{g} \times (\text{constraint violation})$$

The violation is counted when a margin is below the target 1.0005, the design is outside the LTB domain or a formula range flag is raised. The target sits slightly inside the constraint so that the result is strictly feasible. Each (material, $N$, seed) task runs three independent restarts (population 40 x 5 = 200 individuals) with different seeds and keeps the best penalized result; three seeds are run; the best strictly feasible design over $N$ and seeds is the optimum of that material, re-evaluated with `evaluate()`. The first version (population 20, one run per task, penalty $10^3$) failed the seed-reproducibility check and was replaced by this one. A full run for the three metals took 3724 s on 16 cores.

### 6.3 Acceptance checks

The optimizer result was accepted only if all three checks passed:

1. The optimum is strictly feasible and at most 0.5 % above the grid optimum (it may be lighter, because the continuous space contains the grid).
2. The optimum masses of the three seeds agree within 0.3 %.
3. No feasible design with more than 0.1 % less mass exists among 4000 random designs within $\pm 1$ % of each variable at the optimum.

Because each seed already keeps the best of three restarts, check 2 does not compare three independent single runs.

## 7. CalculiX models

All CalculiX models use the same Al 2024-T3 constants as the design study (E = 73,100 MPa, Poisson 0.33, density 2.78e-9 t/mm3). The inputs are written by structured Python generators (`scripts/gen_v3*.py`, `gen_v4_shell.py`, `gen_v4_solid.py`), not by Gmsh, and solved with CalculiX 2.23.

### 7.1 Segment models for the buckling formulas (V3)

S8R shell models with `*BUCKLE`, two mesh levels each.

- **Web shear panel:** a simply supported panel under uniform shear, panel lengths $a$ = 200, 100 and 40 mm, 6 and 12 elements across the web height. The $a$ = 40 mm cases are reported but not counted, because the design space has $a/h_w \ge 2.8$.
- **Cap outstand:** a strip with one free edge under uniform compression, 4 and 8 elements across the strip.
- **LTB segment:** an I-section of S8R shells, web in the plane $z = 0$ between the flange mid-planes (height $h_s = h_w + t_c$), loaded by pure moment $M_0 = 1000$ N mm at both ends as consistent nodal forces of the membrane stress $-M_0\,y/I_x$. Forked ends: lateral displacement and twist prevented on every node of both end sections, warping and in-plane rotation free. Section S1 (web 0.8, clear web 30, cap 1, width 8 mm) and S2 (web 2, clear web 30, cap 3, width 8 mm, the baseline root section) at several lengths, then blind sections B1 to B3 at the domain edges.

### 7.2 Spar shell model (V4, S1 and S2)

Axes: $z$ along the span (root $z = 0$ clamped, tip $z = b$), $y$ vertical (lift in $+y$), $x$ chordwise. The web lies in the plane $x = 0$ between the flange mid-planes $y = \pm h_s/2$, with $h_s(z) = H(z) - t_c(z)$. The flanges (width $b_c$) lie in the planes $y = \pm h_s/2$ and join the web at $x = 0$. The flange thickness is set per spanwise row of elements at the row mid-span value, which is exact for the linear taper.

| Item | Definition |
|---|---|
| Element | S8R shell |
| Meshes | coarse: 150 elements along the span, 4 across the flange, 4 across the web; fine: 300, 6, 6 |
| Lift | elliptical, half-wing lift 186.39 N, as consistent nodal forces on the web mid-height nodes (no torque, as in the beam model) |
| Self-weight | gravity $3.8 \times 9810$ mm/s2 in $-y$; rib mass not applied |
| Root | every section node clamped (UX, UY, UZ) |
| Rib stations | $z = r\,b/(N+1)$, $r = 1 \ldots N+1$ (the last is the tip): UX = 0 on every section node (forked ends) |
| Static output | displacement on the web mid-height nodes, stress on the top-flange elements |
| Buckling step | `*BUCKLE`, 6 modes; the eigenvalue multiplies the whole limit-load pattern (lift plus gravity at 3.8 g), so it is directly comparable with the beam factors |

The mesh is read from the `.inp` file, not from the solver's `.frd`, because for S8R shells the `.frd` holds the expanded three-dimensional output.

A buckling mode is classified lateral-torsional when at least 80 % of its largest displacement is lateral motion ($u_x$) at the flange-web junction nodes; otherwise it is a local flange or web mode.

**Section idealisation.** The shell web spans the full distance $h_s$ between flange mid-planes and therefore overlaps the caps, which makes the shell model stiffer than the real trimmed section. Shell results are compared with the beam on the same idealised section; the real section is checked by the solid model.

**Designs checked** (all Al 2024-T3):

| Design | Web [mm] | Cap width [mm] | Cap thickness root / tip [mm] | Spar position | N |
|---|---|---|---|---|---|
| baseline | 2.0 | 8.0 | 3.0 / 3.0 | 30 % | 4 |
| headline optimum (204.6 g) | 0.5 | 18.511 | 1.0 / 1.0 | 20 % | 2 |
| gauge-limited optimum (242.5 g) | 0.8 | 9.039 | 3.390 / 1.5 | 20 % | 2 |

### 7.3 Solid model (V4, S3)

C3D20 structured hexahedra of the real trimmed section for the baseline spar, static only, two mesh levels (1,400 and 8,800 elements; 10,373 and 53,191 nodes). The root face is clamped and the lift is applied half on each web face line at mid-height.

### 7.4 Relaxed-LTB check

The relaxed optimum of section 10 (web 0.5, cap width 8.228, root cap 3.085, tip cap 1.0 mm, 20 % chord, $N = 1$) was run through the verified shell machinery, static and `*BUCKLE`, on the 150 and 300 element meshes.

## 8. Verification

Verification asks whether the model is solved correctly; it is not validation. Each stage had a tolerance written before the run, with one exception: the V2 tolerances were written after the trimmed-cap section had been tried (section 8.1). Stages that failed are reported with what they led to.

### 8.1 Beam solver (V1, V2)

**V1** checks a prismatic cantilever under the elliptical load against closed forms and an independent quadrature. Criteria: five errors below 0.05 % at 2001 stations, quadrature agreement within $10^{-6}$ %, and an observed convergence order between 1.0 and 2.5. Result: passed.

**V2** compares the beam on the Project 03 spar section with that project's reference (tip deflection 2.157189 mm, volume 89,910.4455 mm3). Criteria: tip within 0.25 %, volume within 0.05 %, and both converged. Result: tip $-0.117$ %, volume $+0.018$ %. Disclosure: the trimmed-cap section was tried before these tolerances were written, so they are not blind, and the remaining $-0.117$ % is unexplained (suspected cause: how the Project 03 CAD defined the cap inner faces). V2 is a regression guard, not an independent proof; the beam model is checked on Project 06 designs in V4.

### 8.2 Buckling formulas against CalculiX (V3)

Criterion for all segment tests: the finer-mesh FE within 5 % of the formula and the two meshes within 2 % of each other, with the formulas then tested blind on cases not used for fitting.

| Formula | What happened | Outcome |
|---|---|---|
| Web shear | The thin-plate formula failed at $t_w/h_w = 0.075$ ($-7.5$ %). A thickness knock-down $1/(1 + 14\,(t_w/h_w)^2)$ was fitted. | Blind test ($t_w/h_w$ 0.033, 0.0625, 0.1; $a$ = 200 and 100 mm): within $-0.34$ to $+0.72$ % |
| Cap outstand | The first run failed ($-17$ %): the lowest mode at one length was an in-plane column mode, and the coefficient 0.456 is for Poisson 0.25. A hold-out at $t = 2$ mm then failed the $(t/b)^2$ form; the deficit grew linearly with $t/b$ (about 7.2 % per 0.1 of $t/b$, measured at $b = 10$ mm and $a = 100$ mm). The knock-down $1 - 0.72\,t/b$ and a Poisson-dependent coefficient were adopted. | Blind test $t/b$ = 0.075 and 0.15 plus one repeat of an earlier case: within $-2.04$ to $+0.63$ % |
| LTB | The thin-wall formula was 8.9 to 11.2 % non-conservative for the stout section S2 ($L = 100$ to 300 mm). Rectangle torsion constants (checked against the St Venant series, within 0.261 %) and a flat knock-down 0.92 were adopted. | Worst FE/design ratio 1.011 on the calibration set. The first blind test then **failed** on two sections: a stout section (tc/bc 0.5) at $L = 100$ mm (FE/formula 0.887) and a wide flange where the mode was local flange buckling (0.57). |

The LTB failure led to decision D10: keep 0.92, restrict the formula to $t_c/b_c \le 0.375$ and $L \ge 3\,h_s$, and reject designs outside it as unverified. The wide flange was re-scored against the full constraint set (the cap-outstand limit governs). Rescoring result: all six in-domain blind cases have FE at least the smaller of the cap-outstand limit and 0.92 of the formula, with ratios from 1.0100 to 1.1049. The domain was not widened. A fresh blind round at the domain edges is the open item before it could be.

### 8.3 Spar shell and solid models against the beam (V4)

| Stage | Criterion (set before any V4 data) | Result |
|---|---|---|
| S1 static, three designs | tip within 3 %; cap stress at $z$ = 200 to 800 mm within 5 %; mesh refinement changes both by under 2 % | tip within 0.07 / 0.27 / 0.26 %; top-flange stress within 0.9 / 0.7 / 0.5 %; two meshes within 0.01 % |
| S2 buckling | lowest mode lateral-torsional; FE factor at least 0.95 of the beam factor; the excess reported | passed after a correction (below). Baseline and gauge-limited optimum: lowest LTB mode 2.46 and 2.33 times the beam LTB factor. Headline optimum: the first six modes are all local (root region), none lateral-torsional, so its LTB ratio is only a lower bound (at least 3.18); its first local mode is 1.27 times the beam cap factor. Mesh dependence of the first eigenvalue 0.16 / 0.69 / 0.33 % |
| S3 solid, baseline | tip within 3 % of the beam on the real section | tip $-0.055$ %; cap stress rows within 0.638 % |

**S2 correction.** The first S2 run was scripted as a pass but not accepted: the mode labelled "mode 1" was the static solution (the first displacement block in the output), and an off-by-one in the script shifted every mode. The classification was invalid until the script was corrected; the accepted S2 results are from the corrected script.

**S3 correction, made before any S3 data existed.** The registered criterion "solid tip within 5 % of the shell model" cannot be met by construction, because the shell uses the idealised section and the solid the real one. S3 is therefore a comparison with the beam on the real section.

**Section idealisation, quantified.** For the headline optimum the beam tip deflection is 26.679 mm on the real section and 25.467 mm on the idealised one; the shell gives 25.534 mm (coarse) and 25.536 mm (fine), 0.26 to 0.27 % from the idealised beam.

**Reading the buckling result.** The beam buckling constraints are conservative against the shell FE: lateral-torsional by about 2.3 to 2.5 times and local cap buckling by about 1.27 times. The headline optima are therefore reported as upper bounds with respect to LTB, and the relaxed-LTB study of section 10 quantifies what the conservatism costs.

### 8.4 Relaxed-LTB design against the shell (D13)

Acceptance criterion, set before the run: fine-mesh FE first buckling factor at least 1.5 and the two meshes within 2 %. Result for the relaxed optimum: static tip 25.617 mm against 25.517 mm for the idealised beam ($+0.39$ %); first buckling factor 1.6538 (coarse) and 1.6472 (fine), meshes 0.40 % apart; mode 1 lateral-torsional in the root bay. Passed. Caveats: the FE rib stations are forked supports only (no rib flexibility), the design lies on the edge of the verified LTB domain ($t_c/b_c$ = 0.37494), and other materials and load cases were not checked.

### 8.5 Optimizer against the grid (V5)

Criteria: (a) optimum strictly feasible and at most 0.5 % above the grid optimum, (b) the three seeds agree within 0.3 %, (c) no feasible design with more than 0.1 % less mass among 4000 random designs within $\pm 1$ % of each variable. The first optimizer version (population 20, one run per task, penalty $10^3$) **failed** check (b): about 4 of 12 runs ended in a worse basin, and increasing the population did not remove it. The revised version (three restarts per seed, penalty $10^4$; section 6.2) passed all three checks. The optima are 2.73, 2.37 and 2.08 % lighter than the grid optima for Al 2024-T3, Al 7075-T6 and Ti-6Al-4V, as expected from a continuous search over a coarse grid.

## 9. Results

### 9.1 Optimum designs

The summary table in section 1 gives the optimum masses, tip deflections and margins. The Al 2024-T3 optimum is web 0.5 mm, cap width 18.511 mm, root and tip cap thickness 1.0 mm, spar at 20 % chord, $N = 2$. All three optima sit at the minimum gauges and at the 20 % chord bound. The rib count has an interior minimum. For Al 2024-T3:

| Interior ribs $N$ | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| Optimum mass [g] | 251.083 | 219.326 | 204.640 | 207.248 |

More ribs shorten the unbraced length and relax the buckling constraints, but each rib adds mass; the balance is at $N = 2$.

![Constraint margins at the optimum](../figures/fig_margins_at_optimum.png)

*Margins at the three optima (capacity over requirement; 1.0 is exactly at the limit). Lateral-torsional buckling sits at 1.001 for all three; the other constraints have clear margins.*

![Optimum mass against rib count](../figures/fig_mass_vs_N.png)

*Optimum mass against interior rib count.*

### 9.2 Mass against tip-deflection limit

The brute-force grid gives the minimum mass for each allowed tip deflection. The 50 mm limit never binds: the mass is flat from 50 mm down to the unconstrained optimum deflection (30.2, 30.8 and 19.0 mm for Al 2024-T3, Al 7075-T6 and Ti-6Al-4V). Below that the mass rises steeply (section 10.1). Below about 6 mm every front sits on design-variable bounds, so that range is bound-limited, not physical. Titanium is heavier than aluminium above about 8 mm and lighter below about 7 mm.

![Mass-deflection Pareto front](../figures/v5_pareto_mass_deflection.png)

*Grid-optimum mass against the allowed tip deflection (typical yield, minimum gauges). Grid values are about 2 to 3 % above the optimizer at the plateau.*

### 9.3 Lift-line torque

The lift acts at the quarter chord and the spar sits at 20 to 40 % chord. The resulting torque at the root is 2202.5 N mm, which is 2.78 % of the lift-only root bending moment (79,106.4 N mm). It is reported and not constrained. An open-section torsion estimate for the spar alone is unphysical, because in the real wing the skin torque box carries the torque.

### 9.4 CalculiX results

![Headline optimum, static deformed shape at limit load](../figures/fig3d_opt204_static.png)

*Headline optimum (204.6 g), CalculiX S8R shell model, static deformed shape at limit load (deformation drawn 3.9 times; tip displacement about 25.5 mm).*

![Headline optimum, first buckling mode](../figures/fig3d_opt204_mode1_zoom.png)

*Headline optimum, first buckling mode (factor 3.5627): a local mode near the root. None of the first six modes is a lateral-torsional mode.*

![Baseline spar, first buckling mode (LTB)](../figures/fig3d_baseline_mode1.png)

*Baseline spar (web 2 mm, caps 3 mm), first buckling mode (factor 5.4519), classified lateral-torsional.*

## 10. Sensitivity of the optimum

### 10.1 Constraint limits

Each row is compared only with the baseline of its own method (grid baseline 210.380 g, DE baseline 204.640 g).

| Limit changed | Method | Mass change |
|---|---|---|
| Tip deflection limit 50 mm down to 30 mm | grid | +0.57 % (flat above about 30 mm) |
| Tip deflection limit 20 / 15 / 12 / 10 mm | grid | +5.00 / +14.74 / +24.74 / +46.33 % |
| Yield basis, typical to specification minimum (Al 2024-T3, Al 7075-T6) | grid | 0.00 % (stress does not bind) |
| Minimum web 0.8 mm | DE | +9.26 % |
| Minimum caps 1.5 mm | DE | +10.31 % |
| Both | DE | +18.51 % |

The headline mass is conditional on the minimum gauges and on the LTB constraint as modelled. The 50 mm deflection limit and the yield basis do not move it.

![Sensitivity of the optimum mass to the constraint limits](../figures/fig_constraint_limits.png)

### 10.2 Crediting the beam LTB factor

The shell FE found the beam LTB factor conservative by 2.3 to 2.5 times (section 8.3). To see what the conservatism costs, the LTB margin was multiplied by a credit $K$ (section 5.5) for the Al 2024-T3 grid, typical yield:

| $K$ | 1 (verified model) | 1.5 | 2.0 | 2.3 and 2.5 |
|---|---|---|---|---|
| Grid optimum mass [g] | 210.380 ($N$ = 3) | 194.546 ($N$ = 2) | 188.024 ($N$ = 2) | 182.160 |
| Change | reference | $-7.53$ % | $-10.63$ % | $-13.41$ % |

The gain saturates: $K = 2.3$ and $K = 2.5$ give the same mass, because other constraints and the variable bounds take over. The continuous optimizer at $K = 2.3$ gives 179.136 g with $N = 1$, which is 12.46 % lighter than the headline 204.640 g. That design was checked in CalculiX (section 8.4): first buckling factor 1.647, above the required 1.5.

![Mass against LTB credit](../figures/fig_ltb_credit.png)

### 10.3 Local sensitivity

Each variable was perturbed by $+5$ % with the others fixed (steps outside the variable bounds are not evaluated). Mass elasticity is $(\Delta m/m)\,/\,(\Delta v/v)$.

| Variable | Mass elasticity (three metal optima) |
|---|---|
| Cap width $b_c$ | 0.415 to 0.426 |
| Cap thickness $t_{cr}$ and $t_{ct}$ | 0.217 to 0.247 |
| Web thickness $t_w$ | 0.162 to 0.205 |
| Spar position $x_c$ | 0.055 to 0.062 |
| One more rib | about +7 to +9 % of the mass |

The LTB margin responds to the cap width with an elasticity of 2.7 to 3.0 (a 5 % change in width changes the margin by 13.6 to 15.0 %), about 6 to 7 times the accompanying mass change (2.1 to 2.2 %), so the optimum sits on the safe side of a sharp edge: a 5 % narrower flange saves about 2 % of the mass and is infeasible. The tip cap thickness barely helps LTB ($+0.1$ % margin for $+1.2$ % mass), whereas the root cap thickness does ($+5.6$ % margin for $+5$ % thickness, which adds $+1.2$ % mass), consistent with the root region governing. The $+10$ % step on cap width could not be tested because it exceeds the 20 mm bound; the relaxed-LTB design shows higher elasticities (cap width 0.514, root cap 0.370, tip cap 0.120).

![Local mass sensitivity](../figures/fig_sensitivity_elasticity.png)

## 11. Discussion and conclusions

**Why lateral-torsional buckling governs (interpretation).** At the minimum gauges the spar carries the limit load with large stress and deflection margins (stress margin 1.94 for Al 2024-T3, deflection 1.87). Material is added only to keep the compression cap from buckling sideways between ribs, which are the only lateral restraint in the model. The lateral stiffness of the caps scales with $b_c^3$ ($I_y$ in section 5.4), so the cheapest way to buy LTB margin is a wide, thin root flange; hence cap width 18.5 mm with 1.0 mm caps. This is also why the optimum sits on a sharp feasibility edge in cap width (section 10.3). In a real wing the skin braces the compression cap continuously, so this mechanism would not govern; the result belongs to a spar braced only by ribs.

**Why ribs have an interior optimum.** A rib adds mass and shortens the unbraced length. With no ribs the spar needs far more flange (251.1 g); beyond two interior ribs the rib mass outweighs the saving (207.2 g at three).

**Why titanium is heavier.** The optimizer is stability-limited, not stress-limited (titanium's stress margin at its optimum is 3.79). Buckling depends on stiffness, and titanium's specific stiffness is no better than aluminium's (section 4), so its higher strength is unused and it brings no advantage. This explains the direction of the result; the 26 % figure itself is the computed result, not a derivation.

**What the verification says about confidence.** The beam model agrees with the shell and solid models on the same section to within 0.3 % in tip deflection and 0.9 % in flange stress. The buckling constraints are the weak link: they needed calibration, a restricted validity domain after a failed blind test, and they are conservative against the shell FE. The headline optima are therefore upper bounds with respect to LTB, and the relaxed-LTB result (179.1 g) shows how much of the mass is the price of that conservatism.

**Conclusions.**

1. For the stated load case, the minimum-mass metal spar plus ribs is 204.6 g (Al 2024-T3, $N = 2$), 206.6 g (Al 7075-T6, $N = 2$) and 257.5 g (Ti-6Al-4V, $N = 3$).
2. Lateral-torsional buckling between ribs governs all three optima; stress and deflection do not.
3. The mass does not depend on the yield basis or on the 50 mm deflection limit (flat to about 30 mm). It depends on the LTB requirement (up to $-13$ % when credited) and on the minimum gauges ($+18.5$ % when both are raised).
4. The beam buckling constraints are conservative against CalculiX shell models (LTB by 2.3 to 2.5 times, local cap by about 1.27 times); one relaxed design (179.1 g) was confirmed by a shell buckling run.
5. Two verification failures shaped the model: the cap and web formulas needed thickness knock-downs, and the LTB formula needed a validity domain after a failed blind test.

**Engineering decision (draft).** Use aluminium; do not pay for a stronger material, because strength does not govern. Spend effort on the stability model (rib restraint details, skin bracing) before adding mass. Treat 204.6 g as an upper bound for a rib-braced spar and 179.1 g as the corresponding direction, not as a design.

**Next steps.** The carbon-fibre addendum (decisions D14 to D17) once a verified, cited lamina property set is available; a model with skin bracing and rib flexibility; validation against test data.

## 12. Limitations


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

## 13. Reproduction

**Environment (as used):** Ubuntu 24.04 under WSL2, 16 cores, Python 3.12.3, NumPy 1.26.4, SciPy 1.11.4, Matplotlib 3.6.3, PyVista 0.48.4, CalculiX 2.23. The scripts read the CalculiX path from the environment variable `CCX`; the default is the author's machine, so set it for yours (`export CCX=/path/to/ccx`).

**Not in the repository** (regenerated by the scripts below): `results/*.npz` (the 16.5 MB design-space grids) and `simulation/` (solver inputs and outputs, 415 MB).

All commands are run from the project root unless stated. The tolerances and pass criteria were fixed before each run, except for V2 (section 8.1); the results files in `results/` are the committed outputs.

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

## 14. References


- Aluminum 2024-T3 data sheet, aerospacemetals.com: https://www.aerospacemetals.com/wp-content/uploads/2023/06/Aluminum-2024-T3.pdf
- Aluminum 7075 data sheet (quickparts.com copy): https://quickparts.com/wp-content/uploads/2024/05/Aluminum-7075.pdf
- Titanium Ti-6Al-4V Grade 5 annealed data sheet, aerospacemetals.com: https://www.aerospacemetals.com/wp-content/uploads/2023/07/Titanium-Ti-6Al-4V-Grade-5-Annealed.pdf
- The Aluminum Association, Aluminum Standards and Data, Table 11.1 (May 2009), specification minimums: https://www.aluminum.org/sites/default/files/2022-12/Table_11.1.pdf
- CalculiX, version 2.23 (finite element solver).
- Timoshenko, S. P. and Gere, J. M., Theory of Elastic Stability, equations 11.21 and 11.22, as reproduced in MIT OCW 2.080J Structural Mechanics (Fall 2013), Lecture 11: https://ocw.mit.edu/courses/2-080j-structural-mechanics-fall-2013/345c462fe40421ea0f795bd35d2e4af1_MIT2_080JF13_Lecture11.pdf and in Wierzbicki, Structural Mechanics, Section 10.3: https://eng.libretexts.org/Bookshelves/Mechanical_Engineering/Structural_Mechanics_(Wierzbicki)/10%3A_Buckling_of_Plates_and_Sections/10.03%3A_Effect_of_Boundary_Conditions
- Timoshenko, S. P. and Goodier, J. N., Theory of Elasticity, torsion of rectangular bars (series for the torsion constant; no page quoted).
- Derivations and calibration of the closed-form buckling formulas are described in [docs/report.md](docs/report.md).
- SCI / Access Steel, NCCI SN003b-EN-EU, Eq. 3 (C1 = 1.00, uniform moment), the form used for the lateral-torsional buckling moment: https://www.SteelConstruction.info/images/0/0f/SN003b.pdf
