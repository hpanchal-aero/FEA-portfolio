# Project 07 Specification: CubeSat Modal Analysis

Status: scope approved 2026-11-28. Geometry dimensions that are not yet fixed (rail cross-section, end-plate thickness, side-panel cutout pattern, tie-rod size and material) are recorded in section 3 when they are chosen at the geometry stage.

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

Assumptions made by the author (not review decisions):

- A1: boundary condition. The headline results use a fixed base: the contact areas of the four rail ends on the -Z side (6.5 mm x 6.5 mm, CDS 2.2.8) are fully fixed. This is a provisional idealisation of the launch interface and is finalised once the geometry exists. A free-free solve is used for verification only.
- A2: material properties are typical values (section 6).
- A3: toolchain. Gmsh 4.15.2 through its Python API builds the geometry and mesh; CalculiX 2.23 solves; Python post-processes.

## 3. Geometry basis

The structure is built to CubeSat Design Specification Rev. 14.1 (CP-CDS-R14.1, February 2022). The model is checked against these numeric rules by script:

| Rule | Requirement | Check |
|---|---|---|
| Rail width (2.2.5) | at least 8.5 mm, edge to first protrusion | measured on the model |
| Rail edge radius (2.2.7) | at least 1 mm | measured on the model |
| Rail contact (2.2.9) | at least 75 % of rail length in contact with the deployer | measured on the model |
| Rail end contact, +/-Z (2.2.8) | 6.5 mm x 6.5 mm | measured on the model |
| Protrusion (2.2.3) | at most 6.5 mm normal to the rail plane | measured on the model |
| Mass (2.2.10, Table 1) | at most 2.00 kg for 1U | computed from the model |
| Centre of gravity (2.2.11, Table 2) | within +/-2 cm of the geometric centre on each axis | computed from the model |
| Material (2.2.12) | aluminium alloy (7075, 6061, 6082, 5005 and 5052 are listed) | by specification |

Not modelled or not checked: surface roughness (below 1.6 um), hard anodizing, and the envelope tolerances in the Appendix B drawings, whose numeric values were not available in the text of the specification.

Quantities to be fixed at the geometry stage and recorded here: rail cross-section, end-plate thickness, side-panel cutout pattern for variant C, tie-rod diameter and material.

## 4. Architectures

The rails and end plates are identical in every variant; only the side panels change.

| Variant | Side panels |
|---|---|
| A | four closed panels, 2 mm baseline |
| A (1 mm) | four closed panels, 1 mm |
| A (3 mm) | four closed panels, 3 mm |
| B | none (open frame: rails and end plates only) |
| C | four panels of 2 mm with cutouts (pattern fixed at the geometry stage) |

## 5. Mass and payload model

- The total satellite mass is the structure, the tie rods and the lumped payload mass together: 1.33 kg baseline, with 1.0 kg and 2.0 kg sensitivity cases on variant A (2 mm). The lumped mass is the total minus the structure and rod masses; a case is invalid if that difference is not positive.
- The baseline 1.33 kg is an assumption, not a CDS limit. The CDS limit for a 1U CubeSat is 2.00 kg.
- The lumped mass sits at the geometric centre and is rigidly coupled to the four tie rods at mid-height. The rods run between the two end plates.

## 6. Material

Structure: aluminium 6061-T6. Units are mm, tonne, s, N and MPa.

| Property | Value | Note |
|---|---|---|
| Young's modulus E | 68,900 MPa | Aluminum Association typical value, average of tension and compression |
| Poisson's ratio | 0.33 | the datasheet's estimate from trends in similar aluminium alloys |
| Density | 2.7e-9 tonne/mm3 (2.7 g/cm3) | typical value |

The datasheet labels its Aluminum Association data "not for design". The study compares architectures and uses no strength property. Frequencies scale with the square root of E, so a 1 % change in E shifts them by about 0.5 %. The tie-rod material is recorded with its own source at the geometry stage.

## 7. Analysis and boundary conditions

- Linear modal analysis in CalculiX (`*FREQUENCY`), first 20 modes, quadratic tetrahedra (C3D10). No preload, no damping.
- The parts of the structure are treated as one bonded body: bolts, fasteners and contact are not modelled.
- Boundary condition: assumption A1 for the headline results; free-free for verification V1.

## 8. Required outputs

- Frequency table for every variant and mass case.
- Mode-shape figures made with PyVista.
- Effective modal mass and participation factors.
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

## 10. Validation

Validation of the frequencies against test data is not claimed. Published 1U CubeSat first-mode frequencies span a wide range because designs, masses and constraints differ, so any comparison with them is a reasonableness check only. The CDS compliance check (V6) confirms conformance to the standard; it does not validate the model.

## 11. Predictions

The predictions are registered after the geometry is fixed and before the first modal run, and are scored after the study, including the misses.

## 12. Known limitations

- No bolted joints, fasteners or contact; the structure is one bonded body.
- The payload is a point mass without rotational inertia, rigidly coupled to the rods.
- The base is an idealised fixed support, not the real deployer contact.
- No printed circuit boards, solar panels or other hardware.
- Linear analysis with no damping.
- Typical, not design, material properties.
- Envelope tolerances from the CDS drawings are not checked.
- No test data are available for the frequencies.

## 13. References

- CubeSat Design Specification Rev. 14.1 (CP-CDS-R14.1), February 2022: https://www.nasa.gov/wp-content/uploads/2018/01/cubesatdesignspecificationrev14_12022-02-09.pdf
- Aluminum 6061-T6 / 6061-T651 datasheet, Aerospace Metals (Aluminum Association typical values): https://www.aerospacemetals.com/wp-content/uploads/2023/06/Aluminum-6061-T6-6061-T651.pdf
- Blevins, R. D., Formulas for Natural Frequency and Mode Shape (Euler-Bernoulli cantilever frequencies).
- Dhondt, G., CalculiX CrunchiX User's Manual (`*FREQUENCY`).
- Geuzaine, C. and Remacle, J.-F., Gmsh: a three-dimensional finite element mesh generator with built-in pre- and post-processing facilities, International Journal for Numerical Methods in Engineering 79(11), 2009.
