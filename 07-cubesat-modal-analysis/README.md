# 07 - CubeSat Modal Analysis

**Status:** in progress. The specification is approved. No simulation has been run and no results are reported yet.

## Research question

How does the structural architecture of a 1U CubeSat influence its natural frequencies and mode shapes?

## Scope

- **Geometry:** a 1U CubeSat structure built to the CubeSat Design Specification Rev. 14.1 (document CP-CDS-R14.1, February 2022). Its numeric rules will be checked against the model by script.
- **Architectures:** the rails and end plates are identical in every variant. A is a closed box with four side panels (2 mm baseline). B is an open frame (rails and end plates only). C is the box with cutouts in the side panels. A panel thickness sweep of 1, 2 and 3 mm is run on the box.
- **Payload:** a lumped mass at the centre, held by four tie rods between the two end plates. The baseline total mass is 1.33 kg, with 1.0 kg and 2.0 kg sensitivity cases. The baseline is an assumption; the CDS gives a typical maximum of 2.00 kg for a 1U CubeSat.
- **Material:** aluminium 6061-T6 (properties and source to be given in `docs/specification.md`).
- **Analysis:** linear modal analysis in CalculiX (`*FREQUENCY`), first 20 modes, quadratic tetrahedra. Base constraint: fixed base for the headline results (a provisional idealisation of the launch interface), free-free for verification only.

## Verification and validation

Verification plan: free-free rigid-body modes; closed-form cantilever rail frequency; mesh convergence of modes 1 to 6; model mass against geometry volume times density; tie-rod payload mode against a one-mass-on-a-spring estimate; automated check of the geometry against the CDS rules.

Validation of the frequencies against test data is not claimed. Published 1U CubeSat first-mode frequencies span a wide range because designs, masses and constraints differ, so they are used only as a reasonableness comparison.

## Toolchain

Gmsh Python API (geometry and mesh), CalculiX 2.23, Python (NumPy, SciPy, Pandas, Matplotlib, PyVista) and Git. Scripts are run with the system interpreter, `/usr/bin/python3`, and the CalculiX binary is selected through the `CCX` environment variable.

## Repository layout

- `docs/`: specification and report
- `geometry/`: geometry scripts and exported CAD
- `mesh/`: mesh generation outputs
- `simulation/`: solver runs (not tracked)
- `scripts/`: automation and post-processing
- `results/`: extracted results
- `figures/`: figures for the report
