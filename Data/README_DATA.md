# README_DATA.md
Last update: 2026-12-25 by S. Brennan (drafted with Claude)

IVSG template: README_DATA v1.0 (2026-11-29)

## Description

Small sets of (X,Y) points, in meters, used by this repo's demos and tests. The files came from the `Functions/` folder on 2026-12-25. Who made them, and how, is not recorded.

| File | What it holds | Used by |
|---|---|---|
| `testDatasetVehicle.mat` | `xyData`, a cell array of three sets: 56 points of a map, 56 points as a vehicle sees them, and 51 places along the vehicle's drive | `script_demo_PointToPointAssociation_pairPoints`, `script_demo_PointToPointAssociation_followPath`, `script_AssociatePointsIncremental`, `script_test_fcn_Points_pairXYdata` |
| `testDataset1.mat` | not described yet | nothing at present (one commented-out line in `script_test_fcn_Points_pairXYdata`) |
| `twoPatches.mat` | not described yet | nothing at present (one commented-out line in an old demo) |

`answersSoFar_PointToPointAssociation_demo.mat` appears here once the demo menu has been used. It remembers which demos were shown, and is not part of the repo.

## Getting started

Run `script_demo_PointToPointAssociation` first: it puts this folder on the MATLAB path. Then `load testDatasetVehicle.mat` works from any folder.
