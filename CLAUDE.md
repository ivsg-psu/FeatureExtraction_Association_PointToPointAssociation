# PointToPointAssociation   (project code PT2PT)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-24. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): reviews and merges into main (in branch mode Claude makes its own claude/ branches, KIT-D053; in owner-commits mode the owner makes them), approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker: 👯 PointToPointAssociation**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role: 👯 PointToPointAssociation·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)", "Edit(/<path>)" and "Bash(*<distinctive part of the name>*)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). Never "//C:/...": with the colon it matches nothing (sandbox test 2026-12-07). The Read rule stops Claude's file tools and cat; only the Bash rule stops Windows type and Get-Content; the rule in the global CLAUDE.md covers everything else (scripts, MATLAB, wildcard names). Delete this section only if the repo has no such files. -->
- (none: Sean Brennan, 2026-12-24)

## Git
- GitHub: ivsg-psu/FeatureExtraction_Association_PointToPointAssociation
- **Git mode: branch mode**   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json. To switch modes, the repo owner runs the kit's update_repo_kit.ps1 -GitMode branch (or owner): it changes this line and the settings together, keeping the repo's own rules. Details: skill git-workflow. -->
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) No `LargeData/` folder yet.

## Purpose
A MATLAB library that associates 2D point data: it finds matches between sets of (X,Y) points, measures their error, and simulates bias and noise (from README.md, checked against `Functions/fcn_Points_*.m`). It also holds "patch" functions the README barely mentions: objects such as barrels, cones and barricades as outlines, and checks for collisions between them and a vehicle on a straight or circular path (from `Functions/fcn_Patch_checkCollisions.m:2-5`, `fcn_Patch_checkStraightCollisions.m:2-5`).
- For whom: IVSG repos that list it as a dependency (from the Kit's setup message, quoting RepoCensus; which repos: waiting on Sean).
- State: last code work in 2023; no GitHub release (from `gh release list`, 2026-12-24). The circular collision plot looks broken (W001).

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (the kit's start-up hook, installed on each computer, shows Claude the top of the handoff and the open work at session start).
- Paths on this computer (where this repo is, Claude's work folder `Project_PointToPointAssociation`, git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_PointToPointAssociation_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
None of these was run during setup.
- Demo: `script_demo_PointToPointAssociation`, with the repo root as the current folder, since it installs into `pwd` (from script_demo_PointToPointAssociation.m:616, :777). It is interactive: it waits for typed input and mouse clicks (:179, :204), so it cannot run hidden as it is.
- Full test suite: none; there is no test runner (from the file list). Single tests: `Functions/script_test_fcn_*.m`, after the demo has set the path. Only `script_test_fcn_Patch_checkStraightCollisions.m` has active `assert` checks (from a search of the tests).
- Rebuild / batch: none (from the file list).

## Layout (only what differs from the profile's standard)
- `Functions/`: functions and tests together, plus `testDataset1.mat`, `testDatasetVehicle.mat`, `twoPatches.mat`; there is no `Data/` folder (from the file list).
- Repo root: a second, identical `testDatasetVehicle.mat` (same git hash), and `README_old.md` (from `git ls-files -s`).
- `script_demo_PointToPointAssociation_OLD.m`: two copies, root and `Functions/`, that differ from each other; the current demo is the one without `_OLD` (from `git ls-files -s`).
- `Utilities/`: made by the demo, git-ignored (from .gitignore:35, script_demo_PointToPointAssociation.m:780).

## Single sources ("one list in one place")
- Dependencies: two lists that disagree today. `script_demo_PointToPointAssociation.m:38-46` is what gets installed (DebugTools and PathClass, 2023 versions); `dependencies.json` also names GeometryClass and was added by RepoCensus (from commit 6f23288). See W005.
- Sample point sets: `Functions/fcn_Points_fillPointSampleSets.m:95-262`; sample patches: `Functions/fcn_Patch_fillSamplePatches.m:94-110`.   <!-- Other files point to the list instead of copying it (example: "what never goes to the student repo: README.md, 'What stays in this repo'"). -->

## Conventions for this repo
- Units: collision functions take meters, radians and m/s (from fcn_Patch_checkCollisions.m:19-26, fcn_Patch_checkStraightCollisions.m:18-24). Point sets: axis labels say `[m]` (from fcn_Points_plotSetsXY.m:121-122), but the pairing functions state no unit: UNCONFIRMED.
- Coordinates: 2D only. A positive path radius means counter-clockwise travel (from fcn_Patch_checkCollisions.m:10-11). World axes (east/north?) and vehicle body axes: UNCONFIRMED.
- A point data set is a cell array of N x 2 matrices, `datasets{i}(:,1)` = X, `(:,2)` = Y (from fcn_Points_plotSetsXY.m:110). The README and some headers say `datasets{i}.X`, which is wrong (W008).
- A patch is a struct array with fields `id`, `color`, `primitive`, `primparams`, `aabb`, `pointsX`, `pointsY` (from fcn_Patch_fillSamplePatches.m:94).
- Vehicle struct: `df` = CG to front bumper, `dr` = CG to rear bumper, `w` = body width (from fcn_Patch_checkCollisions.m:23-26).
- Prefixes: `fcn_Points_` for point sets, `fcn_Patch_` for objects and collisions (from the file list).

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- DebugTools (`Errata_Tutorials_DebugTools`): used by the demo to add folders to the path (from script_demo_PointToPointAssociation.m:616).
- PathClassLibrary (`PathPlanning_PathTools_PathClassLibrary`): used to plot lane markers and trajectories (from fcn_Points_plotLaneMarkers.m:74-78, fcn_Points_plotTrajectoryFromPath.m:74-78).
- GeomClassLibrary (`PathPlanning_GeomTools_GeomClassLibrary`): used by the circular collision check (from fcn_Patch_checkCollisions.m:62-64). The demo does not install it (W005).
- MATLAB's Statistics and Machine Learning Toolbox: `knnsearch`, `rangesearch`, `mvnrnd` (from fcn_Points_pairXYdata.m:83, script_AssociatePointsIncremental.m:78, fcn_Points_adjustPointSetStatistics.m:111).
- None of these repos is on the approved list in `CLAUDE.local.md`, so none was read.

## Glossary
- Mutual match: two points, one from each set, that are each other's nearest neighbor (from fcn_Points_pairXYdata.m:4-8).
- Patch: an object drawn as a closed outline of points (from fcn_Patch_fillSamplePatches.m:96-102).
- AABB: axis-aligned bounding box of a patch (name from fcn_Patch_determineAABB.m).
- ROI: region of interest, the area around the vehicle that is searched for points (from script_AssociatePointsIncremental.m:32-33).

## Gotchas
What running would change:
- The demo makes `Utilities/` and downloads two zip files into the repo root, deleting each after a good install; a failed install leaves its zip there (from script_demo_PointToPointAssociation.m:784, :833-834, :917).
- The demo's cleanup function deletes the whole `Utilities/` folder; it is switched off by `if 1==0` (from script_demo_PointToPointAssociation.m:49-53, :582).
- The demo ends by calling `script_AssociatePointsIncremental`, which runs `clear all` and `close all`: every variable and figure is lost (from script_demo_PointToPointAssociation.m:541, script_AssociatePointsIncremental.m:3-4).
- No function or test was found that saves over a tracked file (from a search for save, write and delete calls).

Other traps:
- `fcn_Patch_checkCollisions` takes `(fig_num, t_f)`, `fcn_Patch_checkStraightCollisions` takes `(t_f, fig_num)`: opposite orders (W002).
- With exactly 4 inputs, both collision functions stop and wait for typed input (from fcn_Patch_checkCollisions.m:146, fcn_Patch_checkStraightCollisions.m:132).
