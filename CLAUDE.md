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
A MATLAB library that associates 2D point data: it finds matches between sets of (X,Y) points, measures their error, and simulates bias and noise (from README.md, checked against `Functions/fcn_P2P_points*.m`). It also holds "patch" functions: objects such as barrels, cones and barricades as outlines, and checks for collisions between them and a vehicle on a straight or circular path (from `Functions/fcn_P2P_patchCheckCollisions.m`, `fcn_P2P_patchCheckStraightCollisions.m`).
- For whom: IVSG repos that need it. None of the 81 other public repos calls or lists it (RepoCensus, 2026-12-26); 205 clones that are not public were not searched.
- State: latest GitHub release `PointToPointAssociation_2026_12_26` (from `gh release list`).

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (the kit's start-up hook, installed on each computer, shows Claude the top of the handoff and the open work at session start).
- Paths on this computer (where this repo is, Claude's work folder `Project_PointToPointAssociation`, git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_PointToPointAssociation_<topic>.md`; one explanation per demo: `Documents/Documentation_P2P_DemoExplanation_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- Demo: `script_demo_P2P` installs the libraries, sets the path, then opens the demo menu. Under `matlab -batch` it skips the menu, unless `MATLABFLAG_P2P_DEMO_MENU_RESPONSES` holds answers such as `1|4|q`.
- Full test suite: `fcn_DebugTools_testRepoForRelease('_P2P_')` from the repo root, after the demo has set the path (D014; about 2 minutes, hidden). It runs each `%%` section of a test on its own, so every section makes its own variables, and it refuses any file in `Functions/` that holds the command that clears the command window. Single tests: `Functions/script_test_fcn_*.m`.
- Rebuild / batch: none (from the file list).

## Layout (only what differs from the profile's standard)
- The repo follows IVSG template release v1.10 (the line in the main demo's header).
- `Archive/`: old files, off the MATLAB path; `Archive/README_ARCHIVE.md` says what replaced each. Leave them alone.

## Single sources ("one list in one place")
- Dependencies: `dependencies.json`. The README names the same libraries for people.
- The demos in the menu: `demoList` in `script_demo_P2P.m`.
- Sample point sets: `Functions/fcn_P2P_pointsFillPointSampleSets.m`; sample patches: `Functions/fcn_P2P_patchFillSamplePatches.m`.   <!-- Other files point to the list instead of copying it (example: "what never goes to the student repo: README.md, 'What stays in this repo'"). -->

## Conventions for this repo
- Units: collision functions take meters, radians and m/s (from fcn_P2P_patchCheckCollisions.m, fcn_P2P_patchCheckStraightCollisions.m). Point sets are in meters (D005).
- Coordinates: 2D only. A positive path radius means counter-clockwise travel (from fcn_P2P_patchCheckCollisions.m). World: x east, y north; vehicle: x forward, y left (D005).
- A point data set is a cell array of N x 2 matrices, `datasets{i}(:,1)` = X, `(:,2)` = Y (from the `plot` call in fcn_P2P_pointsPlotSetsXY.m).
- A patch is a struct array with fields `id`, `color`, `primitive`, `primparams`, `aabb`, `pointsX`, `pointsY` (from fcn_P2P_patchFillSamplePatches.m).
- Vehicle struct: `df` = CG to front bumper, `dr` = CG to rear bumper, `w` = body width (from fcn_P2P_patchCheckCollisions.m).
- Demos (D016): no dashed or dotted lines, except painted lane dashes (10 ft long, 30 ft gap: D019), drawn on pavement; layouts at true scale (`axis equal`); a red arrow at what is easy to miss.
- Names (D017): the short name P2P stands for the repo in all code. `fcn_P2P_points...` for point sets, `fcn_P2P_patch...` for objects and collisions, `script_demo_P2P_...`, `MATLABFLAG_P2P_...`. The GitHub repo, its releases and the README title keep the long name.
- Optional inputs are Name=Value (D018). `FigNum=[]` means no plot (in a plot function: a new figure); `FigNum=-1` is fast mode.

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- DebugTools (`Errata_Tutorials_DebugTools`): used by the installer only; no function here calls it.
- PathClassLibrary (`PathPlanning_PathTools_PathClassLibrary`): `fcn_Path_fillOffsetPathsAboutPath`, to plot lane markers and trajectories (fcn_P2P_pointsPlotLaneMarkers.m, fcn_P2P_pointsPlotTrajectoryFromPath.m).
- GeomClassLibrary (`PathPlanning_GeomTools_GeomClassLibrary`): `fcn_geometry_findIntersectionLineSegmentWithCircle`, for the circular collision check (fcn_P2P_patchCheckCollisions.m).
- MATLAB's Mapping Toolbox: `polyxpoly` (from fcn_P2P_patchCheckStraightCollisions.m).
- MATLAB's Statistics and Machine Learning Toolbox: `knnsearch`, `mvnrnd` (from fcn_P2P_pointsPairXYdata.m, fcn_P2P_pointsAdjustPointSetStatistics.m).
- None of these repos is on the approved list in `CLAUDE.local.md`: read their installed releases in `Utilities/` instead.

## Glossary
- Mutual match: two points, one from each set, that are each other's nearest neighbor (from fcn_P2P_pointsPairXYdata.m).
- Patch: an object drawn as a closed outline of points (from fcn_P2P_patchFillSamplePatches.m).
- AABB: axis-aligned bounding box of a patch (name from fcn_P2P_patchDetermineAABB.m).
- ROI: region of interest, the area around the vehicle that is searched for points (from Archive/script_AssociatePointsIncremental.m:32-33).

## Gotchas
What running would change:
- The demo makes `Utilities/` (git-ignored) and downloads the libraries into it; the installer also refreshes its own copy in `Installer/`, which is expected and is committed.
- The menu writes `Data/answersSoFar_P2P_demo.mat` (git-ignored).
Other traps:
- A new release of a library can break this one: PathClass did (B005). After an install brings a newer release, run the tests of the functions named under Related repos.
- Up to release 2026_12_25 the functions were `fcn_Points_...`, `fcn_Patch_...` and `conditionalMin`, with optional inputs by position (D017, D018). Nothing forwards the old names; README.md, "Release notes", says how to update a caller.
