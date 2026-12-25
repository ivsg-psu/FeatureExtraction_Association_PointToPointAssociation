# Design: moving the demo to the current lab installer and template

**Status:** BUILT, 2026-12-25, by Claude (work item W005, decisions D006 and D007). Waiting for Sean's look at the demos (T001) and the merge.

## Review now

- T001, below: how the demo menu and the demos look on screen.

## 1. What it is for

The demo had its own installer from 2023. It fetched DebugTools and PathClass at fixed 2023 versions, and left out GeometryClass, which the circular collision check needs. The current installer reads one list, `dependencies.json`, and fetches the latest release of each library.

## 2. What was done

| Part | Files |
|---|---|
| The template's settings and bootstrap v1.8 in the main demo, and the installer, both copied word for word | `script_demo_PointToPointAssociation.m`, `Installer/` |
| One list of libraries: GeometryClass and PathClass. DebugTools is off the list, since only the installer uses it | `dependencies.json` |
| A demo menu, and the demo's old examples as five panel demos, each with an explanation file and a picture | `DemoScripts/`, `Documents/Documentation_PointToPointAssociation_DemoExplanation_*.md`, `Images/` |
| The template's three demo helpers with their tests, renamed for this repo | `Functions/fcn_PointToPointAssociation_demoPanels.m`, `_demoMenu.m`, `_demoIcon.m` |
| The test data in its own folder | `Data/`, from `Functions/` |
| README: install steps, folders, libraries, demos, patch functions, making a release, release notes, and the wrong formats and examples of W008 | `README.md` |

Not in the menu: making points with mouse clicks, which cannot be shown as panels. It stays in `script_test_fcn_Points_fillPointSetViaUserInputs`.

## 3. What the real libraries showed

- **The circular collision answers are right.** The real GeometryClass and Claude's earlier stand-in give the same answers in 200 random cases, 20 of them hits (largest difference 2e-15).
- **PathClass had changed.** Three functions stopped with an error with its 2026 release, and are fixed (B005): `fcn_Points_plotLaneMarkers`, `fcn_Points_plotTrajectoryFromPath`, and the `traversals` check of `fcn_Points_checkInputsToFunctions`. In release `PointToPointAssociation_2026_12_24` they are still broken for anyone with the 2026 PathClass.

## 4. How it was tested (hidden, MATLAB R2025b)

- A clean first run of the main demo installed DebugTools_2026_12_24, GeometryClass_v2026_06_01 and PathClass_v2026_06_01; a second run reused them, with the menu answered in advance (demos 1 and 4, then close).
- Every demo played to its end and printed nothing; every step of every panel was also drawn from scratch.
- 25 test scripts were run, and 22 passed. The other three: `script_test_fcn_Patch_insertPoints` needs mouse clicks; `script_test_fcn_Patch_inferPrimitive` (W011) and `script_test_fcn_Patch_plotPatch` (W012) fail for reasons older than this work. Two more were not run, since they wait for clicks.
- The bootstrap is identical to the template's. All 35 links in the README and the explanation files open a file.

## Plan

(none: what is left is in the work queue)

## Tests for the user

**T001.** Do the menu and the demos look right, and is their pace comfortable? Code has checked that they run; only a person can judge the look.
```
close all; clear functions; clc
cd('C:\Users\snb10\Desktop\GitHubRepos\IVSG\FeatureExtraction\Association\PointToPointAssociation')
script_demo_PointToPointAssociation
```
- Press Enter in the menu to go through the five demos, closing each one when it ends.
- In demo 5, is the drive easy to follow at its normal speed?
- Expected: (A) all clear and readable. (B) Something is hard to read or too fast: say which demo and panel.

## Open questions

### Question list

(none)

## Change log

- 2026-12-25 12:06 AM, Claude: first draft, from a read-only survey of the repo and the Templates repo.
- 2026-12-25, about 12:07 AM, Sean: Q005 answered (B), both parts; Q006 answered (A), the download is approved (D007).
- 2026-12-25 12:28 AM, Claude: built and tested; this file rewritten to match. The planned hidden-run skip for the mouse-click example was not needed, since that example left the demo.

## Sources

- Templates repo (`ivsg-psu/Errata_MATLAB_Templates`), template release v1.10: `README.md`, `script_demo_Templates.m`, `Documents/Documentation_Templates_DemoScripts.md`.
