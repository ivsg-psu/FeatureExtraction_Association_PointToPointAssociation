# Work queue: PointToPointAssociation   (updated 2026-12-25)
Next IDs: Q010 · S001 · W016 · D013 · T002 · B011 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Confirmed by Sean, 2026-12-24 (D002).*
- **G1 Another IVSG repo can list this library as a dependency and install it without errors.** Done when: a full GitHub release exists and an installer in another repo fetches it.
- **G2 Every function in the library runs and gives checked results.** Done when: one test runner runs all tests without a person, and each test checks its answers.
- **G3 A new user can follow the README and get what it promises.** Done when: the README's install steps, formats and examples agree with the code.

## Names
*Names a cold reader (who knows the user's projects but not this session) would not know.*
- **Patch**: an object (barrel, cone, barricade) stored as a closed outline of points.
- **Circular / straight collision check**: `fcn_Patch_checkCollisions` / `fcn_Patch_checkStraightCollisions`, which test whether a vehicle on a circular or straight path hits a patch.
- **RepoCensus**: the IVSG repo that surveys the other repos; it added `dependencies.json` here.
- **GeometryClass**: the library `PathPlanning_GeomTools_GeomClassLibrary`.

## Priorities
*As of: 2026-12-25 15:26*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 A second release carries the repairs to other repos
*MRG2 is merged (80310cb). The notes are in the README, the leftover files are in `Archive/`, and one small option is added. A last merge, then the release.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Merge the branch `claude/2026-12-25-release-notes`, then publish the full release `PointToPointAssociation_2026_12_25`.
- **Why:** Installers fetch the latest release, not `main`. The first release has three functions that stop with the 2026 PathClass.
- **How:** The merge message (MRG3) and the release notes are in the work folder, `commits\PointToPointAssociation\`. Never a pre-release: installers skip those.
- **Then:** An install from a repo that lists this library is tried; that has never been checked.
- **Next by:** Sean
- **Next:** Merge, then publish.
- **Sean's part:** Light: one merge, one release
- **Duration:** Sean 10 min
- **Can start:** now
- **Waits on:** Sean's merge
- **As of:** 2026-12-25 15:26
- **ID:** W013

### #2 A rectangular patch is recognized as a rectangle
*Sean, 2026-12-25: write the rectangle fit (Q007 B, D010). Today a square is called a circle, and a long rectangle irregular.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Write the rectangle part of `Functions/fcn_Patch_inferPrimitive.m`.
- **Why:** Its header has promised rectangles since 2022, and barricades are rectangles.
- **How:** Fit a circle and a rectangle, and keep the better one; if neither fits, the patch stays irregular. C. Beal's notes for the fit are in the file. Tests first, with shapes whose answers are known, turned at several angles.
- **Then:** The header and the README line are corrected.
- **Next by:** Sean
- **Next:** Answer Q009 (which numbers describe a rectangle).
- **Sean's part:** Light: one answer
- **Duration:** Claude 1 h, Sean 2 min
- **Can start:** when Q009 is answered, after the merge of W013
- **Waits on:** Q009
- **As of:** 2026-12-25 15:26
- **ID:** W015

### #3 The last files follow the template's names and form
*Sean, 2026-12-25: "the repo isn't yet following the template form." The folders do now; some older files inside `Functions/` do not.*
- **Status:** Now
- **Goal:** G3
- **What:** Settle the names and form that still differ from the lab's template.
- **Why:** The repo should look like the lab's other repos.
- **How:** (1) `Functions/conditionalMin.m` has no `fcn_` prefix and no test; renaming it could break callers in other repos, so RepoCensus is asked for them first. Reading it, its case for a row and a column looks wrong too (it uses `minVect`, which is never set): a small test settles that. (2) `script_test_fcn_Patch_construction_site.m` tests no function of its own; it is a study, and could become a demo. (3) Older functions and test scripts lack the template's sections and version lines; they are brought over when a file is being changed anyway.
- **Then:** nothing more
- **Next by:** Claude
- **Next:** Send RepoCensus the request about `conditionalMin`.
- **Sean's part:** Light: agrees to the new name
- **Duration:** Claude 1 h, Sean 5 min
- **Can start:** after the merge of W013
- **As of:** 2026-12-25 15:26
- **ID:** W014

### #4 All tests run without a person and check their answers
*Every `fcn_` function has a test script. There is no runner in the repo yet, and many older scripts only run the function without checking its answer.*
- **Status:** Now
- **Goal:** G2
- **What:** Add a test runner, and real checks to the older scripts.
- **Why:** Functions that could not run went unnoticed for years.
- **How:** A runner exists in Claude's work folder only (`scratch\claudeRun_suite.m`). `script_test_fcn_Patch_checkCollisions.m:7` adds a folder that exists only on another person's computer, and its comments label `df` and `dr` the wrong way round (lines 40-41, and the same in `script_test_fcn_Patch_checkStraightCollisions.m`). `script_test_fcn_Patch_construction_site.m` takes about 5 minutes. Two tests need mouse clicks and skip themselves under `matlab -batch`.
- **Then:** The runner is used before every release.
- **Next by:** Claude
- **Next:** Propose the runner and the order in which tests get checks.
- **Sean's part:** Light: agrees to the plan
- **Duration:** Claude 2 h, Sean 10 min
- **Can start:** after the merge of W013
- **As of:** 2026-12-25 15:26
- **ID:** W007

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q009** Which numbers should describe a rectangle found by `fcn_Patch_inferPrimitive` in PointToPointAssociation (its `primparams`)? A circle has [xCenter yCenter radius]. (A) Five numbers: xCenter, yCenter, length, width, angle; length is the longer side, and the angle (rad) is that side's direction from the X axis. (B) The four corners, as eight numbers. (C) Something else: Sean says what.

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
Closed bugs, all reproduced in hidden MATLAB (R2025b) before the fix and passing after it, 2026-12-24:
- **B001** (from W001) No call to `fcn_Patch_plotCircularTrajectory` could run. Cause: its first word was `xfunction`. Fix: that word. Guard: `script_test_fcn_Patch_plotCircularTrajectory.m` (new).
- **B002** (from W002) The circular collision test plotted 1 s in figure 2 instead of 2 s in figure 1. Cause: the test swapped the last two inputs; the function agrees with its own header, so it was not changed and no caller is affected. Fix: the test's calls. Guard: case B002 in `script_test_fcn_Patch_checkCollisions.m`. First run with a stand-in for the GeometryClass function; on 2026-12-25 the real one gave the same answers in 200 random cases.
- **B003** (from W004) `fcn_Points_pairXYdata` stopped with an index error when set B had more points than set A. Cause: the list of matches was as long as the larger set. Fix: one flag per point in A. Guard: case B003 in `script_test_fcn_Points_pairXYdata.m`.
- **B004** (from W006) `fcn_Points_plotSetsXY(datasets,[])` stopped with an error. Cause: no figure number was set. Fix: an empty number opens a new figure, the same as leaving it out. Guard: case B004 in `script_test_fcn_Points_plotSetsXY.m`.
- **B005** (2026-12-25, from W005) `fcn_Points_plotLaneMarkers`, `fcn_Points_plotTrajectoryFromPath` and the `traversals` check of `fcn_Points_checkInputsToFunctions` stopped with the 2026 release of PathClass. Cause: one PathClass function had new inputs, another was gone. Fix: the first two call `fcn_Path_fillOffsetPathsAboutPath`; the third calls itself. Guard: a new test script for each.
- **B006** (2026-12-25) `fcn_Patch_plotStraightCollisions` stopped when its flags were a column, as its header asks. Cause: it read them as a row. Fix: a plain index. Guard: case B006 in its new test script.
- **B007** (2026-12-25) `fcn_Patch_plotCircularCollisions` drew only the first collision when the objects were a column. Cause: it counted columns, not objects. Fix: `numel`. Guard: case B007 in its new test script.
- **B008** (2026-12-25, W011) No call to `fcn_Patch_inferPrimitive` could run. Cause: an unfinished rectangle fit of 2022-02-18 used variables that were never set. Fix: they are set, the unfinished part is out, and a patch that is not round stays irregular. Guard: case B008 in its test script.
- **B009** (2026-12-25, W012) The points' handles from `fcn_Patch_plotPatch` were all 0. Cause: the line that draws the points was commented out on 2022-03-18 (c7a643e). Fix: the points are made hidden when their handles are asked for. Guard: case B009 in its test script.
- **B010** (2026-12-25) The two collision checks looked at `df` when checking `dr` and `w` for being empty. Fix: the right fields. Guard: case B010 in both test scripts (in `checkCollisions` a later check already caught it, so that case passed before the fix too).

## Finished (newest first)
- 2026-12-25 W009: seven leftover files moved to `Archive/`, one test renamed after its function, four system files no longer tracked (two `.DS_Store`, two PowerPoint lock files). `Data/testDataset1.mat` and `Data/twoPatches.mat` stay.
- 2026-12-25 `fcn_Patch_plotPatch` has an optional fourth input, `flag_show_points` (Q008, D011).
- 2026-12-25 W005: Sean looked at the demos (T001: "All clear and readable") and merged MRG2 (80310cb).
- 2026-12-25 W008: README formats and examples, and the headers of nine functions, corrected.
- 2026-12-25 W011, W012: `fcn_Patch_inferPrimitive` and `fcn_Patch_plotPatch` repaired, and test scripts written for the five functions that had none (B006 to B010, Item notes above; 250b70b).
- 2026-12-25 W010: the straight collision test passes. The function was right in all seven examples (checked with a second method); the test's expected points in Examples 1, 4, 6 and 7 were wrong and are corrected.
- 2026-12-24 W003: Sean merged pull request 1 (9e41079) and published the first full release, `PointToPointAssociation_2026_12_24` (checked with `gh release view`). Not checked: an install from a repo that lists this library.
- 2026-12-24 W001, W002, W004, W006: four bugs fixed, each with a kept test (B001 to B004, Item notes above; commit: see git log).
- 2026-12-24 First session (bc-setup): `CLAUDE.md` filled in from the repo, findings and questions recorded. No code changed, nothing run in MATLAB.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
