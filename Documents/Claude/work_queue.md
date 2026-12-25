# Work queue: PointToPointAssociation   (updated 2026-12-25)
Next IDs: Q007 · S001 · W013 · D008 · T002 · B006 · L001 · R001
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
*As of: 2026-12-25 00:30*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The demo installs every library the code needs
*Built and tested hidden. The demo now uses the current lab installer and one list of libraries, and opens a menu of five demos.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Look at the demos on screen (T001), then merge the branch `claude/2026-12-25-tests-and-libraries`.
- **Why:** The old demo left out GeometryClass, which the circular collision check needs. Three functions also stopped with the 2026 release of PathClass; the branch fixes them.
- **How:** `Documents/Documentation_PointToPointAssociation_InstallerMigration.md`: what was done, what was tested, and T001.
- **Then:** Claude prepares the notes for a second release; until Sean publishes it, other repos still get the three broken functions.
- **Next by:** Sean
- **Next:** Do T001, then merge.
- **Sean's part:** Light: one look, one merge
- **Duration:** Sean 10 min
- **Can start:** now
- **Waits on:** T001 and the merge
- **As of:** 2026-12-25 00:28
- **ID:** W005

### #2 Finding a patch's shape works
*Found on 2026-12-25 by running every test: the function cannot run at all.*
- **Status:** Now
- **Goal:** G2
- **What:** Repair `Functions/fcn_Patch_inferPrimitive.m`.
- **Why:** Line 116 uses `x` and `y`, which are never set, so every call stops with an error. The README now says that it does not work at present.
- **How:** The points of each patch are probably meant (`pointsX`, `pointsY`). Its test script fails today, so it shows when the function is right; add checks of the shape found, using a circle and a rectangle with known answers.
- **Then:** The README line is corrected.
- **Next by:** Claude
- **Next:** Write the two known-answer cases.
- **Sean's part:** Unattended: nothing until the merge
- **Duration:** Claude 30 min
- **Can start:** after the merge of W005
- **As of:** 2026-12-25 00:28
- **ID:** W011

### #3 The patch-plotting test passes
*Found on 2026-12-25 by running every test.*
- **Status:** Now
- **Goal:** G2
- **What:** Make `script_test_fcn_Patch_plotPatch.m` and `fcn_Patch_plotPatch.m` agree on the points.
- **Why:** The function returns a list of handles for the points, but the line that draws them is commented out (line 122), so the handles are all 0. The test then deletes one and stops (line 122 of the test).
- **How:** Either draw the points again, or stop returning them. The second changes the function's outputs, so callers in other repos are asked for first.
- **Then:** The test gets checks of what is plotted.
- **Next by:** Claude
- **Next:** Find in the git history when and why the line was commented out.
- **Sean's part:** Light: agrees to one of the two
- **Duration:** Claude 20 min, Sean 2 min
- **Can start:** after the merge of W005
- **As of:** 2026-12-25 00:28
- **ID:** W012

### #4 All tests run without a person and check their answers
*There are test scripts for most functions, but no runner, and few scripts check any result.*
- **Status:** Now
- **Goal:** G2
- **What:** Add a test runner and real checks; separate the tests that need mouse clicks.
- **Why:** Functions that could not run went unnoticed for years.
- **How:** `script_test_fcn_Patch_checkCollisions.m:7` adds a folder that exists only on another person's computer, and its comments label `df` and `dr` the wrong way round (lines 40-41). `script_test_fcn_Patch_construction_site.m` takes 3 to 4 minutes. Three tests wait for clicks (`script_test_fcn_Points_fillPointSetViaUserInputs.m`, `script_test_fcn_Points_fillSetViaUserInputs.m`, `script_test_fcn_Patch_insertPoints.m`). No test script exists for `fcn_Patch_plotStraightTrajectory`, `fcn_Patch_plotStraightCollisions`, `fcn_Patch_plotCircularCollisions`, `fcn_Patch_fillSquareAtPoint` or `fcn_Patch_fillPatchArrayViaUserInputs`. Both collision functions check `vehicle.df` where `dr` and `w` are meant (`fcn_Patch_checkCollisions.m:130-138`, `fcn_Patch_checkStraightCollisions.m:116-124`): a test with an empty `dr` settles it.
- **Then:** The runner is used before every release.
- **Next by:** Claude
- **Next:** Propose the runner and the order in which tests get checks.
- **Sean's part:** Light: agrees to the plan
- **Duration:** Claude 2 h, Sean 10 min
- **Can start:** after the merge of W005
- **As of:** 2026-12-25 00:28
- **ID:** W007

### #5 Every function's header describes that function
*The README is corrected (2026-12-25); the headers of several functions are not.*
- **Status:** Now
- **Goal:** G3
- **What:** Correct the headers that name or describe another function, or give the wrong data format.
- **Why:** `help` shows these headers, so a user is told the wrong thing.
- **How:** Wrong name or purpose: `fcn_Patch_fillConeAtPoint`, `fcn_Patch_fillSquareAtPoint`, `fcn_Patch_fillType3BarricadeAtPoint` (its first line also names `fcn_Patch_fillConeAtPoint`), `fcn_Patch_plotStraightTrajectory`, `fcn_Patch_plotStraightCollisions`, `fcn_Patch_plotCircularTrajectory`, `fcn_Patch_plotCircularCollisions`. Wrong data format (`.X` and `.Y` fields): `fcn_Points_plotSetsXY`, `fcn_Points_adjustPointSetStatistics`.
- **Then:** nothing more
- **Next by:** Claude
- **Next:** Correct them in one commit, comments only.
- **Sean's part:** Unattended: nothing until the merge
- **Duration:** Claude 20 min
- **Can start:** after the merge of W005
- **As of:** 2026-12-25 00:28
- **ID:** W008

### #6 The repo holds no leftover or doubled files
*Seen in the list of tracked files.*
- **Status:** Someday
- **Goal:** G3
- **What:** Decide which leftover files go.
- **Why:** Doubled files drift apart, as the two old demos already have.
- **How:** Two PowerPoint lock files in `Documents/` (now git-ignored, still tracked); two `.DS_Store` files; `script_demo_PointToPointAssociation_OLD.m` twice, with different content; `testDatasetVehicle.mat` twice, identical (root and `Data/`); `README_old.md`. Also `Data/testDataset1.mat` and `Data/twoPatches.mat`, which nothing uses.
- **Then:** Claude untracks or removes only what Sean names.
- **Next by:** Sean
- **Next:** Say which of these may go.
- **Sean's part:** Light: one decision
- **Duration:** Claude 10 min, Sean 5 min
- **Can start:** someday
- **As of:** 2026-12-25 00:28
- **ID:** W009

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- none

### Tests to run
*T-step ranges and the design file they are in.*
- **T001** How the demo menu and the five demos look on screen: `Documents/Documentation_PointToPointAssociation_InstallerMigration.md`, "Tests for the user".

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none beyond the cards W011 and W012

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

## Finished (newest first)
- 2026-12-25 W010: the straight collision test passes. The function was right in all seven examples (checked with a second method); the test's expected points in Examples 1, 4, 6 and 7 were wrong and are corrected.
- 2026-12-24 W003: Sean merged pull request 1 (9e41079) and published the first full release, `PointToPointAssociation_2026_12_24` (checked with `gh release view`). Not checked: an install from a repo that lists this library.
- 2026-12-24 W001, W002, W004, W006: four bugs fixed, each with a kept test (B001 to B004, Item notes above; commit: see git log).
- 2026-12-24 First session (bc-setup): `CLAUDE.md` filled in from the repo, findings and questions recorded. No code changed, nothing run in MATLAB.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
