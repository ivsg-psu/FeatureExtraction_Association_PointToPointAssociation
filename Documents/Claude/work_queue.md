# Work queue: PointToPointAssociation   (updated 2026-12-25)
Next IDs: Q012 · S001 · W017 · D015 · T002 · B012 · L001 · R001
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
*As of: 2026-12-25 23:35*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The last files follow the template's names and form
*Sean, 2026-12-25: "the repo isn't yet following the template form." The folders do now; some older files inside `Functions/` do not.*
- **Status:** Blocked
- **Goal:** G3
- **What:** Settle the names and form that still differ from the lab's template.
- **Why:** The repo should look like the lab's other repos.
- **How:** (1) `Functions/conditionalMin.m` has no `fcn_` prefix and no test; renaming it could break callers in other repos, so RepoCensus is asked for them first. Reading it, its case for a row and a column looks wrong too (it uses `minVect`, which is never set): a small test settles that. (2) Done on the branch `claude/2026-12-25-construction-demo`, waiting for Sean's merge (MRG6): `script_test_fcn_Patch_construction_site.m`, which tested no function of its own, became the demo `script_demo_PointToPointAssociation_constructionSite`. (3) Older functions and test scripts lack the template's sections and version lines; they are brought over when a file is being changed anyway. The lab's release check warns about the same things: `fig_num` in 21 files, old comment marks in 13, and no debug flags of this repo's own in 27 of the 30 functions.
- **Then:** nothing more
- **Next by:** RepoCensus
- **Next:** Answer REQ_PointToPointAssociation_W014 (who calls `conditionalMin`, and which repos list this library). Part (3) does not wait for it.
- **Sean's part:** Light: merges part (2), agrees to the new name
- **Duration:** Claude 1 h, Sean 5 min
- **Can start:** when RepoCensus answers
- **Waits on:** RepoCensus: REQ_PointToPointAssociation_W014
- **As of:** 2026-12-25 23:35
- **ID:** W014

### #2 Another repo installs this library without errors
*The library has a full release since 2026-12-24, but no install from another repo has been tried.*
- **Status:** Blocked
- **Goal:** G1
- **What:** See one repo that lists this library install it and run.
- **Why:** This is the test that goal G1 is reached.
- **How:** RepoCensus is asked which repos list it (in REQ_PointToPointAssociation_W014). The main demo of one of them is then run in that repo's own session.
- **Then:** G1 is done.
- **Next by:** RepoCensus
- **Next:** Name the repos that list this library.
- **Sean's part:** Unattended: nothing
- **Duration:** Claude 10 min
- **Can start:** when RepoCensus answers
- **Waits on:** RepoCensus: REQ_PointToPointAssociation_W014
- **As of:** 2026-12-25 15:50
- **ID:** W016

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q011** (B011) `fcn_Patch_checkStraightCollisions` draws its whole plot again for every object. When is it fixed? (A) *Recommended:* now, on the branch `claude/2026-12-25-construction-demo`, so that one merge (MRG6) holds both. (B) After MRG6, on a branch of its own.

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- **B011** (2026-12-25, found by Claude; waits for Q011) With a figure number, `fcn_Patch_checkStraightCollisions` draws everything once per object, on top of what is there. Repro: 8 squares and a figure number (hidden R2025b). Expected: 8 patches and 1 path line. Actual: 64 patches and 8 path lines; 4 squares give 16 and 4. Cause: the plotting code (lines 256-266) is inside the loop over the objects, which ends at line 267. The answers are right; the plot is slow, which is why the old construction-site script took minutes.

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
**W007, the runner and the order of the checks** (Claude, 2026-12-25; the plan as proposed in Q010, the results below it):
1. `fcn_DebugTools_testRepoForRelease` (DebugTools_2026_12_24) runs every test script that has a matching function, and ends with a count of the sections that passed and did not. The main demo already holds the call, switched off (`script_demo_PointToPointAssociation.m:127-136`). It has not been run here as a whole yet.
2. It stops with an error if any file in `Functions/` holds `clc`; 8 test scripts do.
3. It runs each `%%` section on its own, so a section cannot use a variable made in an earlier one. Tried the same way (`testsuite`, hidden MATLAB, 2026-12-25), 17 of the 30 quick scripts pass in full. The 13 that do not: `checkCollisions`, `checkStraightCollisions`, `fillPatchArrayViaUserInputs`, `inferPrimitive`, `plotCircularCollisions`, `plotCircularTrajectory`, `plotPatch`, `plotStraightCollisions`, `plotStraightTrajectory` (Patch); `checkInputsToFunctions`, `fillPointSampleSets`, `fillPointSetViaUserInputs`, `plotSetsXY` (Points). Two of them wait for mouse clicks; the other eleven use variables of an earlier section. All of them pass when the script is run whole.
4. Repair: each section makes its own variables; the two with clicks skip themselves in the runner too.
5. Then checks for the 11 scripts without any `assert`, those that other functions rely on first: (a) `CalcCircularTrajectoryGeometry` (the circular collision check uses it; its header also lists the outputs in another order than the code gives them), `calcPairStatistics`, `determineAABB`; (b) `adjustPointSetStatistics`, `addRadialNoise`; (c) `fillBarrelAtPoint`, `fillConeAtPoint`, `fillType3BarricadeAtPoint`, `fillSamplePatches`; (d) `fillPointSetViaUserInputs`, as far as it goes without clicks. The eleventh, `construction_site`, tests no function and goes with W014.

W007, results, 2026-12-25 23:22 (R2025b, hidden): steps 1 to 5 are done, except (d), where nothing can be checked without clicks. The release check ran whole: 294 test sections, all passing; its three warnings are in W014. The new checks found no fault in any function; one header was wrong (`fcn_Patch_CalcCircularTrajectoryGeometry`) and is corrected. `script_test_fcn_Patch_fillSamplePatches.m` was an empty file, and counted as passed. `script_test_fcn_Patch_plotPatch.m` waited for a key press 7 times, and no longer does.

**W015, design of the rectangle fit** (Claude, 2026-12-25; written and tested the same day, results below the list):
1. `primitive = 'rectangular'`, `primparams = [xCenter yCenter length width angle]`: length is the longer side, angle its direction from the X axis (rad).
2. **The corners alone cannot decide:** the four corners of any rectangle also lie exactly on a circle. So judge both fits on points spread along the patch's outline (its closed polygon), not on its corners. This needs the points in order around the patch, as the code already assumes.
3. Circle: keep today's fit to the corners, so its answers do not change. Rectangle: the smallest rectangle around the points (one side lies along a side of their convex hull), then refine it for noisy points.
4. Keep the fit with the smaller RMS distance to the outline, divided by the shape's size. If that is above a limit, the patch stays irregular. A limit near 10% is a first guess: by hand calculation it keeps an octagon as a circle and makes a triangle irregular.
5. **This changes some answers:** a patch that is called circular today may become rectangular or irregular, the two sample patches included. Tell Sean which ones.
6. Known-answer tests: a 6 x 2 rectangle at 0, 30, 90 and 120 degrees; the 4 m square; a barricade's board; the 8-point circle; a triangle and an L (irregular); a rectangle with noise; points in clockwise order. The test's thin 20 x 1 patch, irregular today, becomes a rectangle.

W015, measured 2026-12-25 (R2025b). An error is the RMS distance to the outline divided by the square root of the patch's area; the limit is 0.10. One change from the design: the circle is judged with the radius that suits the outline best, because with the radius through the corners a hexagon came out as a rectangle. "Before" is the function in the second release.

| Shape | Circle error | Rectangle error | Before | Now |
|---|---|---|---|---|
| Sample patch 1, "vaguely round" | 0.049 | 0.059 | circle | circle |
| Sample patch 2, "vaguely rectangular" | 0.243 | 0.045 | circle | rectangle |
| Barrel | 0.014 | 0.050 | circle | circle |
| Cone (its square base), square | 0.063 | 0.000 | circle | rectangle |
| Pentagon, hexagon, octagon | 0.037, 0.025, 0.014 | 0.060, 0.055, 0.050 | circle | circle |
| Triangle, equal sides | 0.135 | 0.121 | circle | irregular |
| L, arms 1 of 4 and 2 of 4 wide | 0.212, 0.156 | 0.167, 0.113 | circle | irregular |
| L, arms 3 of 4 wide | 0.084 | 0.048 | circle | rectangle |
| Half circle, closed | 0.242 | 0.056 | circle | rectangle |
| Ellipse 1.5:1 and 2.5:1 | 0.081, 0.181 | 0.049, 0.046 | circle | rectangle |
| Wedge 20 x 1 | not tried | 0.041 | irregular | rectangle, 24.4 x 0.6 |

No limit separates the wedge, ellipse and half circle from sample patch 2: their errors are about the same.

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
- 2026-12-25 W007: all tests run in the lab's release check, 294 test sections, all passing; nine tests that checked nothing now check answers. Sean merged MRG5 (ea0ea79). Still unchecked: the two functions that need mouse clicks.
- 2026-12-25 W015: `fcn_Patch_inferPrimitive` recognizes rectangles; Sean merged MRG4 (b2791cc). It goes into the next release.
- 2026-12-25 W013: Sean merged MRG3 (3e62eff) and published the second full release, `PointToPointAssociation_2026_12_25` (checked with `gh release view`: full, Latest, on 3e62eff).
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
