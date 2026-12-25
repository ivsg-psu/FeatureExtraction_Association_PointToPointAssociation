# Work queue: PointToPointAssociation   (updated 2026-12-24)
Next IDs: Q004 · S001 · W011 · D005 · T001 · B005 · L001 · R001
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
*As of: 2026-12-24 23:10*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The library has a GitHub release, so other repos can install it
*There is no release yet. Sean chose to release after the two circular-collision fixes. Both are done and tested on the branch, with two further fixes.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Merge the branch `claude/2026-12-24-kit-add`, then publish a first full release.
- **Why:** IVSG installers ask GitHub for the latest release, so the installer of any repo that lists this library stops (reported by RepoCensus; the installer itself was not read here).
- **How:** The merge message and the release notes are drafted in the work folder, `commits\PointToPointAssociation\`. Never a pre-release: installers skip those.
- **Then:** Sean or RepoCensus tries the install from a repo that lists this library.
- **Next by:** Sean
- **Next:** Merge the branch, then publish the release with the notes.
- **Sean's part:** Light: one merge, one release
- **Duration:** Sean 10 min
- **Can start:** now
- **Waits on:** Sean's merge
- **As of:** 2026-12-24 23:10
- **ID:** W003

### #2 The demo installs every library the code needs
*The demo, `dependencies.json` and the README list different libraries.*
- **Status:** Now
- **Goal:** G1
- **What:** Bring the demo's install list, `dependencies.json` and the README's list into agreement.
- **Why:** The circular collision check needs GeometryClass (`fcn_Patch_checkCollisions.m:62`), which only `dependencies.json` names. After a fresh install by the demo, `script_test_fcn_Patch_checkCollisions` would lack it.
- **How:** Compare `script_demo_PointToPointAssociation.m:38-46`, `dependencies.json` and README lines 133-139. Add the MATLAB toolboxes: Statistics and Machine Learning (`knnsearch`, `mvnrnd`), and Mapping (`polyxpoly`, `fcn_Patch_checkStraightCollisions.m:177`). Check that the two 2023 download links still work. Then rerun the circular collision test with the real GeometryClass function: on 2026-12-24 it ran with a stand-in written by Claude.
- **Then:** Moving to the current lab installer would replace this list (skill repo-migration), if Sean wants that.
- **Next by:** Claude
- **Next:** Propose the one list.
- **Sean's part:** Light: agrees to the list and to the download
- **Duration:** Claude 30 min, Sean 5 min
- **Can start:** now
- **As of:** 2026-12-24 23:10
- **ID:** W005

### #3 The straight collision test passes
*Its first check fails. Found on 2026-12-24 while testing the other fixes; the test and the code it runs have not changed since 2022.*
- **Status:** Now
- **Goal:** G2
- **What:** Correct the expected answer in Example 1 of `script_test_fcn_Patch_checkStraightCollisions.m`, then see whether the later examples pass.
- **Why:** The script stops at its first check (line 68), so none of its six later checks has been seen to pass.
- **How:** Example 1 moves the barrel 8 m further away (line 39) but expects the same collision point as Example 2, where it is not moved (line 121). So the expected value looks wrong, not the function. Work out the right point by hand first, then compare.
- **Then:** The same for any later example that fails.
- **Next by:** Claude
- **Next:** Work out the collision point of Example 1 by hand.
- **Sean's part:** Unattended: nothing until the merge
- **Duration:** Claude 20 min
- **Can start:** now
- **As of:** 2026-12-24 23:10
- **ID:** W010

### #4 All tests run without a person and check their answers
*There are test scripts for most functions, but no runner, and few scripts check any result.*
- **Status:** Now
- **Goal:** G2
- **What:** Add a test runner and real checks; separate the tests that need mouse clicks.
- **Why:** A function that could not run went unnoticed from 2023 to 2026.
- **How:** `script_test_fcn_Patch_checkCollisions.m:7` adds a folder that exists only on another person's computer, and its comments label `df` and `dr` the wrong way round (lines 40-41). `script_test_fcn_Patch_construction_site.m` takes almost 3 minutes. Two tests wait for clicks (`script_test_fcn_Points_fillPointSetViaUserInputs.m`, `script_test_fcn_Points_fillSetViaUserInputs.m`). No test script exists for `fcn_Patch_plotStraightTrajectory`, `fcn_Patch_plotStraightCollisions`, `fcn_Patch_plotCircularCollisions`, `fcn_Patch_fillSquareAtPoint`, `fcn_Patch_fillPatchArrayViaUserInputs`, `fcn_Points_checkInputsToFunctions`, `fcn_Points_plotLaneMarkers` or `fcn_Points_plotTrajectoryFromPath`. Both collision functions check `vehicle.df` where `dr` and `w` are meant (`fcn_Patch_checkCollisions.m:130-138`, `fcn_Patch_checkStraightCollisions.m:116-124`): a test with an empty `dr` settles it.
- **Then:** The runner is used before every release.
- **Next by:** Claude
- **Next:** Propose the runner and the order in which tests get checks.
- **Sean's part:** Light: agrees to the plan
- **Duration:** Claude 2 h, Sean 10 min
- **Can start:** now
- **As of:** 2026-12-24 23:10
- **ID:** W007

### #5 The README's formats and examples agree with the code
*README compared with the code by reading; four places differ.*
- **Status:** Now
- **Goal:** G3
- **What:** Correct the wrong README lines, and the same mistakes in the function headers, the demo and one test.
- **Why:** A user who follows them writes calls that fail or misses points in a plot.
- **How:** (1) README line 535 gives `fcn_Points_addRadialNoise(datasets,bias,R)`; the code is `(datasets,R,(flag_noise_type),(fig_num))`. (2) README lines 177-181, 464-470 and 539-545 say data sets have `.X` and `.Y` fields; the code uses N x 2 matrices. (3) README lines 821 and 861, demo line 455 and `script_test_fcn_Points_pairXYdata.m:49` count set A's unmatched points where set B's are meant; demo line 417 has it right. (4) The patch and collision functions have no section, though the README's Usage names one. (5) The headers of `fcn_Patch_plotCircularTrajectory.m` and `fcn_Patch_plotCircularCollisions.m` name another function.
- **Then:** Sean reviews the README text.
- **Next by:** Claude
- **Next:** Draft the corrected lines.
- **Sean's part:** Light: reads the changed lines
- **Duration:** Claude 30 min, Sean 10 min
- **Can start:** now
- **As of:** 2026-12-24 23:10
- **ID:** W008

### #6 The repo holds no leftover or doubled files
*Seen in the list of tracked files.*
- **Status:** Someday
- **Goal:** G3
- **What:** Decide which leftover files go.
- **Why:** Doubled files drift apart, as the two old demos already have.
- **How:** Two PowerPoint lock files in `Documents/` (now git-ignored, still tracked); two `.DS_Store` files; `script_demo_PointToPointAssociation_OLD.m` twice, with different content; `testDatasetVehicle.mat` twice, identical; `README_old.md`.
- **Then:** Claude untracks or removes only what Sean names.
- **Next by:** Sean
- **Next:** Say which of these may go.
- **Sean's part:** Light: one decision
- **Duration:** Claude 10 min, Sean 5 min
- **Can start:** someday
- **As of:** 2026-12-24 22:56
- **ID:** W009

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q003** Which units and axes do the point sets in PointToPointAssociation use? The plots say meters, but the pairing functions state nothing. (A) Meters, x east and y north; vehicle x forward and y left. (B) Meters, in any flat frame the caller chooses. (C) Something else: Sean says what. The answer replaces the two UNCONFIRMED marks in `CLAUDE.md`. Asked again, clickable, when the work needs it (README, W008).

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
- **B002** (from W002) The circular collision test plotted 1 s in figure 2 instead of 2 s in figure 1. Cause: the test swapped the last two inputs; the function agrees with its own header, so it was not changed and no caller is affected. Fix: the test's calls. Guard: case B002 in `script_test_fcn_Patch_checkCollisions.m`. Run with a stand-in for the GeometryClass function, which is not installed here (W005).
- **B003** (from W004) `fcn_Points_pairXYdata` stopped with an index error when set B had more points than set A. Cause: the list of matches was as long as the larger set. Fix: one flag per point in A. Guard: case B003 in `script_test_fcn_Points_pairXYdata.m`.
- **B004** (from W006) `fcn_Points_plotSetsXY(datasets,[])` stopped with an error. Cause: no figure number was set. Fix: an empty number opens a new figure, the same as leaving it out. Guard: case B004 in `script_test_fcn_Points_plotSetsXY.m`.

## Finished (newest first)
- 2026-12-24 W001, W002, W004, W006: four bugs fixed, each with a kept test (B001 to B004, Item notes above; commit: see git log).
- 2026-12-24 First session (bc-setup): `CLAUDE.md` filled in from the repo, findings and questions recorded. No code changed, nothing run in MATLAB.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
