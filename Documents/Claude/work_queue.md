# Work queue: PointToPointAssociation   (updated 2026-12-24)
Next IDs: Q004 · S001 · W010 · D002 · T001 · B001 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Claude drafts them marked (draft); the user confirms.*
- **G1 (draft) Another IVSG repo can list this library as a dependency and install it without errors.** Done when: a full GitHub release exists and an installer in another repo fetches it.
- **G2 (draft) Every function in the library runs and gives checked results.** Done when: one test runner runs all tests without a person, and each test checks its answers.
- **G3 (draft) A new user can follow the README and get what it promises.** Done when: the README's install steps, formats and examples agree with the code.

## Names
*Names a cold reader (who knows the user's projects but not this session) would not know.*
- **Patch**: an object (barrel, cone, barricade) stored as a closed outline of points.
- **Circular / straight collision check**: `fcn_Patch_checkCollisions` / `fcn_Patch_checkStraightCollisions`, which test whether a vehicle on a circular or straight path hits a patch.
- **RepoCensus**: the IVSG repo that surveys the other repos; it added `dependencies.json` here.
- **GeometryClass**: the library `PathPlanning_GeomTools_GeomClassLibrary`.

## Priorities
*As of: 2026-12-24 22:56*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The circular trajectory plot runs again
*The first line of `fcn_Patch_plotCircularTrajectory.m` reads `xfunction` instead of `function`. It has been so since a commit of 2023-05-24. Found by reading; not run.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Correct the first word of `Functions/fcn_Patch_plotCircularTrajectory.m:1`.
- **Why:** The circular collision check calls this function whenever a plot is asked for (`fcn_Patch_checkCollisions.m:720`), so that call should stop with an error, and so should its test script.
- **How:** First run the function once to show the error (the small test that settles it; then this gets a B-number), then fix the word and run it again.
- **Then:** Claude goes on to the swapped inputs (W002), which the same test shows.
- **Next by:** Claude
- **Next:** Call the function with a simple 6 x 1 vehicle state and record the error.
- **Sean's part:** Light: gives the go-ahead, then merges
- **Duration:** Claude 10 min, Sean 5 min
- **Can start:** when Sean gives the repo its first goal
- **Waits on:** Sean's first goal for the repo (setup changes no code)
- **As of:** 2026-12-24 22:56
- **ID:** W001

### #2 The circular collision check and its test agree on the order of inputs
*The function takes the figure number, then the time. Its own test gives the time, then the figure number. The straight-path version takes the time first. Found by reading; not run.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Make one order hold for both collision functions, their headers and their tests.
- **Why:** The two numbers are silently swapped: Example 1 of the test asks for 2 seconds in figure 1 and should get 1 second in figure 2, with no error message.
- **How:** Lines: `fcn_Patch_checkCollisions.m:15` and `:141-143`; `script_test_fcn_Patch_checkCollisions.m:60`, `:88`, `:113`, `:155`; `fcn_Patch_checkStraightCollisions.m:127-129`. Small test: after W001, run Example 1 and read the figure number. The same test also labels `df` and `dr` the wrong way round (lines 40-41). Both functions check `vehicle.df` three times where `dr` and `w` are meant (`fcn_Patch_checkCollisions.m:130-138`).
- **Then:** Callers in other repos are looked for before the order of a function changes.
- **Next by:** Claude
- **Next:** After W001, run Example 1 and note which figure opens.
- **Sean's part:** Light: agrees to the order
- **Duration:** Claude 20 min, Sean 5 min
- **Can start:** after W001
- **Waits on:** W001, since the plot stops the test first
- **As of:** 2026-12-24 22:56
- **ID:** W002

### #3 The library has a GitHub release, so other repos can install it
*RepoCensus reported that there is no release. Checked at setup: `gh release list` returned nothing.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Publish a first full release of this library.
- **Why:** IVSG installers ask GitHub for the latest release, so the installer of any repo that lists this library stops (reported by RepoCensus; the installer itself was not read here).
- **How:** Claude writes the release notes in one copy/paste box; Sean publishes. Never a pre-release: installers skip those.
- **Then:** Sean or RepoCensus tries the install from a repo that lists this library.
- **Next by:** Sean
- **Next:** Answer Q002 (release now, or after the two collision fixes).
- **Sean's part:** Light: answers Q002, then publishes the release
- **Duration:** Claude 15 min, Sean 10 min
- **Can start:** when Q002 is answered
- **Waits on:** Q002
- **As of:** 2026-12-24 22:56
- **ID:** W003

### #4 Pairing works when the second point set is the larger one
*Suspected from reading `fcn_Points_pairXYdata.m`; not run.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Check, and if needed fix, pairing when set B has more points than set A.
- **Why:** This is the library's central function. The list of matches is made as long as the larger set (line 89) and then used to pick rows from set A (line 111), which should stop with an index error when A is shorter.
- **How:** Small test that settles it: pair 2 points (A) with 3 points (B). An error makes this a B-item.
- **Then:** The case becomes a permanent test.
- **Next by:** Claude
- **Next:** Run the 2-against-3 case.
- **Sean's part:** Unattended: nothing until the merge
- **Duration:** Claude 15 min
- **Can start:** when Sean gives the repo its first goal
- **Waits on:** Sean's first goal for the repo (setup changes no code)
- **As of:** 2026-12-24 22:56
- **ID:** W004

### #5 The demo installs every library the code needs
*The code needs three things the demo or README leaves out or lists differently.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Bring the demo's install list, `dependencies.json` and the README's list into agreement.
- **Why:** The circular collision check needs GeometryClass (`fcn_Patch_checkCollisions.m:62`), which only `dependencies.json` names. After a fresh install by the demo, the README's own example `script_test_fcn_Patch_checkCollisions` would lack it.
- **How:** Compare `script_demo_PointToPointAssociation.m:38-46`, `dependencies.json` and README lines 133-139. Add that the Statistics and Machine Learning Toolbox is needed (`knnsearch`, `mvnrnd`). Check that the two 2023 download links still work; this was not checked.
- **Then:** Moving to the current lab installer would replace this list (skill repo-migration), if Sean wants that.
- **Next by:** Claude
- **Next:** Propose the one list.
- **Sean's part:** Light: agrees to the list
- **Duration:** Claude 30 min, Sean 5 min
- **Can start:** when Sean gives the repo its first goal
- **Waits on:** Sean's first goal for the repo (setup changes no code)
- **As of:** 2026-12-24 22:56
- **ID:** W005

### #6 Plotting point sets accepts an empty figure number
*Suspected from reading `fcn_Points_plotSetsXY.m`; not run. Its history says this case was fixed on 2023-05-29.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Check, and if needed fix, `fcn_Points_plotSetsXY(datasets, [])`.
- **Why:** With an empty second input no figure number is ever set (lines 74-84), yet line 97 uses it.
- **How:** Small test that settles it: call the function with `[]` as second input. An error makes this a B-item.
- **Then:** The case becomes a permanent test.
- **Next by:** Claude
- **Next:** Run that one call.
- **Sean's part:** Unattended: nothing until the merge
- **Duration:** Claude 10 min
- **Can start:** when Sean gives the repo its first goal
- **Waits on:** Sean's first goal for the repo (setup changes no code)
- **As of:** 2026-12-24 22:56
- **ID:** W006

### #7 All tests run without a person and check their answers
*There are test scripts for most functions, but no runner, and only one script checks any result.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Add a test runner and real checks; separate the tests that need mouse clicks.
- **Why:** A broken function went unnoticed since 2023 (W001).
- **How:** Only `script_test_fcn_Patch_checkStraightCollisions.m` has active checks (7 `assert` lines). `script_test_fcn_Patch_checkCollisions.m:7` adds a folder that exists only on another person's computer. Two tests wait for clicks (`script_test_fcn_Points_fillPointSetViaUserInputs.m`, `script_test_fcn_Points_fillSetViaUserInputs.m`). No test script exists for the four `fcn_Patch_plot...Trajectory` and `...Collisions` functions, `fcn_Patch_fillSquareAtPoint`, `fcn_Patch_fillPatchArrayViaUserInputs`, `fcn_Points_checkInputsToFunctions`, `fcn_Points_plotLaneMarkers` or `fcn_Points_plotTrajectoryFromPath`.
- **Then:** The runner is used before every release.
- **Next by:** Claude
- **Next:** Propose the runner and the order in which tests get checks.
- **Sean's part:** Light: agrees to the plan
- **Duration:** Claude 2 h, Sean 10 min
- **Can start:** when Sean gives the repo its first goal
- **Waits on:** Sean's first goal for the repo (setup changes no code)
- **As of:** 2026-12-24 22:56
- **ID:** W007

### #8 The README's formats and examples agree with the code
*README compared with the code by reading; four places differ.*
- **Status:** Waiting
- **Goal:** G3
- **What:** Correct the wrong README lines, and the same mistakes in the function headers and the demo.
- **Why:** A user who follows them writes calls that fail or misses points in a plot.
- **How:** (1) README line 535 gives `fcn_Points_addRadialNoise(datasets,bias,R)`; the code is `(datasets,R,(flag_noise_type),(fig_num))`. (2) README lines 177-181, 464-470 and 539-545 say data sets have `.X` and `.Y` fields; the code uses N x 2 matrices. (3) README lines 821 and 861, and demo line 455, count set A's unmatched points where set B's are meant; demo line 417 has it right. (4) The patch and collision functions have no section, though the README's Usage names one.
- **Then:** Sean reviews the README text.
- **Next by:** Claude
- **Next:** Draft the corrected lines.
- **Sean's part:** Light: reads the changed lines
- **Duration:** Claude 30 min, Sean 10 min
- **Can start:** when Sean gives the repo its first goal
- **Waits on:** Sean's first goal for the repo (setup changes no code)
- **As of:** 2026-12-24 22:56
- **ID:** W008

### #9 The repo holds no leftover or doubled files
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
- **Q001** Are these the right goals for PointToPointAssociation: G1, other IVSG repos can install it; G2, every function runs and is tested; G3, the README agrees with the code? (A) Yes, all three: the "(draft)" marks come off. (B) Only G1: the test and README cards move to Someday. (C) Other goals: Sean names them.
- **Q002** When should PointToPointAssociation get its first GitHub release? It has none, which stops the installer of any repo that lists it. (A) After the two circular-collision fixes (W001, W002): the first release then holds no known broken function. (B) Now, from `main` as it is: installers work at once, and the circular collision plot is fixed in a second release. (C) No release: repos that list it drop it.
- **Q003** Which units and axes do the point sets in PointToPointAssociation use? The plots say meters, but the pairing functions state nothing. (A) Meters, x east and y north; vehicle x forward and y left. (B) Meters, in any flat frame the caller chooses. (C) Something else: Sean says what. The answer replaces the two UNCONFIRMED marks in `CLAUDE.md`.

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none confirmed. Suspected from reading, each with its small test: W001, W002, W004, W006.

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*

## Finished (newest first)
- 2026-12-24 First session (bc-setup): `CLAUDE.md` filled in from the repo, findings and questions recorded. No code changed, nothing run in MATLAB.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
