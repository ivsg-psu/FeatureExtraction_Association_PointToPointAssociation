# Review: the night's work on PointToPointAssociation

**Status:** ARCHIVED, 2026-12-25. Sean reviewed it and merged the branch (80310cb). T001: "All clear and readable". Q007: write the rectangle fit (W015). Q008: an option to show the points, hidden by default (done). The release notes' final text is in `README.md`, "Release notes".

## Review now

1. Section 1: the five demos (draft, not yet seen by Sean). The on-screen look is T001 in `Documentation_PointToPointAssociation_InstallerMigration.md`.
2. Section 3: two choices Claude made while Sean was away (Q007, Q008).
3. Section 4: the draft notes for the second release.

## 1. The demos (draft, not yet seen by Sean)

Each picture is the demo's last panel, without the buttons.

**Demo 1, plot sets of points.** The three sample sets in one call.

![Three sets of points along a curved road](../Images/DemoExplanation_plotSets_lastPanel.png)

**Demo 2, shift a set of points, then measure the shift.** The shift is found again from the points alone: (-1.20, 0.60) m.

![Blue points and yellow moved points, joined by short red lines](../Images/DemoExplanation_measureShift_lastPanel.png)

**Demo 3, add random noise, two ways.** Type 1 (red) stays within the radius; type 2 (grey) goes beyond it in 35% of the tries.

![Red points inside a circle, grey points inside and outside it](../Images/DemoExplanation_addNoise_lastPanel.png)

**Demo 4, pair the points of two sets.** 55 pairs within 3 m; one point is left over in each set.

![Two sets of points joined in pairs, with two points circled in green](../Images/DemoExplanation_pairPoints_lastPanel.png)

**Demo 5, match map points to seen points along a drive.** The two agree least 120 m along the drive.

![The distance between partners along the drive, with one peak circled](../Images/DemoExplanation_followPath_lastPanel.png)

## 2. What was repaired

Each fault was first shown by a failing test, which is kept.

| Function | Before | Now |
|---|---|---|
| `fcn_Patch_inferPrimitive` | Every call stopped with an error, since an unfinished edit of 2022-02-18 | Finds circles; a long, thin patch stays irregular |
| `fcn_Patch_plotPatch` | The handles of the points were all 0 | The handles work; the points stay hidden, as since March 2022 |
| `fcn_Patch_plotStraightCollisions` | Stopped when the flags were a column, the form its header asks for | Works |
| `fcn_Patch_plotCircularCollisions` | Drew only the first collision when the objects were a column, with no message | Draws them all |
| `fcn_Patch_checkStraightCollisions`, `fcn_Patch_checkCollisions` | Looked at the front distance when checking the rear distance and the width | Look at the right ones |
| `fcn_Points_plotLaneMarkers`, `fcn_Points_plotTrajectoryFromPath`, `fcn_Points_checkInputsToFunctions` | Stopped with the 2026 release of PathClass | Work |

The drawings of the two collision functions were checked against geometry: at each collision, the collision point lies on the outline of the drawn vehicle.

No function changed its name, inputs or outputs. One result changed: `fcn_Patch_inferPrimitive` used to be written to call every patch "circular", also a long, thin one. No released version of it could run.

## 3. Choices made while Sean was away

Both can be undone in a line or two.

**Q007.** What should `fcn_Patch_inferPrimitive` do with rectangles? Its header promised them, but that part was never written. Claude assumed (A). (A) *Recommended:* leave rectangles out for now; the header says so. A square is then taken as a circle. (B) Write the rectangle fit; Sean first says which numbers should describe a rectangle (for example center, length, width and angle).

**Q008.** Should `fcn_Patch_plotPatch` show the points of each patch? Its header said yes, but the drawing was switched off in March 2022, with no reason given. Claude assumed (A). (A) *Recommended:* keep them hidden, with working handles, so every plot looks as it did. (B) Show them as black stars again; every plot of a patch then changes.

## 4. Draft notes for the second release

The date in the name changes to the day of the release.

````
# PointToPointAssociation_2026_12_25

A demo menu, the current lab installer, and repairs. Update if you use a 2026 release of PathClass: three functions of the first release stop with it.

## What's new

- **Demos you can step through.** Run `script_demo_PointToPointAssociation`: it opens a menu of five demos, each with an explanation file in Documents.
- **One list of libraries.** The demo installs the latest release of each library in `dependencies.json`. GeometryClass, which the circular collision check needs, is now included.

## Fixed

- **Works with the 2026 releases of PathClass:** `fcn_Points_plotLaneMarkers`, `fcn_Points_plotTrajectoryFromPath`, and the `traversals` check of `fcn_Points_checkInputsToFunctions`.
- **Finding a patch's shape:** `fcn_Patch_inferPrimitive` runs again. It finds circles; rectangles are not written yet.
- **Plotting patches:** the second output of `fcn_Patch_plotPatch`, the handles of the points, can be used again. The points themselves are hidden.
- **Plotting collisions:** `fcn_Patch_plotStraightCollisions` and `fcn_Patch_plotCircularCollisions` work when flags or objects are given as a column.
- **Clearer messages** when a vehicle's rear distance or width is empty.

## How to update

- Installers that list this library fetch the new release by themselves. Nothing in your own code needs to change: every function keeps its name, inputs and outputs.
- MATLAB's **Statistics and Machine Learning Toolbox** is needed, and the **Mapping Toolbox** to check straight paths for collisions.

## What may break

- **The test data moved** from the Functions folder to the Data folder. If your code loads `testDatasetVehicle.mat` from this library, put its Data folder on the path.
````

## 5. Set aside for Sean

- T001, the look of the demos on screen.
- The merge (MRG2) and the second release.
- Three tests that need mouse clicks: `script_test_fcn_Points_fillPointSetViaUserInputs`, `script_test_fcn_Points_fillSetViaUserInputs` and `script_test_fcn_Patch_fillPatchArrayViaUserInputs`. The last one is new and has never been run by a person.
- Which leftover files may go (W009).

## Change log

- 2026-12-25 12:43 AM, Claude: first draft.
