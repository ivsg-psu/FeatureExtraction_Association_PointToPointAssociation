# Demo: match map points to seen points along a drive

*Script `DemoScripts/script_demo_PointToPointAssociation_followPath.m`; it shows `fcn_Points_pairXYdata` and `fcn_Points_calcPairStatistics` at work. Menu option 5 of `script_demo_PointToPointAssociation`. It comes from `Functions/script_AssociatePointsIncremental.m`, by C. Beal.*

**Status:** draft, not yet seen by Sean.

## How to run it

After `script_demo_PointToPointAssociation` has run once (it sets the path), type:
```
script_demo_PointToPointAssociation_followPath
```
To open it at a panel, for example panel 3:
```
demoStartPanel = 3; script_demo_PointToPointAssociation_followPath
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 4 | The goal: check how well what a vehicle sees agrees with its map | |
| 2 of 4 | The setup: 56 map points (blue), 56 seen points (red), and the drive (grey) | |
| 3 of 4 (51 steps) | The vehicle drives along; in the half circle ahead of it, map points and seen points are paired | A blue tick on the progress bar marks the worst place: click it to jump there |
| 4 of 4 | The summary: the RMS distance between partners, along the drive | 1.01 m on average; 2.22 m at worst, 120 m along the drive |

## The idea

At each place, only the points within 10 m that are not behind the vehicle are compared. A point is behind when the dot product of its direction and the direction of travel is negative.

```
fromPlace = allXY - placeXY;
isAhead = vecnorm(fromPlace,2,2)<=searchRadius & fromPlace*travelVector'>=0;
```

The map points and seen points that pass are paired, and the RMS distance between partners says how well they agree there.

## The last panel

![The RMS distance between partners against the distance along the drive: mostly between 0.6 and 1.5 m, with one peak of 2.2 m near the end, circled in red](../Images/DemoExplanation_followPath_lastPanel.png)

## Try this

- In the script, change `searchRadius` to 20: more points are compared at each place, so one bad pair counts for less.
- Click the blue tick in panel 3, then step back and forward, to see which pair causes the peak.

## Where it is tested

`Functions/script_test_fcn_Points_pairXYdata.m` and `Functions/script_test_fcn_Points_calcPairStatistics.m`.
