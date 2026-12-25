# Demo: shift a set of points, then measure the shift

*Script `DemoScripts/script_demo_PointToPointAssociation_measureShift.m`; it shows `fcn_Points_adjustPointSetStatistics`, `fcn_Points_pairXYdata` and `fcn_Points_calcPairStatistics`. Menu option 2 of `script_demo_PointToPointAssociation`.*

**Status:** draft, not yet seen by Sean.

## How to run it

After `script_demo_PointToPointAssociation` has run once (it sets the path), type:
```
script_demo_PointToPointAssociation_measureShift
```
To open it at a panel, for example panel 5:
```
demoStartPanel = 5; script_demo_PointToPointAssociation_measureShift
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: one of two sets was moved; find how far and which way | |
| 2 of 6 | The setup: sample set 1 (blue) | The plot shows only the middle part |
| 3 of 6 | Every point moved by (-1.2, 0.6) m (yellow) | |
| 4 of 6 | Lines between the true pairs, and the measured shift | Shift (-1.20, 0.60) m, RMS distance 1.34 m, variance 0 |
| 5 of 6 | The same, but pairing each point with the closest one | The same answer: 56 pairs, all correct |
| 6 of 6 | The summary | It works because the shift is small next to the gaps between points |

## The idea

The shift is the average of (moved point minus original point) over all pairs. If nobody says which point belongs to which, the closest points are paired first.

```
movedSets = fcn_Points_adjustPointSetStatistics({originalXY}, [-1.2 0.6], [0 0], [0 0]);
[pairedXY, numMatches] = fcn_Points_pairXYdata(originalXY, movedSets{1});
[errRMS, errVar, meanShift] = fcn_Points_calcPairStatistics(pairedXY(1:numMatches,:));
```

## The last panel

![Blue points and yellow moved points, each joined to its partner by a short red line; all the lines point the same way](../Images/DemoExplanation_measureShift_lastPanel.png)

## Try this

- In the script, set `trueShift = [-2.4 1.2];`, twice as far. Some points now pair with the wrong neighbor: 49 pairs instead of 56, and a measured shift of only (-0.48, 0.20) m.
- Look at the variance in that case: it is 0.35, not 0. When every point moves the same way, a variance above 0 means that some pairs are wrong.

## Where it is tested

`Functions/script_test_fcn_Points_adjustPointSetStatistics.m`, `Functions/script_test_fcn_Points_pairXYdata.m` and `Functions/script_test_fcn_Points_calcPairStatistics.m`.
