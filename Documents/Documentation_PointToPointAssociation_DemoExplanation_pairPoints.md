# Demo: pair the points of two sets, within a chosen distance

*Script `DemoScripts/script_demo_PointToPointAssociation_pairPoints.m`; it shows `fcn_Points_pairXYdata`. Menu option 4 of `script_demo_PointToPointAssociation`.*

**Status:** draft, not yet seen by Sean.

## How to run it

After `script_demo_PointToPointAssociation` has run once (it sets the path), type:
```
script_demo_PointToPointAssociation_pairPoints
```
To open it at a panel, for example panel 5:
```
demoStartPanel = 5; script_demo_PointToPointAssociation_pairPoints
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: find which point of set B is the same object as each point of set A | |
| 2 of 6 | The setup: two sets of 56 points | |
| 3 of 6 | Partners at most 1 m apart (black lines) | 38 pairs |
| 4 of 6 | The points left over (green circles) | 18 in each set |
| 5 of 6 | Partners up to 3 m apart | 55 pairs; one point left over in each set |
| 6 of 6 | The summary | More pairs, but a larger RMS distance: 0.95 m, was 0.74 m |

## The idea

Two points are partners when each is the closest one to the other, and they are no farther apart than the distance allowed.

```
[pairedXY, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(setA, setB, 3);
```

Each row of `pairedXY` is `[Xa Ya Xb Yb]`. The first `numMatches` rows are the pairs; then come the points of A left over, then those of B, with NaN in place of the missing partner.

## The last panel

![Two sets of points along a curved road, blue and red, joined in pairs by short black lines; one point of each set is circled in green because it has no partner](../Images/DemoExplanation_pairPoints_lastPanel.png)

## Try this

- In the script, set `pairRadii = [0.5 1.5];`: 2 pairs at 0.5 m, and 53 at 1.5 m.
- Set `pairRadii = [3 10];`: 55 pairs both times. The two points left over are not each other's closest point, so no distance pairs them.

## Where it is tested

`Functions/script_test_fcn_Points_pairXYdata.m`.
