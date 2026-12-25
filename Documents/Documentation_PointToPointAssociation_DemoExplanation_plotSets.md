# Demo: plot sets of points

*Script `DemoScripts/script_demo_PointToPointAssociation_plotSets.m`; it shows `fcn_Points_fillPointSampleSets` and `fcn_Points_plotSetsXY`. Menu option 1 of `script_demo_PointToPointAssociation`.*

**Status:** draft, not yet seen by Sean.

## How to run it

After `script_demo_PointToPointAssociation` has run once (it sets the path), type:
```
script_demo_PointToPointAssociation_plotSets
```
To open it at a panel, for example panel 3:
```
demoStartPanel = 3; script_demo_PointToPointAssociation_plotSets
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 4 | The goal: plot several sets of points in one figure | |
| 2 of 4 (3 steps) | The three sample sets, one per step | 56, 56 and 51 points |
| 3 of 4 | All three, plotted in one call | Each set gets its own color |
| 4 of 4 | The summary | Sets 1 and 2 lie close together, but not on top of each other |

## The idea

A group of point sets is a cell array with one matrix per set. Each matrix has one row per point: X in the first column, Y in the second.

```
sampleSets = fcn_Points_fillPointSampleSets;  % three sample sets
fcn_Points_plotSetsXY(sampleSets, 1);         % plot them all in figure 1
```

## The last panel

![Three sets of points along a curved road: sets 1 and 2 on both sides of it, close together, and set 3 down the middle](../Images/DemoExplanation_plotSets_lastPanel.png)

## Try this

- Plot only the first set: `fcn_Points_plotSetsXY(sampleSets(1), 2)`. The round brackets keep it a cell array.
- Plot your own points: `fcn_Points_plotSetsXY({[1 2; 3 4; 5 1]}, 3)`.

## Where it is tested

`Functions/script_test_fcn_Points_plotSetsXY.m` and `Functions/script_test_fcn_Points_fillSampleSets.m`.
