# Demo: drive past the barrels of a construction zone

*Script `DemoScripts/script_demo_PointToPointAssociation_constructionSite.m`; it shows `fcn_Patch_fillBarrelAtPoint`, `fcn_Patch_checkStraightCollisions` and `fcn_Points_pairXYdata` at work. Menu option 6 of `script_demo_PointToPointAssociation`. It comes from `Archive/script_test_fcn_Patch_construction_site.m`, by S. Garikipati.*

## How to run it

After `script_demo_PointToPointAssociation` has run once (it sets the path), type:
```
script_demo_PointToPointAssociation_constructionSite
```
To open it at a panel, for example panel 3:
```
demoStartPanel = 3; script_demo_PointToPointAssociation_constructionSite
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: does the vehicle fit past the barrels, and are the barrels where the map says? | |
| 2 of 6 | The setup: 18 barrels in a row beside the lane, and the path of the vehicle | Y is stretched: the road is 400 m long and about 11 m wide |
| 3 of 6 (60 steps) | The vehicle drives by at 25 m/s, at true scale | It has 0.83 m or more to spare at every barrel |
| 4 of 6 | The same drive, 1.2 m farther to the left, at the moment of the first hit | It would hit all 18 barrels, the first one after 1.87 s |
| 5 of 6 | The map of a whole zone (59 barrels, blue), and the barrels as seen (orange) | Each seen barrel is up to 10 cm off; one was moved by 5 m |
| 6 of 6 | The summary: how far each seen barrel is from its partner on the map | 58 barrels have a partner, 6 cm away (RMS); the one that was moved has none |

## The idea

The straight collision check gives one answer per barrel: whether the vehicle hits it, when, and if not, how much room is left.

```
[flags, times, locations, clearance] = fcn_Patch_checkStraightCollisions(vehicleState, vehicle, barrels);
```

Pairing the seen barrels with the map, with a largest distance of 1 m, tells small errors from real changes: a barrel that is a few centimeters off keeps its partner, and one that was moved loses it.

```
[pairedXY, numMatches, numMapOnly, numSeenOnly] = fcn_Points_pairXYdata(mapXY, seenXY, 1);
```

## The last panel

![The distance between each seen barrel and its partner on the map, all below 10 cm, along the road; a red dashed line at 103 m marks the barrel that is on the map but was not seen there](../Images/DemoExplanation_constructionSite_lastPanel.png)

## Try this

- In the script, change `sideShift` to 0.8: the vehicle just misses the barrels. At 0.9 it hits them.
- Change `movedDistance` to 0.5: the barrel keeps its partner, but its distance stands out in the last panel.

## Where it is tested

`Functions/script_test_fcn_Patch_checkStraightCollisions.m`, `Functions/script_test_fcn_Patch_fillBarrelAtPoint.m` and `Functions/script_test_fcn_Points_pairXYdata.m`.
