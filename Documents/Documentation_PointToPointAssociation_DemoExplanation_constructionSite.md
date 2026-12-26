# Demo: drive through a construction zone, then check its barrels against a map

*Script `DemoScripts/script_demo_PointToPointAssociation_constructionSite.m`; it shows `fcn_Patch_fillBarrelAtPoint`, `fcn_Patch_checkStraightCollisions` and `fcn_Points_pairXYdata` at work. Menu option 6 of `script_demo_PointToPointAssociation`. It comes from `Archive/script_test_fcn_Patch_construction_site.m`, by S. Garikipati. The layout of the 59 barrels is one that S. Brennan also tested physically.*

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

The road is drawn as pavement, at true scale (X and Y the same). Its painted dashes are 10 ft long with gaps of 20 ft. The zone is about 370 m long, so where all of it is shown, it is cut into 4 pieces, from top to bottom.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: can a vehicle drive through this zone, and are its 59 barrels where the map says? | |
| 2 of 6 | The setup: the path of the vehicle (blue) | The barrels close the lane it starts in, so it moves one lane to the left, and later back again |
| 3 of 6 (123 steps) | The drive, at 11.2 m/s (25 miles per hour) | Red: the barrel it would hit by going straight on, and when. A blue tick on the progress bar marks the closest call, 0.7 s, just before the second lane change |
| 4 of 6 | A driver who stays in the first lane | The hit comes after 8.8 s, 99 m down the road |
| 5 of 6 | The barrels on the map (light blue circles), and as seen (orange) | The red arrow points at the one barrel that was moved, by 5 m. Without the arrow it is easy to miss |
| 6 of 6 | The summary: how far each seen barrel is from its partner on the map | 58 barrels have a partner, 6 cm away (RMS); the one that was moved has none |

The path and the speed are made up for this demo; they are not a recorded drive. The path passes the barrels with 0.35 m or more to spare.

## The idea

The collision check looks along a straight line. At each place on the drive, it says which barrel would be hit if the driver stopped steering, and when. That time is short just before a lane change, and grows again after it.

```
[flags, times, locations] = fcn_Patch_checkStraightCollisions(state, vehicle, barrelsAhead);
```

Pairing the seen barrels with the map, with a largest distance of 1 m, tells small errors from real changes: a barrel that is a few centimeters off keeps its partner, and one that was moved loses it.

```
[pairedXY, numMatches, numMapOnly, numSeenOnly] = fcn_Points_pairXYdata(mapXY, seenXY, 1);
```

## The moved barrel (panel 5)

![The road in 4 pieces, at true scale, with 59 barrels. Each light blue circle holds an orange dot, except one: a red arrow points at the orange dot of the moved barrel, 5 m from its empty circle](../Images/DemoExplanation_constructionSite_movedBarrel.png)

## The last panel

![The distance between each seen barrel and its partner on the map, all below 10 cm, along the road; a red arrow at 104 m marks the barrel that is on the map but was not seen there](../Images/DemoExplanation_constructionSite_lastPanel.png)

## Try this

- In the script, change `movedDistance` to 0.5: the barrel keeps its partner, but its distance stands out in the last panel.
- Change `vehicleSpeed` to 20: the closest call in panel 3 drops from 0.7 s to 0.4 s.

## Where it is tested

`Functions/script_test_fcn_Patch_checkStraightCollisions.m`, `Functions/script_test_fcn_Patch_fillBarrelAtPoint.m` and `Functions/script_test_fcn_Points_pairXYdata.m`.
