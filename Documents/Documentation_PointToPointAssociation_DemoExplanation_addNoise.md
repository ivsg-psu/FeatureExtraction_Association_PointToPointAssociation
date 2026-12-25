# Demo: add random noise to points, two ways

*Script `DemoScripts/script_demo_PointToPointAssociation_addNoise.m`; it shows `fcn_Points_addRadialNoise`. Menu option 3 of `script_demo_PointToPointAssociation`.*

**Status:** draft, not yet seen by Sean.

## How to run it

After `script_demo_PointToPointAssociation` has run once (it sets the path), type:
```
script_demo_PointToPointAssociation_addNoise
```
To open it at a panel, for example panel 4:
```
demoStartPanel = 4; script_demo_PointToPointAssociation_addNoise
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: imitate a sensor that measures with a random error | |
| 2 of 6 | The setup: one point, and a circle of radius 0.5 m | |
| 3 of 6 | Noise type 1, 500 tries | No try is beyond the circle |
| 4 of 6 | Noise type 2, 500 tries | 35% are beyond the circle, the farthest 1.53 m away |
| 5 of 6 | A whole set of points with noise of type 1 | |
| 6 of 6 | The summary, with both types together | With type 1 the points crowd near the center |

## The idea

Each point is moved in a random direction by a random distance. The two types differ in how the distance is chosen: type 1 takes any distance from 0 to the radius, all equally likely; type 2 takes a distance from a bell curve, with the radius as its standard deviation.

```
noisySets = fcn_Points_addRadialNoise({pointsXY}, 0.5, 1);  % type 1, never beyond 0.5 m
noisySets = fcn_Points_addRadialNoise({pointsXY}, 0.5, 2);  % type 2, sometimes beyond it
```

With type 1 the points crowd near the center: a ring close to the center gets as many points as a ring of the same width farther out, but it is smaller.

## The last panel

![A cloud of red points inside a black circle, and grey points spread both inside and outside it](../Images/DemoExplanation_addNoise_lastPanel.png)

## Try this

- In the script, change `noiseRadius` to 1: both clouds grow twice as large.
- Change `rng(1)` to `rng(2)`: other random numbers, the same pattern.

## Where it is tested

`Functions/script_test_fcn_Points_addRadialNoise.m`.
