% script_test_fcn_Patch_fillConeAtPoint.m
% This is a script to exercise the function:
% fcn_Patch_fillConeAtPoint.m

% This script was written on 2022_07_18 by Shashank Garikipati


%% Revision history
% 2022_07_18 - Shashank Garikipati
% -- wrote the code


% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - no longer clears the command window: the lab's release check refuses that
% - added a case with known answers
% - added case B023

% Clean up the workspace

close all

% script_test_fcn_Patch_fillConeAtPoint.m
% This is a script to exercise the function:
% fcn_Patch_fillConeAtPoint.m

% This script was written on 2022_07_05 by Shashank Garikipati



%% Example 1
% Create and plot a cone patch at [0,0] that is oriented at pi/8 angle

cone1 = fcn_Patch_fillConeAtPoint([0 0],[0]);
grid on
fcn_Patch_plotPatch(cone1,1);      % Plot orange patch with figure number 1
axis([-2 2 -2 2]);
axis square
%% Example 2
% Create and plot a cone patch at [0,0] that is oriented at pi/8 angle
cone2 = fcn_Patch_fillConeAtPoint([1 1],[pi/8]);
fcn_Patch_plotPatch(cone2,2);      % Plot orange patch with figure number 1
grid on
axis([-2 2 -2 2]);
axis square

%% Example 3
% Create and plot 6 cones

cones = fcn_Patch_fillConeAtPoint([0 0; 1 1; 1.5 0; 0.5 0.7; 0 1.5;1.5 1.5],[pi/4; pi/16; pi/8; 0; pi/18; -pi]);
fcn_Patch_plotPatch(cones,3);      % Plot orange patch with figure number 1
axis([-0.5 2 -0.5 2]);
axis square

%% TEST: two cones with known places and sizes
% Each cone has 6 patches: the base, then five rings. The bases of all cones
% come first, then all first rings, and so on
twoCones = fcn_Patch_fillConeAtPoint([3 5; -1 2],[0; pi/4]);
assert(numel(twoCones)==12);
% The base is a square with sides of 0.36 m
baseLimits = [min(twoCones(1).pointsX) max(twoCones(1).pointsX) min(twoCones(1).pointsY) max(twoCones(1).pointsY)];
assert(max(abs(baseLimits - [2.82 3.18 4.82 5.18]))<1e-12);
% Turned by 45 degrees, it stands on a corner
baseLimits = [min(twoCones(2).pointsX) max(twoCones(2).pointsX) min(twoCones(2).pointsY) max(twoCones(2).pointsY)];
halfDiagonal = 0.18*sqrt(2);
assert(max(abs(baseLimits - [-1-halfDiagonal -1+halfDiagonal 2-halfDiagonal 2+halfDiagonal]))<1e-12);
% The first ring of the second cone has a radius of 0.15 m
ringXY = [twoCones(4).pointsX twoCones(4).pointsY];
assert(max(abs(vecnorm(ringXY - [-1 2],2,2) - 0.15))<1e-12);

%% BUG B023: the function printed its working values
printedText = evalc('fcn_Patch_fillConeAtPoint([0 0],0);');
assert(isempty(printedText));
