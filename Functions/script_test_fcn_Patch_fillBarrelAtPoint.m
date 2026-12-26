% script_test_fcn_Patch_fillBarrelAtPoint.m
% This is a script to exercise the function:
% fcn_Patch_fillBarrelAtPoint.m

% This script was written on 2022_07_05 by Shashank Garikipati


%% Revision history
% 2022_01_26 - Shashank Garikipati
% -- wrote the code
% 2022_07_18 - Shashank Garikipati
% Cahnged functionality of code from gi input to matrix input

% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - no longer clears the command window: the lab's release check refuses that
% - added a case with known answers

% Clean up the workspace

close all

%% Example 1
% Create and plot a barrel patch at [0,0] that is oriented at pi/8 angle

barrel1 = fcn_Patch_fillBarrelAtPoint([0 0],[0]);
grid on
fcn_Patch_plotPatch(barrel1,1);      % Plot orange patch with figure number 1
axis([-0.5 0.5 -0.5 0.5]);
axis square
%% Example 2
% Create and plot a barrel patch at [0,0] that is oriented at pi/8 angle
barrel2 = fcn_Patch_fillBarrelAtPoint([1 1],[pi/8]);
fcn_Patch_plotPatch(barrel2,2);      % Plot orange patch with figure number 1
grid on
axis([0.5 1.5 0.5 1.5]);
axis square

%% Example 3
% Create and plot 6 barrels

barrels = fcn_Patch_fillBarrelAtPoint([0 0; 1 1; 1.5 0; 0.5 0.7; 0 1.5;1.5 1.5],[pi/4; pi/16; pi/8; 0; pi/18; -pi]);
fcn_Patch_plotPatch(barrels,3);      % Plot orange patch with figure number 1
axis([-0.5 2 -0.5 2]);
axis square

%% TEST: two barrels with known places and sizes
% Each barrel has 6 patches: the outline, four rings, and the handle. The
% outlines of all barrels come first, then all first rings, and so on
barrelXY = [3 5; -1 2];
twoBarrels = fcn_Patch_fillBarrelAtPoint(barrelXY,[0; pi/8]);
assert(numel(twoBarrels)==12);
% The outline is a regular octagon, 0.4 m from side to side, so its corners
% are 0.2/cos(22.5 deg) from the center
for ith_barrel = 1:2
    outlineXY = [twoBarrels(ith_barrel).pointsX twoBarrels(ith_barrel).pointsY];
    assert(isequal(size(outlineXY),[8 2]));
    assert(max(abs(vecnorm(outlineXY - barrelXY(ith_barrel,:),2,2) - 0.2/cosd(22.5)))<1e-12);
end
% Not turned, a flat side is on the right; turned by pi/8, a corner is
assert(abs(max(twoBarrels(1).pointsX) - 3.2)<1e-12);
assert(abs(max(twoBarrels(2).pointsX) - (-1 + 0.2/cosd(22.5)))<1e-12);
% The first ring of the second barrel has a radius of 0.19 m
ringXY = [twoBarrels(4).pointsX twoBarrels(4).pointsY];
assert(max(abs(vecnorm(ringXY - barrelXY(2,:),2,2) - 0.19))<1e-12);






