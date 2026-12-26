% script_test_fcn_Patch_fillType3BarricadeAtPoint.m
% This is a script to exercise the function:
% fcn_Patch_fillType3BarricadeAtPoint.m

% This script was written on 2022_07_05 by Shashank Garikipati


%% Revision history
% 2022_01_26 - Shashank Garikipati
% -- wrote the code
% 2022_07_18 - Shashank Garikipati
% Cahnged functionality of code from gi input to matrix input

% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - no longer clears the command window: the lab's release check refuses that
% - added a case with known answers
% - added case B023

% Clean up the workspace

close all

%% Example 1
% Create and plot a Type3Barricade patch at [0,0] that is oriented at pi/8 angle

Type3Barricade1 = fcn_Patch_fillType3BarricadeAtPoint([0 0],[0]);
grid on
fcn_Patch_plotPatch(Type3Barricade1,1);      % Plot orange patch with figure number 1
axis equal

%% Example 2
% Create and plot a Type3Barricade patch at [0,0] that is oriented at pi/8 angle
Type3Barricade2 = fcn_Patch_fillType3BarricadeAtPoint([1 1],[pi/8]);
fcn_Patch_plotPatch(Type3Barricade2,2);      % Plot orange patch with figure number 1
grid on
axis equal



%% Example 3
% Create and plot 6 Type3Barricades

Type3Barricades = fcn_Patch_fillType3BarricadeAtPoint([0 0; 1 1; 1.5 0; 0.5 0.7; 0 1.5;1.5 1.5],[pi/4; pi/16; pi/8; 0; pi/18; -pi]);
fcn_Patch_plotPatch(Type3Barricades,3);      % Plot orange patch with figure number 1
axis auto
axis equal

%% TEST: a barricade with known places and sizes
% It has 3 patches: the left stand, the right stand, and the board. Turned
% by 90 degrees at (3,5), the board runs along Y: 1.2 m long, 0.1 m wide.
% Each stand is 1 m by 0.05 m, across the board, at its end
oneBarricade = fcn_Patch_fillType3BarricadeAtPoint([3 5],pi/2);
assert(numel(oneBarricade)==3);
expectedLimits = [2.5 3.5 4.4 4.45; 2.5 3.5 5.55 5.6; 2.95 3.05 4.4 5.6]; % xMin xMax yMin yMax
for ith_part = 1:3
    partLimits = [min(oneBarricade(ith_part).pointsX) max(oneBarricade(ith_part).pointsX) ...
        min(oneBarricade(ith_part).pointsY) max(oneBarricade(ith_part).pointsY)];
    assert(max(abs(partLimits - expectedLimits(ith_part,:)))<1e-12);
end

%% BUG B023: the function printed its working values
printedText = evalc('fcn_Patch_fillType3BarricadeAtPoint([0 0],0);');
assert(isempty(printedText));
