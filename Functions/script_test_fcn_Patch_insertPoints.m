% script_test_fcn_Patch_insertPoints.m
% This is a script to exercise the function:
% fcn_Patch_insertPoints.m

% This script was written on 2022_01_26 by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history
%     2022_01_26
%     -- wrote the code

% Clean up the workspace
clearvars

% Create an empty figure ready for spatial plotting
figure(5)
clf         % Clear the figure for a new run of this script
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Load some sample patch data to work on
testPatches = fcn_Patch_fillSamplePatches;

% Plot the patches with the vertices for visualization
[h,hpts] = fcn_Patch_plotPatch(testPatches,5);    


%% Insert new points into the patch object

% Create test points using the current figure. Click to add points, hit
% enter to finish.
figure(5);
if batchStartupOptionUsed
    % No one can click, so two points are given: one outside each of two
    % sides of the patch
    x = [72; 48];
    y = [79; 80];
else
    [x,y] = ginput;
end

% Insert the points into the patch structure. Save the returned patch
% structure to the same location to overwrite the old data.
pointsBefore = [testPatches(1).pointsX testPatches(1).pointsY];
testPatches(1) = fcn_Patch_insertPoints(testPatches(1),[x y]);

% The patch holds the old points and the new ones, and nothing else
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
pointsAfter = [testPatches(1).pointsX testPatches(1).pointsY];
assert(isequal(sortrows(pointsAfter),sortrows([pointsBefore; x y])));

% Replot the data by deleting the graphics objects referenced by the first
% elements in the handle vectors, matching with the first patch object in
% the structure array. (If the plotting order was different, the delete
% and reassignment of the handles would need to match the plotting order.)
delete(h(1))
delete(hpts(1))
[h(1),hpts(1)] = fcn_Patch_plotPatch(testPatches,5,1);