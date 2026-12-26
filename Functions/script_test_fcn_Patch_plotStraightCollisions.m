% script_test_fcn_Patch_plotStraightCollisions.m
% This is a script to exercise the function:
% fcn_Patch_plotStraightCollisions.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_plotStraightCollisions
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B022

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: a vehicle that hits one square and misses another
figNum = 10001;

vehicleState = [0; 0; 0; 10];   % x (m), y (m), heading (rad), speed (m/s)
vehicle.df = 3.5;               % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;               % distance from the CG to the rear bumper (m)
vehicle.w  = 2;                 % body width (m)
twoSquares = fcn_Patch_fillSquareAtPoint([20 0; 30 8], [0; 0]); % 4 m squares

[collFlags, collTime, collLoc, clearance, bodyCollLoc] = ...
    fcn_Patch_checkStraightCollisions(vehicleState, vehicle, twoSquares);

fcn_Patch_plotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle, vehicleState(3), figNum)

% The first square's near side is at x = 18, so the front bumper gets there
% after (18 - 3.5)/10 s. The second is 6 - 1 = 5 m to the side.
assert(isequal(collFlags(:),[1;0]));
assert(abs(collTime(1)-1.45)<1e-9);
assert(abs(clearance(2)-5)<1e-9);
% The vehicle is drawn where it is at that moment: x from 12.7 to 18
assert(fcn_INTERNAL_hasBox(figNum, [12.7 18 -1 1]));

%% TEST cases: figures start with 2

%% TEST 20001: at a miss, the vehicle is drawn on its own path
figNum = 20001;
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
twoSquares = fcn_Patch_fillSquareAtPoint([20 0; 30 8], [0; 0]);
[collFlags, ~, collLoc, clearance, bodyCollLoc] = ...
    fcn_Patch_checkStraightCollisions([0; 0; 0; 10], vehicle, twoSquares);
fcn_Patch_plotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle, 0, figNum)
% Its front is level with the closest corner of the second square, x = 28
% or x = 32, and it stays between y = -1 and y = 1
assert(fcn_INTERNAL_hasBox(figNum, [28-5.3 28 -1 1]) || fcn_INTERNAL_hasBox(figNum, [32-5.3 32 -1 1]));

%% FAST cases: figures start with 8
% None: this function only plots, so it has no fast mode.

%% BUG cases

%% BUG B006: flags given as a column, as the header says
% This stopped with an index error when there was more than one object
figNum = 90001;
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
twoSquares = fcn_Patch_fillSquareAtPoint([20 0; 30 8], [0; 0]);
[collFlags, ~, collLoc, clearance, bodyCollLoc] = ...
    fcn_Patch_checkStraightCollisions([0; 0; 0; 10], vehicle, twoSquares);
fcn_Patch_plotStraightCollisions(collFlags(:), collLoc, clearance(:), bodyCollLoc, vehicle, 0, figNum)
assert(fcn_INTERNAL_hasBox(figNum, [12.7 18 -1 1]));


%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_Patch_fillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
[collFlags,~,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions([0;0;0;10],vehicle,onePatch); fcn_Patch_plotStraightCollisions(collFlags,collLoc,clearance,bodyCollLoc,vehicle,0,[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% Fail conditions
if 1==0
    %% FAIL 1: no heading
    fcn_Patch_plotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle)
end

%% Functions follow
function isThere = fcn_INTERNAL_hasBox(figNum, expectedLimits)
% True if a blue outline in the figure has these limits: [xMin xMax yMin yMax]
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
allLines = findall(fh,'Type','line','LineStyle','-','Color',[0 0 1]);
isThere = false;
for ith_line = 1:numel(allLines)
    lineX = allLines(ith_line).XData;
    lineY = allLines(ith_line).YData;
    if max(abs([min(lineX) max(lineX) min(lineY) max(lineY)] - expectedLimits))<1e-6
        isThere = true;
    end
end
end % Ends fcn_INTERNAL_hasBox
