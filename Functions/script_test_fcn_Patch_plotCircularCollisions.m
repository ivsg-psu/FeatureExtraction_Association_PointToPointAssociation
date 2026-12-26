% script_test_fcn_Patch_plotCircularCollisions.m
% This is a script to exercise the function:
% fcn_Patch_plotCircularCollisions.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_plotCircularCollisions
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B022

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: a left turn into two squares
figNum = 10001;

vehicleState = [20; 0; pi/2; 0; 10; 20]; % x (m), y (m), course (rad), body slip (rad), speed (m/s), radius (m, + is a left turn)
vehicle.df = 3.5;                        % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;                        % distance from the CG to the rear bumper (m)
vehicle.w  = 2;                          % body width (m)
timeHorizon = 3;                         % the time the path is drawn for (s)
twoSquares = fcn_Patch_fillSquareAtPoint([0 20; -20 0], [0; 0]); % both on the circle

[collFlags, ~, collAngle, collLoc] = fcn_Patch_checkCollisions(vehicleState, vehicle, twoSquares);

fcn_Patch_plotCircularCollisions(vehicleState, vehicle, twoSquares, collAngle, collLoc, timeHorizon, figNum)

assert(isequal(collFlags(:),[1;1]));
% The vehicle is drawn at each collision, so each collision point is on the
% edge of one of the two outlines
assert(fcn_INTERNAL_countOutlines(figNum)==2);
assert(fcn_INTERNAL_distanceToOutlines(figNum, collLoc(1,:))<1e-6);
assert(fcn_INTERNAL_distanceToOutlines(figNum, collLoc(2,:))<1e-6);

%% TEST cases: figures start with 2

%% TEST 20001: a right turn, with some body slip
figNum = 20001;
vehicleState = [-20; 0; pi/2; 5*pi/180; 10; -20];
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
timeHorizon = 3;
oneSquare = fcn_Patch_fillSquareAtPoint([0 20], 0);
[collFlags, ~, collAngle, collLoc] = fcn_Patch_checkCollisions(vehicleState, vehicle, oneSquare);
fcn_Patch_plotCircularCollisions(vehicleState, vehicle, oneSquare, collAngle, collLoc, timeHorizon, figNum)
assert(isequal(collFlags,1));
assert(fcn_INTERNAL_distanceToOutlines(figNum, collLoc)<1e-6);

%% FAST cases: figures start with 8
% None: this function only plots, so it has no fast mode.

%% BUG cases

%% BUG B007: patches given as a column
% Only the first object's collision was drawn, with no error message
figNum = 90001;
vehicleState = [20; 0; pi/2; 0; 10; 20];
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
timeHorizon = 3;
twoSquares = fcn_Patch_fillSquareAtPoint([0 20; -20 0], [0; 0]);
[~, ~, collAngle, collLoc] = fcn_Patch_checkCollisions(vehicleState, vehicle, twoSquares(:));
fcn_Patch_plotCircularCollisions(vehicleState, vehicle, twoSquares(:), collAngle, collLoc, timeHorizon, figNum)
assert(fcn_INTERNAL_countOutlines(figNum)==2);


%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_Patch_fillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
[~,~,collAngle,collLoc] = fcn_Patch_checkCollisions([20;0;pi/2;0;10;20],vehicle,onePatch); fcn_Patch_plotCircularCollisions([20;0;pi/2;0;10;20],vehicle,onePatch,collAngle,collLoc,1,[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% Fail conditions
if 1==0
    %% FAIL 1: no time
    fcn_Patch_plotCircularCollisions(vehicleState, vehicle, twoSquares, collAngle, collLoc)
end

%% Functions follow
function outlines = fcn_INTERNAL_getOutlines(figNum)
% The blue outlines of the vehicle in a figure
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
outlines = findall(fh,'Type','line','LineStyle','-','Color',[0 0 1]);
end % Ends fcn_INTERNAL_getOutlines

function numOutlines = fcn_INTERNAL_countOutlines(figNum)
numOutlines = numel(fcn_INTERNAL_getOutlines(figNum));
end % Ends fcn_INTERNAL_countOutlines

function smallestDistance = fcn_INTERNAL_distanceToOutlines(figNum, pointXY)
% How far a point is from the nearest edge of any outline
outlines = fcn_INTERNAL_getOutlines(figNum);
smallestDistance = inf;
for ith_outline = 1:numel(outlines)
    cornersXY = [outlines(ith_outline).XData(:) outlines(ith_outline).YData(:)];
    for ith_edge = 1:size(cornersXY,1)-1
        edgeStart = cornersXY(ith_edge,:);
        edgeVector = cornersXY(ith_edge+1,:) - edgeStart;
        fraction = min(max(dot(pointXY-edgeStart,edgeVector)/dot(edgeVector,edgeVector),0),1);
        smallestDistance = min(smallestDistance, norm(pointXY - edgeStart - fraction*edgeVector));
    end
end
end % Ends fcn_INTERNAL_distanceToOutlines
