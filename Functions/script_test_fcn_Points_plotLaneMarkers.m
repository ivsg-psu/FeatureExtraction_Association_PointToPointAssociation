% script_test_fcn_Points_plotLaneMarkers.m
% This is a script to exercise the function:
% fcn_Points_plotLaneMarkers.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Points_plotLaneMarkers
%   % * First write of the script

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: lane markers beside a straight path
figNum = 10001;

lanePath = [0 0; 10 0; 20 0]; % the path's [X Y] points (m), here along the x axis

fcn_Points_plotLaneMarkers(lanePath, figNum)

% The markers of a path along y = 0 are at y = 1.85 and y = -1.85
assert(fcn_INTERNAL_hasLine(figNum, lanePath));
assert(fcn_INTERNAL_hasLine(figNum, lanePath + [0 1.85]));
assert(fcn_INTERNAL_hasLine(figNum, lanePath - [0 1.85]));

%% TEST cases: figures start with 2

%% TEST 20001: a path along the y axis has its markers left and right
figNum = 20001;
lanePath = [0 0; 0 10; 0 20];
fcn_Points_plotLaneMarkers(lanePath, figNum)
assert(fcn_INTERNAL_hasLine(figNum, lanePath + [1.85 0]));
assert(fcn_INTERNAL_hasLine(figNum, lanePath - [1.85 0]));

%% FAST cases: figures start with 8
% None: this function only plots, so it has no fast mode.

%% BUG cases

%% BUG B005: stopped with an error with the 2026 release of PathClass
% DEMO 10001 and TEST 20001 fail if this comes back.

%% Fail conditions
if 1==0
    %% FAIL 1: no figure number
    fcn_Points_plotLaneMarkers(lanePath)
end

%% Functions follow
function isThere = fcn_INTERNAL_hasLine(figNum, expectedXY)
% True if the figure holds a line through exactly these points
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
allLines = findall(fh,'Type','line');
isThere = false;
for ith_line = 1:numel(allLines)
    lineXY = [allLines(ith_line).XData(:) allLines(ith_line).YData(:)];
    if isequal(size(lineXY),size(expectedXY)) && max(abs(lineXY - expectedXY),[],'all')<1e-6
        isThere = true;
    end
end
end % Ends fcn_INTERNAL_hasLine
