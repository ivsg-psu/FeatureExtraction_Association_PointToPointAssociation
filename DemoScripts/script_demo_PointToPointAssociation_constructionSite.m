%% script_demo_PointToPointAssociation_constructionSite
% Demo: a vehicle drives past a row of barrels in a construction zone, and
% the straight collision check says how much room it has. Then the barrels
% of a whole zone, as seen, are paired with a map of where they should be.
%
% How to run: first run script_demo_PointToPointAssociation from the repo
% root (it puts this repo's folders on the path), then either choose this
% demo from its menu, or type:
%       script_demo_PointToPointAssociation_constructionSite
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_PointToPointAssociation_constructionSite
%
% It shows its work as panels in one figure, played by
% fcn_PointToPointAssociation_demoPanels. It prints nothing to the Command
% Window. It ends when the reader presses Close (or q, or Escape) or closes
% the figure.
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.1 (2026-12-22)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write of the script, from script_test_fcn_Patch_construction_site
%   % (now in the Archive folder). The barrels are in the same places. New:
%   % the second drive, and the barrel that was moved.

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3;    % how long each still step shows while playing
secondsPerFrame = 0.3; % how long each moment of the drive shows
sideShift = 1.2;       % how far to the left the second drive is (m)
seenError = 0.1;       % how far, at most, a seen barrel is from its place on the map (m)
movedBarrel = 10;      % the barrel that somebody moved
movedDistance = 5;     % how far it was moved along the road (m)
maxPairDistance = 1;   % barrels farther apart than this are not partners (m)

%% Check that this repo is set up
if ~exist('fcn_Patch_checkStraightCollisions','file') || ~exist('fcn_PointToPointAssociation_demoPanels','file')
	error('Run script_demo_PointToPointAssociation first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: drive past the barrels of a construction zone, then check them against a map', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The same random numbers every time, so the numbers in the explanation file
% stay true; the reader's own random numbers go on as before
randomStateBefore = rng(1);

% Part 1: a row of 18 barrels, 18.5 m apart, beside the vehicle's lane
rowXY = [50 + 18.5*(0:17)', 7.5*ones(18,1)];
numRow = size(rowXY,1);
rowBarrels = fcn_Patch_fillBarrelAtPoint(rowXY, 2*pi*rand(numRow,1));
rowBarrels = rowBarrels(1:numRow); % the outlines come first, then the details on top of each barrel

vehicle.df = 3.0;                  % distance from the CG to the front bumper (m)
vehicle.dr = 1.9;                  % distance from the CG to the rear bumper (m)
vehicle.w  = 1.8;                  % body width (m)
vehicleState = [0; 5.55; 0; 25];   % x (m), y (m), heading (rad), speed (m/s)
[~, passTime, ~, clearance] = fcn_Patch_checkStraightCollisions(vehicleState, vehicle, rowBarrels);

% The same drive, a little to the left
shiftedState = vehicleState + [0; sideShift; 0; 0];
[shiftedFlags, shiftedTime, shiftedLocation] = fcn_Patch_checkStraightCollisions(shiftedState, vehicle, rowBarrels);
[hitTime, hitBarrel] = min(shiftedTime);

% Part 2: the map of a whole zone, and the barrels as they are seen
[mapXY, laneLinesY] = fcn_INTERNAL_makeZone;
seenXY = fcn_Points_addRadialNoise({mapXY}, seenError);
seenXY = seenXY{1};
seenXY(movedBarrel,1) = seenXY(movedBarrel,1) + movedDistance;
[pairedXY, numMatches, numMapOnly, numSeenOnly] = fcn_Points_pairXYdata(mapXY, seenXY, maxPairDistance);
pairedXY = pairedXY(1:numMatches,:);
errRMS = fcn_Points_calcPairStatistics(pairedXY);

rng(randomStateBefore);

sceneData.RowBarrels = rowBarrels;
sceneData.RowXY = rowXY;
sceneData.Vehicle = vehicle;
sceneData.VehicleState = vehicleState;
sceneData.PassTime = passTime;
sceneData.Clearance = clearance;
sceneData.ShiftedState = shiftedState;
sceneData.HitTime = hitTime;
sceneData.HitXY = shiftedLocation(hitBarrel,:);
sceneData.FrameTimes = linspace(0, max(passTime)+0.5, 60);
sceneData.MapXY = mapXY;
sceneData.SeenXY = seenXY;
sceneData.MovedBarrel = movedBarrel;
sceneData.LaneLinesY = laneLinesY;
sceneData.PairedXY = pairedXY;

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): does the vehicle fit past the barrels, and are the barrels where the map says?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): %.0f barrels in a row beside the lane, and the path of the vehicle (Y is stretched)', numRow)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: at %.0f m/s, the vehicle passes every barrel with at least %.2f m to spare', vehicleState(4), min(clearance))}, ...
	numel(sceneData.FrameTimes), secondsPerFrame, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: %.1f m farther to the left, it would hit %.0f of the %.0f barrels, the first after %.2f s', ...
	sideShift, sum(shiftedFlags), numRow, hitTime)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: the map of a whole zone (%.0f barrels), and the barrels as seen; one was moved (Y is stretched)', size(mapXY,1))}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): %.0f barrels have a partner, %.0f cm away (RMS); %.0f on the map and %.0f seen have none.', ...
	numMatches, 100*errRMS, numMapOnly, numSeenOnly); ...
	'Notice: the barrel that was moved stands out, since no seen barrel is near its place on the map.'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_constructionSite', StartPanel=startPanel);


%% Functions follow

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_PointToPointAssociation_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_makeZone
function [mapXY, laneLinesY] = fcn_INTERNAL_makeZone
% The barrels of a construction zone, 59 in all, in rows along the road and
% slanted lines across a lane; and the Y values of the lines between lanes
laneWidth = 3.3528;            % 11 feet, in m
middleY = 0.1 + laneWidth;     % the line between the two lanes
topY    = 0.1 + 2*laneWidth;   % the line above them
laneLinesY = [0.1-laneWidth 0.1 middleY topY 11.1];

slantUp      = [ 15.240 +  3.048*(0:5)', middleY + laneWidth*(0:5)'/5];
topRow       = [ 30.480 + 18.288*(1:9)', topY*ones(9,1)];
slantDown    = [210.312 +  4.572*(0:5)', topY - laneWidth*(0:5)'/5];
topRowAfter  = [231.648 + 18.288*(0:3)', topY*ones(4,1)];
lastSlant    = [298.704 +  9.144*(0:6)', topY - laneWidth*(0:6)'/6];
middleRow    = [118.872 + 18.288*(0:5)', middleY*ones(6,1)];
middleSlant  = [210.312 +  3.048*(1:5)', middleY - laneWidth*(1:5)'/5];
longSlant    = [118.872 - 45.720*(1:10)'/11, middleY - 2*laneWidth*(1:10)'/11];
middleRowEnd = [233.172 + 19.304*(1:6)', middleY*ones(6,1)];
mapXY = [slantUp; topRow; slantDown; topRowAfter; lastSlant; middleRow; middleSlant; longSlant; middleRowEnd];
end % Ends fcn_INTERNAL_makeZone

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene of a stage (1 the goal, 2 the row of barrels, 3 a moment
% of the drive, 4 the hit, 5 the map and the seen barrels, 6 how far each
% seen barrel is from the map) into cleared axes
stepLines = {};
grid(demoAxes,'on');
orange = [1 0.65 0];
xlabel(demoAxes,'X, along the road [m]');
ylabel(demoAxes,'Y [m]');

if 1 == stage || 2 == stage
	xlim(demoAxes,[0 400]);
	ylim(demoAxes,[-2 13]);
	fcn_INTERNAL_drawLanes(demoAxes, [0.1 11.1], [3.8 7.5], [0 400]);
	if 2 == stage
		plot(demoAxes, [0 400], sceneData.VehicleState(2)*[1 1], 'b-', 'LineWidth', 2, 'DisplayName', 'Path of the vehicle');
		plot(demoAxes, sceneData.RowXY(:,1), sceneData.RowXY(:,2), 'o', 'Color', 'k', 'MarkerFaceColor', orange, 'DisplayName', 'Barrels');
		legend(demoAxes);
	end
	return;
end

if 3 == stage || 4 == stage
	% A close look, at true scale, that moves along with the vehicle
	if 3 == stage
		timeNow = sceneData.FrameTimes(stepIndex);
		state = sceneData.VehicleState;
	else
		timeNow = sceneData.HitTime;
		state = sceneData.ShiftedState;
	end
	vehicleX = state(1) + state(4)*timeNow;
	axis(demoAxes,'equal');
	xlim(demoAxes, vehicleX + [-10 20]);
	ylim(demoAxes, [-2 13]);
	fcn_INTERNAL_drawLanes(demoAxes, [0.1 11.1], [3.8 7.5], vehicleX + [-10 20]);
	patch(demoAxes, [sceneData.RowBarrels.pointsX], [sceneData.RowBarrels.pointsY], orange);
	cornersX = vehicleX + [-sceneData.Vehicle.dr sceneData.Vehicle.df sceneData.Vehicle.df -sceneData.Vehicle.dr];
	cornersY = state(2) + [-1 -1 1 1]*sceneData.Vehicle.w/2;
	patch(demoAxes, cornersX, cornersY, [0.6 0.75 1], 'EdgeColor', 'b', 'LineWidth', 1.5);
	if 3 == stage
		nextBarrel = find(sceneData.PassTime>=timeNow, 1);
		if isempty(nextBarrel)
			stepLines = {sprintf('%.1f s: past the last barrel', timeNow)};
		else
			stepLines = {sprintf('%.1f s: the next barrel is number %.0f, with %.2f m to spare', timeNow, nextBarrel, sceneData.Clearance(nextBarrel))};
		end
	else
		plot(demoAxes, sceneData.HitXY(1), sceneData.HitXY(2), 'rx', 'MarkerSize', 14, 'LineWidth', 3);
	end
	return;
end

if 5 == stage
	xlim(demoAxes,[0 370]);
	ylim(demoAxes,[-5 13]);
	fcn_INTERNAL_drawLanes(demoAxes, sceneData.LaneLinesY([1 2 5]), sceneData.LaneLinesY([3 4]), [0 370]);
	plot(demoAxes, sceneData.MapXY(:,1), sceneData.MapXY(:,2), 'bo', 'MarkerSize', 9, 'DisplayName', 'Barrels on the map');
	plot(demoAxes, sceneData.SeenXY(:,1), sceneData.SeenXY(:,2), '.', 'Color', orange, 'MarkerSize', 16, 'DisplayName', 'Barrels as seen');
	legend(demoAxes);
	return;
end

% Stage 6: the distance between partners, and the barrel that has none
distanceApart = vecnorm(sceneData.PairedXY(:,3:4) - sceneData.PairedXY(:,1:2),2,2);
stem(demoAxes, sceneData.PairedXY(:,1), 100*distanceApart, 'b', 'filled', 'MarkerSize', 4, 'DisplayName', 'Barrels with a partner');
xline(demoAxes, sceneData.MapXY(sceneData.MovedBarrel,1), 'r--', 'LineWidth', 2, 'DisplayName', 'On the map, but not seen there');
xlim(demoAxes,[0 370]);
ylabel(demoAxes,'Distance between partners [cm]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawLanes
function fcn_INTERNAL_drawLanes(demoAxes, solidY, dashedY, limitsX)
% Lines along the road, left out of the legend
for lineY = solidY
	plot(demoAxes, limitsX, [lineY lineY], 'k-', 'HandleVisibility', 'off');
end
for lineY = dashedY
	plot(demoAxes, limitsX, [lineY lineY], 'k--', 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_drawLanes
