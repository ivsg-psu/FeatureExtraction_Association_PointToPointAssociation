%% script_demo_PointToPointAssociation_followPath
% Demo: a vehicle drives along a path. At each place it compares the map's
% points ahead of it with the points it sees there, and says how well they
% agree.
%
% How to run: first run script_demo_PointToPointAssociation from the repo
% root (it puts this repo's folders on the path), then either choose this
% demo from its menu, or type:
%       script_demo_PointToPointAssociation_followPath
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_PointToPointAssociation_followPath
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
% - First write of the script, from script_AssociatePointsIncremental (by
%   % C. Beal), which script_demo_PointToPointAssociation used to run. The
%   % pairing is now done by fcn_Points_pairXYdata.

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2;    % how long each still step shows while playing
secondsPerFrame = 0.4; % how long each place along the drive shows
searchRadius = 10;     % how far ahead the vehicle looks (m)

%% Check that this repo is set up
if ~exist('fcn_Points_pairXYdata','file') || ~exist('fcn_PointToPointAssociation_demoPanels','file')
	error('Run script_demo_PointToPointAssociation first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: match map points to seen points along a drive', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
vehicleData = load('testDatasetVehicle.mat'); % from the Data folder
mapXY = vehicleData.xyData{1};   % the points on the map
seenXY = vehicleData.xyData{2};  % the points the vehicle sees
driveXY = vehicleData.xyData{3}; % the places the vehicle drives through
numPlaces = size(driveXY,1);

placeResults = repmat(struct('Heading',0,'MapAhead',[],'SeenAhead',[],'PairedXY',zeros(0,4),'NumMatches',0,'ErrRMS',NaN), numPlaces, 1);
for ith_place = 1:numPlaces
	% The direction of travel: from the last place to this one
	fromPlace = max(ith_place-1,1);
	travelVector = driveXY(fromPlace+1,:) - driveXY(fromPlace,:);

	% The points within the radius that are not behind the vehicle
	mapAhead = fcn_INTERNAL_pointsAhead(mapXY, driveXY(ith_place,:), travelVector, searchRadius);
	seenAhead = fcn_INTERNAL_pointsAhead(seenXY, driveXY(ith_place,:), travelVector, searchRadius);

	placeResults(ith_place).Heading = atan2(travelVector(2), travelVector(1));
	placeResults(ith_place).MapAhead = mapAhead;
	placeResults(ith_place).SeenAhead = seenAhead;
	if ~isempty(mapAhead) && ~isempty(seenAhead)
		[pairedXY, numMatches] = fcn_Points_pairXYdata(mapAhead, seenAhead);
		placeResults(ith_place).PairedXY = pairedXY(1:numMatches,:);
		placeResults(ith_place).NumMatches = numMatches;
		placeResults(ith_place).ErrRMS = fcn_Points_calcPairStatistics(pairedXY(1:numMatches,:));
	end
end
allRMS = [placeResults.ErrRMS];
[worstRMS, worstPlace] = max(allRMS);
driveDistance = [0; cumsum(vecnorm(diff(driveXY),2,2))];

sceneData.MapXY = mapXY;
sceneData.SeenXY = seenXY;
sceneData.DriveXY = driveXY;
sceneData.DriveDistance = driveDistance;
sceneData.SearchRadius = searchRadius;
sceneData.PlaceResults = placeResults;
sceneData.AllRMS = allRMS;
sceneData.WorstPlace = worstPlace;

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): while driving, check how well what the vehicle sees agrees with its map'}, ...
	1, secondsPerStep, [], drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): %.0f map points, %.0f seen points, and %.0f places along the drive', ...
	size(mapXY,1), size(seenXY,1), numPlaces)}, ...
	1, secondsPerStep, [], drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: at each place, pair the map and seen points in the half circle %.0f m ahead (blue tick: the worst place)', searchRadius)}, ...
	numPlaces, secondsPerFrame, worstPlace, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4 (summary): the RMS distance between partners is %.2f m on average, and %.2f m at worst, %.0f m along the drive.', ...
	mean(allRMS,'omitnan'), worstRMS, driveDistance(worstPlace)); ...
	'Notice: one number per place shows where on the drive the map and the seen points agree least.'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, [], drawStage(4))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_followPath', StartPanel=startPanel);


%% Functions follow

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, marks, drawFunction)
% One panel, with the fields fcn_PointToPointAssociation_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.Marks = marks;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_pointsAhead
function pointsAhead = fcn_INTERNAL_pointsAhead(allXY, placeXY, travelVector, searchRadius)
% The points within the radius of a place that are not behind it. A point is
% behind when its direction from the place is against the direction of
% travel: their dot product is negative.
fromPlace = allXY - placeXY;
isAhead = vecnorm(fromPlace,2,2)<=searchRadius & fromPlace*travelVector'>=0;
pointsAhead = allXY(isAhead,:);
end % Ends fcn_INTERNAL_pointsAhead

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene of a stage (1 the goal, 2 all the points and the drive, 3
% one place along the drive, 4 the RMS distance along the drive) into
% cleared axes
stepLines = {};
grid(demoAxes,'on');

if 4 == stage
	plot(demoAxes, sceneData.DriveDistance, sceneData.AllRMS, 'b.-', 'MarkerSize', 12, 'DisplayName', 'RMS distance between partners');
	plot(demoAxes, sceneData.DriveDistance(sceneData.WorstPlace), sceneData.AllRMS(sceneData.WorstPlace), 'ro', ...
		'MarkerSize', 11, 'LineWidth', 2, 'DisplayName', 'The worst place');
	xlabel(demoAxes,'Distance along the drive [m]');
	ylabel(demoAxes,'RMS distance [m]');
	legend(demoAxes);
	return;
end

axis(demoAxes,'equal');
xlim(demoAxes,[0 110]);
ylim(demoAxes,[35 100]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if 1 == stage
	return;
end

if 3 == stage
	% The half circle the vehicle looks into
	thisPlace = sceneData.PlaceResults(stepIndex);
	placeXY = sceneData.DriveXY(stepIndex,:);
	arcAngles = thisPlace.Heading + linspace(-pi/2,pi/2,61);
	patch(demoAxes, placeXY(1)+sceneData.SearchRadius*cos(arcAngles), placeXY(2)+sceneData.SearchRadius*sin(arcAngles), ...
		[1 0.95 0.6], 'EdgeColor', [0.6 0.6 0.6]);
end

plot(demoAxes, sceneData.DriveXY(:,1), sceneData.DriveXY(:,2), '-', 'Color', [0.5 0.5 0.5], 'DisplayName', 'The drive');
plot(demoAxes, sceneData.MapXY(:,1), sceneData.MapXY(:,2), 'bo', 'DisplayName', 'Map points');
plot(demoAxes, sceneData.SeenXY(:,1), sceneData.SeenXY(:,2), 'ro', 'DisplayName', 'Seen points');

if 2 == stage
	legend(demoAxes);
	return;
end

% The points compared at this place, filled, and a line for each pair. No
% legend here: it would slow every frame of the animation.
if ~isempty(thisPlace.MapAhead)
	plot(demoAxes, thisPlace.MapAhead(:,1), thisPlace.MapAhead(:,2), 'bo', 'MarkerFaceColor', 'b');
end
if ~isempty(thisPlace.SeenAhead)
	plot(demoAxes, thisPlace.SeenAhead(:,1), thisPlace.SeenAhead(:,2), 'ro', 'MarkerFaceColor', 'r');
end
numMatches = thisPlace.NumMatches;
lineX = [thisPlace.PairedXY(:,[1 3]) nan(numMatches,1)]';
lineY = [thisPlace.PairedXY(:,[2 4]) nan(numMatches,1)]';
plot(demoAxes, lineX(:), lineY(:), 'k-', 'LineWidth', 2);
plot(demoAxes, placeXY(1), placeXY(2), 'kd', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
if numMatches > 0
	stepLines = {sprintf('%.0f map points and %.0f seen points ahead: %.0f pairs, RMS distance %.2f m', ...
		size(thisPlace.MapAhead,1), size(thisPlace.SeenAhead,1), numMatches, thisPlace.ErrRMS)};
else
	stepLines = {'No points to pair here'};
end
end % Ends fcn_INTERNAL_drawScene
