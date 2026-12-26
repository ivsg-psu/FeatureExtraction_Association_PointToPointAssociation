%% script_demo_PointToPointAssociation_constructionSite
% Demo: a vehicle drives through a construction zone of 59 barrels, a
% layout that was also tested on a real road. The straight collision check
% looks ahead all the way. Then the barrels, as seen, are paired with a map
% of where they should be, which finds the one that was moved.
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
%   % (now in the Archive folder). The barrels are in the same places.
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The vehicle drives through the whole zone, instead of past one straight
%   % row of barrels
% - The road is drawn as pavement with painted lines, and at true scale
% - A red arrow points at the barrel that was moved

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;     % how long each still step shows while playing
vehicleSpeed = 11.2;    % the speed of the vehicle (m/s): 25 miles per hour
metersPerFrame = 3;     % how far the vehicle drives between two pictures (m)
lookAhead = 60;         % how far ahead the collision check looks (m)
seenError = 0.1;        % how far, at most, a seen barrel is from its place on the map (m)
movedBarrel = 10;       % the barrel that somebody moved
movedDistance = 5;      % how far it was moved along the road (m)
maxPairDistance = 1;    % barrels farther apart than this are not partners (m)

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
goalText = sprintf('%s: drive through a construction zone, then check its barrels against a map', demoLabel);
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

% The zone: where the barrels are on the map, and the road around them
[mapXY, road] = fcn_INTERNAL_makeZone;
numBarrels = size(mapXY,1);
barrels = fcn_Patch_fillBarrelAtPoint(mapXY, 2*pi*rand(numBarrels,1));
barrels = barrels(1:numBarrels); % the outlines come first, then the details on top of each barrel

vehicle.df = 3.0;  % distance from the CG to the front bumper (m)
vehicle.dr = 1.9;  % distance from the CG to the rear bumper (m)
vehicle.w  = 1.8;  % body width (m)

% The drive: the barrels close the vehicle's lane, so it moves one lane to
% the left, and later back again
driveX = (0:metersPerFrame:366)';
[driveY, driveHeading] = fcn_INTERNAL_followLanes(driveX, road);
numFrames = numel(driveX);

% At each place: how close is the nearest barrel, and if the driver went
% straight on from here, which barrel would be hit, and when?
nearestDistance = nan(numFrames,1);
timeToHit = nan(numFrames,1);
hitXY = nan(numFrames,2);
for ith_frame = 1:numFrames
	state = [driveX(ith_frame); driveY(ith_frame); driveHeading(ith_frame); vehicleSpeed]; % x (m), y (m), heading (rad), speed (m/s)
	nearestDistance(ith_frame) = fcn_INTERNAL_distanceToVehicle(barrels, vehicle, state);

	isAhead = mapXY(:,1)>driveX(ith_frame) & mapXY(:,1)<driveX(ith_frame)+lookAhead;
	if any(isAhead)
		[flags, times, locations] = fcn_Patch_checkStraightCollisions(state, vehicle, barrels(isAhead));
		times(flags==0) = inf;
		[firstTime, firstBarrel] = min(times);
		if isfinite(firstTime)
			timeToHit(ith_frame) = firstTime;
			hitXY(ith_frame,:) = locations(firstBarrel,:);
		end
	end
end
[smallestTime, smallestFrame] = min(timeToHit);

% A driver who never leaves the first lane
stayState = [0; driveY(1); 0; vehicleSpeed];
[stayFlags, stayTimes, stayLocations] = fcn_Patch_checkStraightCollisions(stayState, vehicle, barrels);
stayTimes(stayFlags==0) = inf;
[stayTime, stayBarrel] = min(stayTimes);

% The barrels as they are seen, against the map
seenXY = fcn_Points_addRadialNoise({mapXY}, seenError);
seenXY = seenXY{1};
seenXY(movedBarrel,1) = seenXY(movedBarrel,1) + movedDistance;
[pairedXY, numMatches, numMapOnly, numSeenOnly] = fcn_Points_pairXYdata(mapXY, seenXY, maxPairDistance);
pairedXY = pairedXY(1:numMatches,:);
errRMS = fcn_Points_calcPairStatistics(pairedXY);

rng(randomStateBefore);

sceneData.Barrels = barrels;
sceneData.MapXY = mapXY;
sceneData.Road = road;
sceneData.Vehicle = vehicle;
sceneData.DriveXY = [driveX driveY];
sceneData.DriveHeading = driveHeading;
sceneData.NearestDistance = nearestDistance;
sceneData.TimeToHit = timeToHit;
sceneData.HitXY = hitXY;
sceneData.LookAhead = lookAhead;
sceneData.StayXY = [stayTime*vehicleSpeed driveY(1)];
sceneData.StayHitXY = stayLocations(stayBarrel,:);
sceneData.SeenXY = seenXY;
sceneData.MovedBarrel = movedBarrel;
sceneData.MovedDistance = movedDistance;
sceneData.PairedXY = pairedXY;

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): can a vehicle drive through this construction zone, and are the barrels where the map says?'; ...
	sprintf('The road is cut into 4 pieces, from top to bottom, to show all %.0f barrels at true scale.', numBarrels)}, ...
	1, secondsPerStep, [], drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): the barrels close the lane, so the vehicle moves one lane to the left, and later back again (blue)'}, ...
	1, secondsPerStep, [], drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: the drive at %.1f m/s. Red: the barrel it would hit by going straight on (blue tick: the closest call)', vehicleSpeed)}, ...
	numFrames, metersPerFrame/vehicleSpeed, smallestFrame, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: a driver who stays in the first lane hits a barrel after %.1f s, %.0f m down the road', stayTime, stayTime*vehicleSpeed)}, ...
	1, secondsPerStep, [], drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: the %.0f barrels on the map, and as seen. Somebody moved one of them by %.0f m (red arrow)', numBarrels, movedDistance)}, ...
	1, secondsPerStep, [], drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): %.0f barrels have a partner, %.0f cm away (RMS); %.0f on the map and %.0f seen have none.', ...
	numMatches, 100*errRMS, numMapOnly, numSeenOnly); ...
	sprintf('Notice: the drive never came closer to a barrel than %.2f m. The moved barrel is easy to miss by eye, but not for the check.', min(nearestDistance)); ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, [], drawStage(6))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_constructionSite', StartPanel=startPanel);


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

%% fcn_INTERNAL_makeZone
function [mapXY, road] = fcn_INTERNAL_makeZone
% The barrels of the construction zone, 59 in all, in rows along the road
% and slanted lines across a lane; and the painted lines of the road
feet = 0.3048;                 % one foot, in m
laneWidth = 11*feet;           % the width of a lane
middleY = 0.1 + laneWidth;     % the line between the two lanes that are used
topY    = 0.1 + 2*laneWidth;   % the line above them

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

road.SolidY  = [0.1-laneWidth 0.1 11.1]; % the painted lines without gaps
road.DashedY = [middleY topY];           % the painted lines with gaps
road.DashLength = 10*feet;               % a painted dash
road.GapLength  = 20*feet;               % the gap after it
road.LineWidth  = 0.5*feet;              % how wide the paint is
road.FirstLaneY  = 0.1 + laneWidth/2;    % the middle of the lane the vehicle starts in
road.SecondLaneY = middleY + laneWidth/2; % the middle of the lane to its left
end % Ends fcn_INTERNAL_makeZone

%% fcn_INTERNAL_followLanes
function [driveY, driveHeading] = fcn_INTERNAL_followLanes(driveX, road)
% The path through the zone: one lane to the left between x = 35 and 75 m,
% and back between x = 205 and 238 m. Each change follows half a wave of a
% cosine, so it starts and ends along the road
leftStart = 35;   leftEnd = 75;
rightStart = 205; rightEnd = 238;
laneChange = road.SecondLaneY - road.FirstLaneY;

partLeft  = min(max((driveX-leftStart)/(leftEnd-leftStart),0),1);
partRight = min(max((driveX-rightStart)/(rightEnd-rightStart),0),1);
driveY = road.FirstLaneY + laneChange*((1-cos(pi*partLeft))/2 - (1-cos(pi*partRight))/2);
slope = laneChange*pi/2*(sin(pi*partLeft)/(leftEnd-leftStart) - sin(pi*partRight)/(rightEnd-rightStart));
driveHeading = atan(slope);
end % Ends fcn_INTERNAL_followLanes

%% fcn_INTERNAL_distanceToVehicle
function smallestDistance = fcn_INTERNAL_distanceToVehicle(barrels, vehicle, state)
% From the vehicle's body to the nearest corner of any barrel's outline
cornersXY = [vertcat(barrels.pointsX) vertcat(barrels.pointsY)] - state(1:2)';
heading = state(3);
bodyXY = cornersXY*[cos(heading) -sin(heading); sin(heading) cos(heading)]; % as seen from the vehicle
outsideX = max(max(bodyXY(:,1)-vehicle.df, -vehicle.dr-bodyXY(:,1)),0);
outsideY = max(abs(bodyXY(:,2))-vehicle.w/2,0);
smallestDistance = min(hypot(outsideX,outsideY));
end % Ends fcn_INTERNAL_distanceToVehicle

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene of a stage (1 the zone, 2 the path through it, 3 a moment
% of the drive, 4 the hit in the first lane, 5 the map and the seen barrels,
% 6 how far each seen barrel is from the map) into cleared axes
stepLines = {};
orange = [1 0.5 0];

if 1 == stage || 2 == stage || 5 == stage
	% The whole zone, in 4 pieces below each other, all at true scale. The
	% legend belongs to the main axes, which are hidden behind them
	set(demoAxes,'Visible','off');
	pieceStarts = [-3 91 185 279];
	pieceAxes = gobjects(4,1);
	for ith_piece = 1:4
		pieceAxes(ith_piece) = fcn_INTERNAL_makePiece(demoAxes, ith_piece);
		fcn_INTERNAL_drawRoad(pieceAxes(ith_piece), sceneData.Road, pieceStarts(ith_piece)+[0 94]);
		if 5 == stage
			plot(pieceAxes(ith_piece), sceneData.MapXY(:,1), sceneData.MapXY(:,2), 'o', 'Color', [0 0.9 1], 'MarkerSize', 9, 'LineWidth', 1.5);
			plot(pieceAxes(ith_piece), sceneData.SeenXY(:,1), sceneData.SeenXY(:,2), '.', 'Color', orange, 'MarkerSize', 14);
		else
			if 2 == stage
				plot(pieceAxes(ith_piece), sceneData.DriveXY(:,1), sceneData.DriveXY(:,2), '-', 'Color', [0.2 0.5 1], 'LineWidth', 2.5);
			end
			plot(pieceAxes(ith_piece), sceneData.MapXY(:,1), sceneData.MapXY(:,2), '.', 'Color', orange, 'MarkerSize', 14);
		end
	end
	xlabel(pieceAxes(4),'X, along the road [m]');
	if 5 == stage
		% Point at the moved barrel, in the piece of road it is in
		movedXY = sceneData.SeenXY(sceneData.MovedBarrel,:);
		itsPiece = find(pieceStarts<=movedXY(1),1,'last');
		fcn_INTERNAL_pointAt(pieceAxes(itsPiece), movedXY + [0 0.6], sprintf('moved by %.0f m', sceneData.MovedDistance), 20);
		plot(demoAxes, nan, nan, 'o', 'Color', [0 0.9 1], 'MarkerSize', 9, 'LineWidth', 1.5, 'DisplayName', 'Barrels on the map');
	elseif 2 == stage
		plot(demoAxes, nan, nan, '-', 'Color', [0.2 0.5 1], 'LineWidth', 2.5, 'DisplayName', 'Path of the vehicle');
	end
	barrelNames = {'Barrels','Barrels','','','Barrels as seen'};
	plot(demoAxes, nan, nan, '.', 'Color', orange, 'MarkerSize', 14, 'DisplayName', barrelNames{stage});
	legend(demoAxes);
	return;
end

if 3 == stage || 4 == stage
	% A close look, at true scale, that moves along with the vehicle
	if 3 == stage
		placeXY = sceneData.DriveXY(stepIndex,:);
		heading = sceneData.DriveHeading(stepIndex);
		hitXY = sceneData.HitXY(stepIndex,:);
	else
		placeXY = sceneData.StayXY;
		heading = 0;
		hitXY = sceneData.StayHitXY;
	end
	viewX = placeXY(1) + [-12 38];
	fcn_INTERNAL_drawRoad(demoAxes, sceneData.Road, viewX);
	xlabel(demoAxes,'X, along the road [m]');
	ylabel(demoAxes,'Y [m]');
	patch(demoAxes, [sceneData.Barrels.pointsX], [sceneData.Barrels.pointsY], orange);

	cornersXY = [sceneData.Vehicle.df 1; sceneData.Vehicle.df -1; -sceneData.Vehicle.dr -1; -sceneData.Vehicle.dr 1].*[1 sceneData.Vehicle.w/2];
	cornersXY = placeXY + cornersXY*[cos(heading) sin(heading); -sin(heading) cos(heading)];
	patch(demoAxes, cornersXY(:,1), cornersXY(:,2), [0.6 0.75 1], 'EdgeColor', 'b', 'LineWidth', 1.5);

	if 4 == stage
		fcn_INTERNAL_pointAt(demoAxes, hitXY + [0 0.4], 'hit here', 26);
		return;
	end
	if isnan(hitXY(1))
		aheadText = sprintf('nothing to hit within %.0f m straight ahead', sceneData.LookAhead);
	else
		aheadText = sprintf('straight on, it would hit a barrel in %.1f s', sceneData.TimeToHit(stepIndex));
		frontXY = placeXY + sceneData.Vehicle.df*[cos(heading) sin(heading)];
		plot(demoAxes, [frontXY(1) hitXY(1)], [frontXY(2) hitXY(2)], '-', 'Color', [0.9 0 0], 'LineWidth', 1.5);
		plot(demoAxes, hitXY(1), hitXY(2), 'o', 'Color', [0.9 0 0], 'MarkerSize', 14, 'LineWidth', 2);
	end
	stepLines = {sprintf('At %.0f m: the nearest barrel is %.1f m away; %s', placeXY(1), sceneData.NearestDistance(stepIndex), aheadText)};
	return;
end

% Stage 6: the distance between partners, and the barrel that has none
grid(demoAxes,'on');
distanceApart = 100*vecnorm(sceneData.PairedXY(:,3:4) - sceneData.PairedXY(:,1:2),2,2);
stem(demoAxes, sceneData.PairedXY(:,1), distanceApart, 'b', 'filled', 'MarkerSize', 4, 'DisplayName', 'Barrels with a partner');
xlim(demoAxes,[0 370]);
ylim(demoAxes,[0 1.6*max(distanceApart)]);
fcn_INTERNAL_pointAt(demoAxes, [sceneData.MapXY(sceneData.MovedBarrel,1) 1.05*max(distanceApart)], 'on the map here, but not seen here', 26);
xlabel(demoAxes,'X, along the road [m]');
ylabel(demoAxes,'Distance between partners [cm]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makePiece
function pieceAxes = fcn_INTERNAL_makePiece(demoAxes, ith_piece)
% Axes for one of the 4 pieces of the road, in the place of the main axes.
% The Tag tells fcn_PointToPointAssociation_demoPanels to remove them
plotBox = get(demoAxes,'InnerPosition');
pieceHeight = plotBox(4)/4;
pieceBox = [plotBox(1) plotBox(2)+(4-ith_piece)*pieceHeight plotBox(3) 0.78*pieceHeight];
pieceAxes = axes(ancestor(demoAxes,'figure'), 'Units','normalized', 'PositionConstraint','innerposition', ...
	'InnerPosition',pieceBox, 'Tag','demoPanels_tile');
hold(pieceAxes,'on');
end % Ends fcn_INTERNAL_makePiece

%% fcn_INTERNAL_drawRoad
function fcn_INTERNAL_drawRoad(roadAxes, road, limitsX)
% Pavement with painted lines, at true scale, left out of the legend
edgeY = [min(road.SolidY)-0.6 max(road.SolidY)+0.6];
patch(roadAxes, limitsX([1 2 2 1]), edgeY([1 1 2 2]), [0.45 0.45 0.45], 'EdgeColor', 'none', 'HandleVisibility', 'off');
halfLine = road.LineWidth/2;
for lineY = road.SolidY
	patch(roadAxes, limitsX([1 2 2 1]), lineY+halfLine*[-1 -1 1 1], 'w', 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
% The dashes stay in the same place on the road when the view moves
period = road.DashLength + road.GapLength;
dashStarts = period*(floor(limitsX(1)/period):floor(limitsX(2)/period));
dashEnds = min(dashStarts+road.DashLength, limitsX(2));
dashStarts = max(dashStarts, limitsX(1));
isShown = dashEnds > dashStarts;
dashX = [dashStarts(isShown); dashEnds(isShown); dashEnds(isShown); dashStarts(isShown)];
for lineY = road.DashedY
	dashY = lineY + halfLine*[-1; -1; 1; 1]*ones(1,size(dashX,2));
	patch(roadAxes, dashX, dashY, 'w', 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
axis(roadAxes,'equal');
xlim(roadAxes, limitsX);
ylim(roadAxes, edgeY);
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_pointAt
function fcn_INTERNAL_pointAt(theAxes, tipXY, labelText, arrowSize)
% A red arrow from above, with its tip at a place, and a label beside it
arrowText = text(theAxes, tipXY(1), tipXY(2), '\downarrow', 'Color', [0.9 0 0], 'FontSize', arrowSize, 'FontWeight', 'bold', ...
	'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Margin', 0.5);
arrowExtent = get(arrowText,'Extent');
text(theAxes, arrowExtent(1)+arrowExtent(3), arrowExtent(2)+0.3*arrowExtent(4), labelText, 'Color', [0.8 0 0], 'FontWeight', 'bold', ...
	'FontSize', 9, 'BackgroundColor', 'w', 'Margin', 1, 'VerticalAlignment', 'middle');
end % Ends fcn_INTERNAL_pointAt
