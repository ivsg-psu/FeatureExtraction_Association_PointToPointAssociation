%% script_demo_PointToPointAssociation_addNoise
% Demo: add random noise to points in the two ways the library offers, one
% that never moves a point more than a chosen radius, and one that
% sometimes does.
%
% How to run: first run script_demo_PointToPointAssociation from the repo
% root (it puts this repo's folders on the path), then either choose this
% demo from its menu, or type:
%       script_demo_PointToPointAssociation_addNoise
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_PointToPointAssociation_addNoise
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
% - First write of the script, from the radial noise examples that were in
%   % script_demo_PointToPointAssociation

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

%% Check that this repo is set up
if ~exist('fcn_Points_addRadialNoise','file') || ~exist('fcn_PointToPointAssociation_demoPanels','file')
	error('Run script_demo_PointToPointAssociation first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: add random noise to points, two ways', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
noiseRadius = 0.5; % the radius given to the function (m)
numCopies = 500;   % how many times the same point is moved

% The same random numbers every time, so the demo always looks the same.
% The generator is put back afterward.
randomStateBefore = rng;
rng(1);

% Many copies of one point at (0,0), each moved at random
manyCopies = zeros(numCopies,2);
withinRadius = fcn_Points_addRadialNoise({manyCopies}, noiseRadius, 1); % type 1: never beyond the radius
bellShaped = fcn_Points_addRadialNoise({manyCopies}, noiseRadius, 2);   % type 2: the radius is one standard deviation

% One sample set of points, with noise of type 1
sampleSets = fcn_Points_fillPointSampleSets;
noisySets = fcn_Points_addRadialNoise(sampleSets(1), 1, 1);
rng(randomStateBefore);

farthestWithin = max(vecnorm(withinRadius{1},2,2));
farthestBell = max(vecnorm(bellShaped{1},2,2));
percentBeyond = 100*mean(vecnorm(bellShaped{1},2,2) > noiseRadius);

sceneData.NoiseRadius = noiseRadius;
sceneData.WithinRadius = withinRadius{1};
sceneData.BellShaped = bellShaped{1};
sceneData.OriginalXY = sampleSets{1};
sceneData.NoisyXY = noisySets{1};

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): imitate a sensor that measures each point with a random error'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): one point, and a circle of radius %.1f m around it', noiseRadius)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: noise type 1, %.0f tries. The distance is anything from 0 to %.1f m, all equally likely', numCopies, noiseRadius); ...
	sprintf('The farthest try is %.2f m away: never beyond the circle', farthestWithin)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: noise type 2, %.0f tries. The distance follows a bell curve; the radius is one standard deviation', numCopies); ...
	sprintf('%.0f%% of the tries are beyond the circle, the farthest %.2f m away', percentBeyond, farthestBell)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: a whole set of points, each moved by noise of type 1 with a radius of 1 m'}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6 (summary): type 1 keeps every point within the radius; type 2 lets some go beyond it.'; ...
	'Notice: with type 1 the points crowd near the center, because every distance is equally likely, not every place.'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_addNoise', StartPanel=startPanel);


%% Functions follow

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_PointToPointAssociation_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws the scene of a stage (1 the goal, 2 the point and its circle, 3
% noise of type 1, 4 noise of type 2, 5 a whole set with noise, 6 both
% types together) into cleared axes
stepLines = {};
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');

if 5 == stage
	xlim(demoAxes,[0 60]);
	ylim(demoAxes,[42 95]);
	plot(demoAxes, sceneData.OriginalXY(:,1), sceneData.OriginalXY(:,2), 'bo', 'MarkerFaceColor', 'b', 'DisplayName', 'Original points');
	plot(demoAxes, sceneData.NoisyXY(:,1), sceneData.NoisyXY(:,2), 'r*', 'DisplayName', 'With noise');
	legend(demoAxes);
	return;
end

xlim(demoAxes,[-2 2]);
ylim(demoAxes,[-1.6 1.6]);
if 4 == stage || 6 == stage
	plot(demoAxes, sceneData.BellShaped(:,1), sceneData.BellShaped(:,2), '.', 'Color', [0.5 0.5 0.5], 'DisplayName', 'Noise type 2');
end
if 3 == stage || 6 == stage
	plot(demoAxes, sceneData.WithinRadius(:,1), sceneData.WithinRadius(:,2), '.', 'Color', [0.8 0 0], 'DisplayName', 'Noise type 1');
end
if stage >= 2
	circleAngles = linspace(0,2*pi,181);
	plot(demoAxes, sceneData.NoiseRadius*cos(circleAngles), sceneData.NoiseRadius*sin(circleAngles), 'k-', ...
		'LineWidth', 1.5, 'DisplayName', sprintf('Radius %.1f m', sceneData.NoiseRadius));
	plot(demoAxes, 0, 0, 'bo', 'MarkerFaceColor', 'b', 'DisplayName', 'The point');
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene
