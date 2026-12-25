%% script_demo_PointToPointAssociation_pairPoints
% Demo: pair the points of two sets, and see what the largest allowed
% distance between partners does.
%
% How to run: first run script_demo_PointToPointAssociation from the repo
% root (it puts this repo's folders on the path), then either choose this
% demo from its menu, or type:
%       script_demo_PointToPointAssociation_pairPoints
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_PointToPointAssociation_pairPoints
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
% - First write of the script, from the pairing examples that were in
%   % script_demo_PointToPointAssociation

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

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
goalText = sprintf('%s: pair the points of two sets, within a chosen distance', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
vehicleData = load('testDatasetVehicle.mat'); % from the Data folder
setA = vehicleData.xyData{1};
setB = vehicleData.xyData{2};

pairRadii = [1 3]; % the largest distances to allow between partners (m)
pairResults = cell(1,2);
for ith_radius = 1:2
	[pairedXY, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(setA, setB, pairRadii(ith_radius));
	[errRMS, ~, meanShift] = fcn_Points_calcPairStatistics(pairedXY(1:numMatches,:));
	pairResults{ith_radius} = struct('PairedXY', pairedXY, 'NumMatches', numMatches, ...
		'NonMatchesA', nonMatchesA, 'NonMatchesB', nonMatchesB, 'ErrRMS', errRMS, 'MeanShift', meanShift);
end

sceneData.SetA = setA;
sceneData.SetB = setB;
sceneData.PairResults = pairResults;

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): find which point of set B is the same object as each point of set A'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): set A has %.0f points, set B has %.0f', size(setA,1), size(setB,1)); ...
	'Two points are partners when each is the closest one to the other'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: partners at most %.0f m apart: %.0f pairs', pairRadii(1), pairResults{1}.NumMatches)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: left without a partner: %.0f points of set A, %.0f of set B', ...
	pairResults{1}.NonMatchesA, pairResults{1}.NonMatchesB)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: partners up to %.0f m apart: %.0f pairs; left over: %.0f of set A, %.0f of set B', ...
	pairRadii(2), pairResults{2}.NumMatches, pairResults{2}.NonMatchesA, pairResults{2}.NonMatchesB)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): from %.0f m to %.0f m, the pairs go from %.0f to %.0f, and their RMS distance from %.2f to %.2f m.', ...
	pairRadii(1), pairRadii(2), pairResults{1}.NumMatches, pairResults{2}.NumMatches, pairResults{1}.ErrRMS, pairResults{2}.ErrRMS); ...
	'Notice: a larger distance finds more pairs, but the added ones fit less well.'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_pairPoints', StartPanel=startPanel);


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
% Draws the scene of a stage (1 the goal, 2 the two sets, 3 the pairs
% within the smaller distance, 4 also the points left over, 5 the same for
% the larger distance) into cleared axes
stepLines = {};
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes,[0 105]);
ylim(demoAxes,[38 95]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');

if stage >= 3
	thisResult = sceneData.PairResults{1 + (5==stage)};
	numMatches = thisResult.NumMatches;
	pairedXY = thisResult.PairedXY;
	% The NaN row between pairs lifts the pen, so all the lines are one
	% object with one legend entry
	lineX = [pairedXY(1:numMatches,[1 3]) nan(numMatches,1)]';
	lineY = [pairedXY(1:numMatches,[2 4]) nan(numMatches,1)]';
	pairLines = plot(demoAxes, lineX(:), lineY(:), 'k-', 'LineWidth', 1.5, 'DisplayName', 'Pairs');
end
if stage >= 2
	plot(demoAxes, sceneData.SetA(:,1), sceneData.SetA(:,2), 'b.', 'MarkerSize', 9, 'DisplayName', 'Set A');
	plot(demoAxes, sceneData.SetB(:,1), sceneData.SetB(:,2), 'r.', 'MarkerSize', 9, 'DisplayName', 'Set B');
end
if stage >= 3
	uistack(pairLines, 'top'); % the pairs are short, so they go above the dots
end
if stage >= 4
	% The rows after the pairs: first the points of A left over, then of B
	leftoverXY = [pairedXY(numMatches+(1:thisResult.NonMatchesA),1:2); ...
		pairedXY(numMatches+thisResult.NonMatchesA+(1:thisResult.NonMatchesB),3:4)];
	plot(demoAxes, leftoverXY(:,1), leftoverXY(:,2), 'o', 'Color', [0 0.5 0], 'MarkerSize', 11, 'LineWidth', 1.5, ...
		'DisplayName', 'Without a partner');
end
if stage >= 2
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene
