%% script_demo_PointToPointAssociation_plotSets
% Demo: load this library's sample sets of points, and plot them.
%
% How to run: first run script_demo_PointToPointAssociation from the repo
% root (it puts this repo's folders on the path), then either choose this
% demo from its menu, or type:
%       script_demo_PointToPointAssociation_plotSets
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_PointToPointAssociation_plotSets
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
% - First write of the script, from the plotting examples that were in
%   % script_demo_PointToPointAssociation

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

%% Check that this repo is set up
if ~exist('fcn_Points_plotSetsXY','file') || ~exist('fcn_PointToPointAssociation_demoPanels','file')
	error('Run script_demo_PointToPointAssociation first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: load sets of points, and plot them', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% A cell array with one N x 2 matrix, [X Y], per set
sampleSets = fcn_Points_fillPointSampleSets;
numSets = numel(sampleSets);

sceneData.SampleSets = sampleSets;

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): plot several sets of (X,Y) points in one figure'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): fcn_Points_fillPointSampleSets gives %.0f sample sets, each a matrix with one [X Y] row per point', numSets)}, ...
	numSets, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: fcn_Points_plotSetsXY plots all of them in one call, each set in its own color'}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4 (summary): %.0f sets, with %s points.', numSets, ...
	strjoin(cellfun(@(oneSet) sprintf('%.0f',size(oneSet,1)), sampleSets, 'UniformOutput', false), ', ')); ...
	'Notice: sets 1 and 2 lie close together, but not on top of each other. The pairing demo matches such sets point by point.'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(3))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_plotSets', StartPanel=startPanel);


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
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene of a stage (1 the goal, 2 one set at a time, 3 all of
% them in one call) into cleared axes
stepLines = {};
sampleSets = sceneData.SampleSets;
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes,[0 105]);
ylim(demoAxes,[35 100]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');

if 2 == stage
	oneSet = sampleSets{stepIndex};
	plot(demoAxes, oneSet(:,1), oneSet(:,2), 'o', 'DisplayName', sprintf('Set %.0f', stepIndex));
	text(demoAxes, oneSet(1,1)+2, oneSet(1,2)+3, 'Start');
	stepLines = {sprintf('Set %.0f has %.0f points', stepIndex, size(oneSet,1))};
elseif 3 == stage
	% The library's function plots into the current axes of the figure it is
	% given, so the demo's axes are made current first
	demoFigure = ancestor(demoAxes,'figure');
	set(demoFigure,'CurrentAxes',demoAxes);
	plottedSets = fcn_Points_plotSetsXY(sampleSets, demoFigure);
	for ith_set = 1:numel(sampleSets)
		set(plottedSets(ith_set), 'DisplayName', sprintf('Set %.0f', ith_set));
	end
end
if stage >= 2
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene
