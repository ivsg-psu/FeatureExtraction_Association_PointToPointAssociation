%% script_demo_PointToPointAssociation_measureShift
% Demo: shift a set of points by a known amount, then measure the shift
% from the points alone, once knowing which point is which, and once not.
%
% How to run: first run script_demo_PointToPointAssociation from the repo
% root (it puts this repo's folders on the path), then either choose this
% demo from its menu, or type:
%       script_demo_PointToPointAssociation_measureShift
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_PointToPointAssociation_measureShift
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
% - First write of the script, from the bias and statistics examples that
%   % were in script_demo_PointToPointAssociation

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

%% Check that this repo is set up
if ~exist('fcn_Points_calcPairStatistics','file') || ~exist('fcn_PointToPointAssociation_demoPanels','file')
	error('Run script_demo_PointToPointAssociation first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: shift a set of points, then measure the shift', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
sampleSets = fcn_Points_fillPointSampleSets;
originalXY = sampleSets{1};
trueShift = [-1.2 0.6]; % how far to move every point, [X Y] (m)

% Shift the points. The two pairs of zeros are the mean and the variance of
% random noise, so none is added.
shiftedSets = fcn_Points_adjustPointSetStatistics({originalXY}, trueShift, [0 0], [0 0]);
shiftedXY = shiftedSets{1};

% Measure the shift, knowing which point is which: row by row
[knownRMS, knownVariance, knownShift] = fcn_Points_calcPairStatistics([originalXY shiftedXY]);

% Measure it again, without knowing: pair the closest points first
[pairedXY, numMatches] = fcn_Points_pairXYdata(originalXY, shiftedXY);
[pairedRMS, pairedVariance, pairedShift] = fcn_Points_calcPairStatistics(pairedXY(1:numMatches,:));

sceneData.OriginalXY = originalXY;
sceneData.ShiftedXY = shiftedXY;
sceneData.PairedXY = pairedXY(1:numMatches,:);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): two sets hold the same points, but one was moved. How far, and which way?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): sample set 1, %.0f points; the plot shows the middle part of it', size(originalXY,1))}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: fcn_Points_adjustPointSetStatistics moves every point by (%.1f, %.1f) m', trueShift(1), trueShift(2))}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: if we know which point is which, fcn_Points_calcPairStatistics finds the shift exactly:'; ...
	sprintf('shift (%.2f, %.2f) m, RMS distance %.2f m, variance %.2f m^2', knownShift(1), knownShift(2), knownRMS, knownVariance)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: if we do not know, fcn_Points_pairXYdata pairs the points that are closest to each other:'; ...
	sprintf('%.0f pairs, shift (%.2f, %.2f) m, RMS distance %.2f m, variance %.2f m^2', numMatches, pairedShift(1), pairedShift(2), pairedRMS, pairedVariance)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): the true shift is (%.2f, %.2f) m; from the closest points it is (%.2f, %.2f) m.', ...
	trueShift(1), trueShift(2), pairedShift(1), pairedShift(2)); ...
	fcn_INTERNAL_noticeText(numMatches, size(originalXY,1), pairedVariance); ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_PointToPointAssociation_demoPanels(panels, Goal=goalText, FigureTag='script_demo_PointToPointAssociation_measureShift', StartPanel=startPanel);


%% Functions follow

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_PointToPointAssociation_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_noticeText
function noticeText = fcn_INTERNAL_noticeText(numMatches, numPoints, pairedVariance)
% What to notice, which depends on whether every pair was the right one
if numMatches==numPoints && pairedVariance<1e-9
	noticeText = 'Notice: the shift is small next to the gaps between points, so every point found its own partner.';
else
	noticeText = 'Notice: a variance above 0 is the warning: every point moved the same way, so some pairs are wrong.';
end
end % Ends fcn_INTERNAL_noticeText

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws the scene up to a stage (1 the goal, 2 the original points, 3 the
% moved points, 4 lines between the true pairs, 5 lines between the closest
% pairs) into cleared axes
stepLines = {};
originalXY = sceneData.OriginalXY;
shiftedXY = sceneData.ShiftedXY;
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes,[20 60]); % a part of the set, so the lines between pairs show
ylim(demoAxes,[42 68]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');

if 4 == stage
	fcn_INTERNAL_drawPairs(demoAxes, [originalXY shiftedXY], [0 0.5 0], 'True pairs');
elseif 5 == stage
	fcn_INTERNAL_drawPairs(demoAxes, sceneData.PairedXY, [0.8 0 0], 'Pairs of closest points');
end
if stage >= 2
	plot(demoAxes, originalXY(:,1), originalXY(:,2), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 5, 'DisplayName', 'Original points');
end
if stage >= 3
	plot(demoAxes, shiftedXY(:,1), shiftedXY(:,2), 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 5, 'DisplayName', 'Moved points');
end
if stage >= 2
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawPairs
function fcn_INTERNAL_drawPairs(demoAxes, pairedXY, lineColor, labelText)
% One line from each point to its partner. The NaN row between pairs lifts
% the pen, so all the lines are one object with one legend entry.
numPairs = size(pairedXY,1);
lineX = [pairedXY(:,1) pairedXY(:,3) nan(numPairs,1)]';
lineY = [pairedXY(:,2) pairedXY(:,4) nan(numPairs,1)]';
plot(demoAxes, lineX(:), lineY(:), '-', 'Color', lineColor, 'LineWidth', 2, 'DisplayName', labelText);
end % Ends fcn_INTERNAL_drawPairs
