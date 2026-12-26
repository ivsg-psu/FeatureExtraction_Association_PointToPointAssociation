% script_test_fcn_Patch_determineAABB.m
% This is a script to exercise the function:
% fcn_Patch_determineAABB.m

% This script was written on 2022_01_26 by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history
%     2022_01_26
%     -- wrote the code
%     2022_07_19
%     -- added test case with AABB overlap and organised script into
%     sections
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     - added cases with known answers
%     - added case B022

% Clean up the workspace
clearvars

%% Example 1
% Two test patches no overlap
% Create an empty figure ready for spatial plotting
figure(1)
clf         % Clear the figure for a new run of this script
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Create the empty scalar structure for the patches
testPatches = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

% Create a test patch that is orange and very vaguely round
testPatches(1).id = 'bafded';       % Give it a unique identifier
testPatches(1).color = [1 0.6 0.3]; % Set the color to orange
testPatches(1).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
% Add some points
testPatches(1).pointsX = [50.8640552995392; 58.2373271889401; 72.0622119815668; 68.6059907834101; 55.2419354838710];
testPatches(1).pointsY = [74.2335766423358; 66.9343065693431; 72.4817518248175; 85.3284671532847; 88.8321167883212];

% Create a test patch that is gray and very vaguely rectangular
testPatches(2,1).id = 'cefdab';
testPatches(2).color = [0.6 0.6 0.6];
testPatches(2).primitive = 'irregular';
testPatches(2).pointsX = [69.7580645161290; 86.3479262672811; 83.1221198156682; 79.6658986175115; 72.5230414746544; 69.2972350230415];
testPatches(2).pointsY = [8.83211678832116; 20.2189781021898; 28.1021897810219; 24.8905109489051; 21.3868613138686; 17.8832116788321];

testPatches = fcn_Patch_determineAABB(testPatches); % Determine the axis-aligned bounding boxes
[testPatches,hbb] = fcn_Patch_determineAABB(testPatches,1); % Determine and plot the axis-aligned bounding boxes

[h,hpts] = fcn_Patch_plotPatch(testPatches,1);    % Plot the patches with the definition points

%% Example 2
% Two test patches with overlap only for AABB
% Create an empty figure ready for spatial plotting
figure(2)
clf         % Clear the figure for a new run of this script
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Create the empty scalar structure for the patches
testPatches = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

% Create a test patch that is orange and very vaguely round
testPatches(1).id = 'bafded';       % Give it a unique identifier
testPatches(1).color = [1 0.6 0.3]; % Set the color to orange
testPatches(1).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
% Add some points
testPatches(1).pointsX = [50.8640552995392; 58.2373271889401; 72.0622119815668; 68.6059907834101; 55.2419354838710];
testPatches(1).pointsY = [74.2335766423358; 66.9343065693431; 72.4817518248175; 85.3284671532847; 88.8321167883212];

% Create a test patch that is gray and very vaguely rectangular
testPatches(2,1).id = 'cefdab';
testPatches(2).color = [0.6 0.6 0.6];
testPatches(2).primitive = 'irregular';
testPatches(2).pointsX = [69.7580645161290; 86.3479262672811; 83.1221198156682; 79.6658986175115; 72.5230414746544; 69.2972350230415] - 3;
testPatches(2).pointsY = [8.83211678832116; 20.2189781021898; 28.1021897810219; 24.8905109489051; 21.3868613138686; 17.8832116788321] + 40;

testPatches = fcn_Patch_determineAABB(testPatches); % Determine the axis-aligned bounding boxes
[testPatches,hbb] = fcn_Patch_determineAABB(testPatches,2); % Determine and plot the axis-aligned bounding boxes

[h,hpts] = fcn_Patch_plotPatch(testPatches,2);    % Plot the patches with the definition points

%% Example 3
% Two test patches with overlap only for AABB and patches
% Create an empty figure ready for spatial plotting
figure(3)
clf         % Clear the figure for a new run of this script
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Create the empty scalar structure for the patches
testPatches = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

% Create a test patch that is orange and very vaguely round
testPatches(1).id = 'bafded';       % Give it a unique identifier
testPatches(1).color = [1 0.6 0.3]; % Set the color to orange
testPatches(1).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
% Add some points
testPatches(1).pointsX = [50.8640552995392; 58.2373271889401; 72.0622119815668; 68.6059907834101; 55.2419354838710];
testPatches(1).pointsY = [74.2335766423358; 66.9343065693431; 72.4817518248175; 85.3284671532847; 88.8321167883212];

% Create a test patch that is gray and very vaguely rectangular
testPatches(2,1).id = 'cefdab';
testPatches(2).color = [0.6 0.6 0.6];
testPatches(2).primitive = 'irregular';
testPatches(2).pointsX = [69.7580645161290; 86.3479262672811; 83.1221198156682; 79.6658986175115; 72.5230414746544; 69.2972350230415] - 3;
testPatches(2).pointsY = [8.83211678832116; 20.2189781021898; 28.1021897810219; 24.8905109489051; 21.3868613138686; 17.8832116788321] + 60;

testPatches = fcn_Patch_determineAABB(testPatches); % Determine the axis-aligned bounding boxes
[testPatches,hbb] = fcn_Patch_determineAABB(testPatches,3); % Determine and plot the axis-aligned bounding boxes

[h,hpts] = fcn_Patch_plotPatch(testPatches,3);    % Plot the patches with the definition points

%% TEST: boxes with known limits, as [xMin yMin xMax yMax]
knownPatches = struct('aabb',{[];[]},'pointsX',{[1; 4; 2];[-5; 0; -7]},'pointsY',{[5; 3; 9];[2; -1; 0]});
boxedPatches = fcn_Patch_determineAABB(knownPatches);
assert(isequal(boxedPatches(1).aabb,[1 3 4 9]));
assert(isequal(boxedPatches(2).aabb,[-7 -1 0 2]));

%% TEST: only the patch asked for by its index is changed, and its box drawn
knownPatches = struct('aabb',{[];[]},'pointsX',{[1; 4; 2];[-5; 0; -7]},'pointsY',{[5; 3; 9];[2; -1; 0]});
[boxedPatches,boxHandle] = fcn_Patch_determineAABB(knownPatches,4,2);
assert(isempty(boxedPatches(1).aabb));
assert(isequal(boxedPatches(2).aabb,[-7 -1 0 2]));
assert(isscalar(boxHandle));
boxLine = handle(boxHandle);
assert(isequal([min(boxLine.XData) min(boxLine.YData) max(boxLine.XData) max(boxLine.YData)],[-7 -1 0 2]));

%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now means no plot
onePatch = fcn_Patch_fillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
boxedPatch = fcn_Patch_determineAABB(onePatch,[]);
assert(isequal(boxedPatch.aabb,[18 -2 22 2]));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

