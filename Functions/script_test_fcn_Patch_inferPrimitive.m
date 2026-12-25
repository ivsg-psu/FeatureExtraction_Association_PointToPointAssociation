% script_test_fcn_Patch_inferPrimitive.m
% This is a script to exercise the function:
% fcn_Patch_inferPrimitive.m

% This script was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history
%     2022_01_21
%     -- wrote the code

% Clean up the workspace
clearvars
clc

%% BUG B008: no call could run, because two variables were never set
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% Shapes with known answers

% Eight points on a circle with its center at (3,4) and a radius of 2
circleAngles = (0:45:315)';
knownPatch = struct('id','circle','color',[0 0 1],'primitive','irregular','primparams',[],'aabb',[], ...
    'pointsX',3+2*cosd(circleAngles),'pointsY',4+2*sind(circleAngles));
fittedPatch = fcn_Patch_inferPrimitive(knownPatch);
assert(strcmp(fittedPatch.primitive,'circular'));
assert(max(abs(fittedPatch.primparams(:)' - [3 4 2]))<1e-3);

% A long, thin shape is no circle: it stays irregular, with no parameters
thinPatch = knownPatch;
thinPatch.pointsX = [0; 20; 20; 0];
thinPatch.pointsY = [0; 0; 1; 1];
fittedPatch = fcn_Patch_inferPrimitive(thinPatch);
assert(strcmp(fittedPatch.primitive,'irregular'));
assert(isempty(fittedPatch.primparams));

% With a figure, only the circle gets a curve; and only the patch asked for
% by its index is changed
[fittedPatches, curveHandles] = fcn_Patch_inferPrimitive([thinPatch; knownPatch],7);
assert(isnan(curveHandles(1)) && isgraphics(curveHandles(2)));
assert(strcmp(fittedPatches(2).primitive,'circular'));
fittedPatches = fcn_Patch_inferPrimitive([knownPatch; knownPatch],7,2);
assert(strcmp(fittedPatches(1).primitive,'irregular'));
assert(strcmp(fittedPatches(2).primitive,'circular'));

%% Calls with the sample shapes
% Create the empty scalar structure for the patches
testPatches = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

% Create a test patch that is orange and very vaguely round
testPatches(1).id = 'bafded';       % Give it a unique identifier
testPatches(1).color = [1 0.6 0.3]; % Set the color to a shade of orange
testPatches(1).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
% Add some points
testPatches(1).pointsX = [50.8640552995392; 58.2373271889401; 72.0622119815668; 68.6059907834101; 55.2419354838710];
testPatches(1).pointsY = [74.2335766423358; 66.9343065693431; 72.4817518248175; 85.3284671532847; 88.8321167883212];

% Create a test patch that is gray and very vaguely rectangular
testPatches(2,1).id = 'cefdab';       % Give it a unique identifier
testPatches(2).color = [0.6 0.6 0.6]; % Set the color to a shade of gray
testPatches(2).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
% Add some points
testPatches(2).pointsX = [69.7580645161290; 86.3479262672811; 83.1221198156682; 79.6658986175115; 72.5230414746544; 69.2972350230415];
testPatches(2).pointsY = [8.83211678832116; 20.2189781021898; 28.1021897810219; 24.8905109489051; 21.3868613138686; 17.8832116788321];

% Make some copies of the patch object to test different calls to
% inferPrimitive()
testPatches2 = testPatches;
testPatches3 = [testPatches; testPatches];

%% Find the best fit primitives to each patch, using different calls

% Find the best fit for all of the objects in the array of patches
fprintf('Before call A to inferPrimitive, testPatches.primitive and testPatches.primparams are:\n');
testPatches.primitive
testPatches.primparams
testPatches = fcn_Patch_inferPrimitive(testPatches2);
fprintf('After call A to inferPrimitive, testPatches.primitive and testPatches.primparams are:\n');
testPatches.primitive
testPatches.primparams

% Create an empty figure ready for spatial plotting
figure(5)
clf         % Clear the figure for a new run of this script
hold on     % Turn on hold to plot patches, points, and fits
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Plot the relevant patch before the fit, for reference
[h5,hpts5] = fcn_Patch_plotPatch(testPatches2,5);    % Plot the patches with the definition points

% Find the best fit for all of the objects in the array of patches and plot
fprintf('Before call B to inferPrimitive, testPatches2.primitive and testPatches2.primparams are:\n');
testPatches2.primitive
testPatches2.primparams
testPatches2 = fcn_Patch_inferPrimitive(testPatches2,5);
fprintf('After call B to inferPrimitive, testPatches2.primitive and testPatches2.primparams are:\n');
testPatches2.primitive
testPatches2.primparams


% Find the best fit for the third object in the array of patches (without plotting)
fprintf('Before call C to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams
testPatches3(3) = fcn_Patch_inferPrimitive(testPatches3(3));
fprintf('After call C to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams

% Create an empty figure ready for spatial plotting
figure(6)
clf         % Clear the figure for a new run of this script
hold on     % Turn on hold to plot patches, points, and fits
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Plot the relevant patch before the fit, for reference
[h6,hpts6] = fcn_Patch_plotPatch(testPatches3(2),6);    % Plot the patches with the definition points

% Find the best fit for the second object in the array of patches and plot it
fprintf('Before call D to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams
testPatches3(2) = fcn_Patch_inferPrimitive(testPatches3(2),6);
fprintf('After call D to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams