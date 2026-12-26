% script_test_fcn_Patch_inferPrimitive.m
% This is a script to exercise the function:
% fcn_Patch_inferPrimitive.m

% This script was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history
%     2022_01_21
%     -- wrote the code
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     -- added case B008, and shapes with known answers for the rectangle fit
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     - each section can be run on its own
%     - added case B022

% Clean up the workspace
clearvars

% A patch that the sections below use: eight points on a circle with its
% center at (3,4) and a radius of 2. It is made here, before the first
% section, so that every section has it, also when it is run on its own
circleAngles = (0:45:315)';
knownPatch = struct('id','circle','color',[0 0 1],'primitive','irregular','primparams',[],'aabb',[], ...
    'pointsX',3+2*cosd(circleAngles),'pointsY',4+2*sind(circleAngles));

%% BUG B008: no call could run, because two variables were never set
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% Shapes with known answers
fittedPatch = fcn_Patch_inferPrimitive(knownPatch);
assert(strcmp(fittedPatch.primitive,'circular'));
assert(max(abs(fittedPatch.primparams(:)' - [3 4 2]))<1e-3);

% An L is neither a circle nor a rectangle: it stays irregular, with no
% parameters
shapeLPatch = knownPatch;
shapeLPatch.pointsX = [0; 4; 4; 1; 1; 0];
shapeLPatch.pointsY = [0; 0; 1; 1; 4; 4];
fittedPatch = fcn_Patch_inferPrimitive(shapeLPatch);
assert(strcmp(fittedPatch.primitive,'irregular'));
assert(isempty(fittedPatch.primparams));

% With a figure, only a patch whose shape was found gets a curve; and only
% the patch asked for by its index is changed
[fittedPatches, curveHandles] = fcn_Patch_inferPrimitive([shapeLPatch; knownPatch],7);
assert(isnan(curveHandles(1)) && isgraphics(curveHandles(2)));
assert(strcmp(fittedPatches(2).primitive,'circular'));
fittedPatches = fcn_Patch_inferPrimitive([knownPatch; knownPatch],7,2);
assert(strcmp(fittedPatches(1).primitive,'irregular'));
assert(strcmp(fittedPatches(2).primitive,'circular'));

%% TEST: rectangles with known answers, turned at several angles
% The parameters are [xCenter yCenter length width angle], with the angle of
% the longer side in radians, from 0 up to pi
for angleDegrees = [0 30 90 120 179]
    angle = angleDegrees*pi/180;
    rectanglePatch = fcn_INTERNAL_makeRectangle(knownPatch, [50 -20], 6, 2, angle);
    fittedPatch = fcn_Patch_inferPrimitive(rectanglePatch);
    assert(strcmp(fittedPatch.primitive,'rectangular'));
    assert(max(abs(fittedPatch.primparams - [50 -20 6 2 angle]))<1e-6);
    assert(isequal(size(fittedPatch.aabb),[1 4]));
end

% The same, with the points in clockwise order
rectanglePatch.pointsX = flipud(rectanglePatch.pointsX);
rectanglePatch.pointsY = flipud(rectanglePatch.pointsY);
fittedPatch = fcn_Patch_inferPrimitive(rectanglePatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - [50 -20 6 2 angle]))<1e-6);

% The same, with the first point repeated at the end
rectanglePatch.pointsX(end+1) = rectanglePatch.pointsX(1);
rectanglePatch.pointsY(end+1) = rectanglePatch.pointsY(1);
fittedPatch = fcn_Patch_inferPrimitive(rectanglePatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - [50 -20 6 2 angle]))<1e-6);

% A long, thin rectangle
thinPatch = fcn_INTERNAL_makeRectangle(knownPatch, [10 0.5], 20, 1, 0);
fittedPatch = fcn_Patch_inferPrimitive(thinPatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - [10 0.5 20 1 0]))<1e-6);

%% TEST: a square is a rectangle, though its corners also lie on a circle
% Either side of a square can be called its length, so the angle is only
% known up to a quarter turn
squarePatch = fcn_INTERNAL_makeRectangle(knownPatch, [1 2], 4, 4, pi/6);
fittedPatch = fcn_Patch_inferPrimitive(squarePatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams(1:4) - [1 2 4 4]))<1e-6);
assert(abs(sin(2*(fittedPatch.primparams(5) - pi/6)))<1e-6);

%% TEST: round shapes with few corners are circles
for NumCorners = [5 6 8 36]
    cornerAngles = (0:NumCorners-1)'*2*pi/NumCorners;
    roundPatch = knownPatch;
    roundPatch.pointsX = 3 + 2*cos(cornerAngles);
    roundPatch.pointsY = 4 + 2*sin(cornerAngles);
    fittedPatch = fcn_Patch_inferPrimitive(roundPatch);
    assert(strcmp(fittedPatch.primitive,'circular'));
    assert(max(abs(fittedPatch.primparams - [3 4 2]))<1e-3);
end

%% TEST: the three parts of a barricade are rectangles
barricadePatches = fcn_Patch_fillType3BarricadeAtPoint([3 5], pi/6);
fittedPatches = fcn_Patch_inferPrimitive(barricadePatches);
assert(all(strcmp({fittedPatches.primitive},'rectangular')));
% The board is the third part: 1.2 m by 0.1 m
assert(max(abs(fittedPatches(3).primparams - [3 5 1.2 0.1 pi/6]))<1e-6);

%% TEST: a rectangle measured with noise
% 80 points around a 6 m by 2 m rectangle, each off by about 3 cm
rng(1);
trueParameters = [5 7 6 2 pi/5];
sideX = [linspace(-3,3,30)'; 3*ones(10,1); linspace(3,-3,30)'; -3*ones(10,1)];
sideY = [-1*ones(30,1); linspace(-0.9,0.9,10)'; ones(30,1); linspace(0.9,-0.9,10)'];
sideX = sideX + 0.03*randn(80,1);
sideY = sideY + 0.03*randn(80,1);
noisyPatch = knownPatch;
noisyPatch.pointsX = 5 + cos(pi/5)*sideX - sin(pi/5)*sideY;
noisyPatch.pointsY = 7 + sin(pi/5)*sideX + cos(pi/5)*sideY;
fittedPatch = fcn_Patch_inferPrimitive(noisyPatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - trueParameters))<0.03);

%% TEST: shapes that are neither, and points that make no shape
% A triangle with equal sides
trianglePatch = knownPatch;
trianglePatch.pointsX = [0; 2; 1];
trianglePatch.pointsY = [0; 0; sqrt(3)];
% Points on one line
linePatch = knownPatch;
linePatch.pointsX = [0; 1; 2; 3];
linePatch.pointsY = [0; 1; 2; 3];
% Too few points
pairPatch = knownPatch;
pairPatch.pointsX = [0; 1];
pairPatch.pointsY = [0; 1];
fittedPatches = fcn_Patch_inferPrimitive([trianglePatch; linePatch; pairPatch]);
assert(all(strcmp({fittedPatches.primitive},'irregular')));
assert(all(cellfun(@isempty,{fittedPatches.primparams})));

%% TEST: the curve drawn for a rectangle goes through its corners
rectanglePatch = fcn_INTERNAL_makeRectangle(knownPatch, [5 5], 6, 2, pi/6);
[~, curveHandle] = fcn_Patch_inferPrimitive(rectanglePatch,8);
curveXY = [get(curveHandle,'XData')' get(curveHandle,'YData')'];
for ith_corner = 1:4
    cornerXY = [rectanglePatch.pointsX(ith_corner) rectanglePatch.pointsY(ith_corner)];
    assert(min(vecnorm(curveXY - cornerXY,2,2))<1e-6);
end


%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now means no plot
onePatch = fcn_Patch_fillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
boxedPatch = fcn_Patch_inferPrimitive(onePatch,[]);
assert(isequal(boxedPatch.aabb,[18 -2 22 2]));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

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

% Find the best fit primitives to each patch, using different calls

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

%% Functions follow
function patch = fcn_INTERNAL_makeRectangle(patch, centerXY, sideLength, sideWidth, angle)
% Replaces the points of a patch by the four corners of a rectangle, in
% counter-clockwise order
cornerX = [-1; 1; 1; -1]*sideLength/2;
cornerY = [-1; -1; 1; 1]*sideWidth/2;
patch.pointsX = centerXY(1) + cos(angle)*cornerX - sin(angle)*cornerY;
patch.pointsY = centerXY(2) + sin(angle)*cornerX + cos(angle)*cornerY;
end % Ends fcn_INTERNAL_makeRectangle