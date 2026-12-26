% script_test_fcn_P2P_patchInferPrimitive.m
% tests fcn_P2P_patchInferPrimitive.m
%
% This script was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_21
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added case B008, and shapes with known answers for the rectangle fit
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - each section can be run on its own
% - added case B022
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchInferPrimitive, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Shared by the sections below: MATLAB runs the code before the first
% section again for every section that is run on its own
close all
% A patch that the sections below use: eight points on a circle with its
% center at (3,4) and a radius of 2. It is made here, before the first
% section, so that every section has it, also when it is run on its own
circleAngles = (0:45:315)';
knownPatch = struct('id','circle','color',[0 0 1],'primitive','irregular','primparams',[],'aabb',[], ...
    'pointsX',3+2*cosd(circleAngles),'pointsY',4+2*sind(circleAngles));

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case 10001: Calls with the sample shapes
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
testPatches = fcn_P2P_patchInferPrimitive(testPatches2);
fprintf('After call A to inferPrimitive, testPatches.primitive and testPatches.primparams are:\n');
testPatches.primitive
testPatches.primparams

% Create an empty figure ready for spatial plotting
figure(10001)
clf         % Clear the figure for a new run of this script
hold on     % Turn on hold to plot patches, points, and fits
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Plot the relevant patch before the fit, for reference
[h5,hpts5] = fcn_P2P_patchPlotPatch(testPatches2, FigNum=10001);    % Plot the patches with the definition points

% Find the best fit for all of the objects in the array of patches and plot
fprintf('Before call B to inferPrimitive, testPatches2.primitive and testPatches2.primparams are:\n');
testPatches2.primitive
testPatches2.primparams
testPatches2 = fcn_P2P_patchInferPrimitive(testPatches2, FigNum=10001);
fprintf('After call B to inferPrimitive, testPatches2.primitive and testPatches2.primparams are:\n');
testPatches2.primitive
testPatches2.primparams


% Find the best fit for the third object in the array of patches (without plotting)
fprintf('Before call C to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams
testPatches3(3) = fcn_P2P_patchInferPrimitive(testPatches3(3));
fprintf('After call C to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams

% Create an empty figure ready for spatial plotting
figure(10102)
clf         % Clear the figure for a new run of this script
hold on     % Turn on hold to plot patches, points, and fits
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Plot the relevant patch before the fit, for reference
[h6,hpts6] = fcn_P2P_patchPlotPatch(testPatches3(2), FigNum=10102);    % Plot the patches with the definition points

% Find the best fit for the second object in the array of patches and plot it
fprintf('Before call D to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams
testPatches3(2) = fcn_P2P_patchInferPrimitive(testPatches3(2), FigNum=10102);
fprintf('After call D to inferPrimitive, testPatches3.primitive and testPatches3.primparams are:\n');
testPatches3.primitive
testPatches3.primparams

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case 20001: rectangles with known answers, turned at several angles
% The parameters are [xCenter yCenter length width angle], with the angle of
% the longer side in radians, from 0 up to pi
for angleDegrees = [0 30 90 120 179]
    angle = angleDegrees*pi/180;
    rectanglePatch = fcn_INTERNAL_makeRectangle(knownPatch, [50 -20], 6, 2, angle);
    fittedPatch = fcn_P2P_patchInferPrimitive(rectanglePatch);
    assert(strcmp(fittedPatch.primitive,'rectangular'));
    assert(max(abs(fittedPatch.primparams - [50 -20 6 2 angle]))<1e-6);
    assert(isequal(size(fittedPatch.aabb),[1 4]));
end

% The same, with the points in clockwise order
rectanglePatch.pointsX = flipud(rectanglePatch.pointsX);
rectanglePatch.pointsY = flipud(rectanglePatch.pointsY);
fittedPatch = fcn_P2P_patchInferPrimitive(rectanglePatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - [50 -20 6 2 angle]))<1e-6);

% The same, with the first point repeated at the end
rectanglePatch.pointsX(end+1) = rectanglePatch.pointsX(1);
rectanglePatch.pointsY(end+1) = rectanglePatch.pointsY(1);
fittedPatch = fcn_P2P_patchInferPrimitive(rectanglePatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - [50 -20 6 2 angle]))<1e-6);

% A long, thin rectangle
thinPatch = fcn_INTERNAL_makeRectangle(knownPatch, [10 0.5], 20, 1, 0);
fittedPatch = fcn_P2P_patchInferPrimitive(thinPatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - [10 0.5 20 1 0]))<1e-6);

%% TEST case 20002: a square is a rectangle, though its corners also lie on a circle
% Either side of a square can be called its length, so the angle is only
% known up to a quarter turn
squarePatch = fcn_INTERNAL_makeRectangle(knownPatch, [1 2], 4, 4, pi/6);
fittedPatch = fcn_P2P_patchInferPrimitive(squarePatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams(1:4) - [1 2 4 4]))<1e-6);
assert(abs(sin(2*(fittedPatch.primparams(5) - pi/6)))<1e-6);

%% TEST case 20003: round shapes with few corners are circles
for NumCorners = [5 6 8 36]
    cornerAngles = (0:NumCorners-1)'*2*pi/NumCorners;
    roundPatch = knownPatch;
    roundPatch.pointsX = 3 + 2*cos(cornerAngles);
    roundPatch.pointsY = 4 + 2*sin(cornerAngles);
    fittedPatch = fcn_P2P_patchInferPrimitive(roundPatch);
    assert(strcmp(fittedPatch.primitive,'circular'));
    assert(max(abs(fittedPatch.primparams - [3 4 2]))<1e-3);
end

%% TEST case 20004: the three parts of a barricade are rectangles
barricadePatches = fcn_P2P_patchFillType3BarricadeAtPoint([3 5], pi/6);
fittedPatches = fcn_P2P_patchInferPrimitive(barricadePatches);
assert(all(strcmp({fittedPatches.primitive},'rectangular')));
% The board is the third part: 1.2 m by 0.1 m
assert(max(abs(fittedPatches(3).primparams - [3 5 1.2 0.1 pi/6]))<1e-6);

%% TEST case 20005: a rectangle measured with noise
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
fittedPatch = fcn_P2P_patchInferPrimitive(noisyPatch);
assert(strcmp(fittedPatch.primitive,'rectangular'));
assert(max(abs(fittedPatch.primparams - trueParameters))<0.03);

%% TEST case 20006: shapes that are neither, and points that make no shape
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
fittedPatches = fcn_P2P_patchInferPrimitive([trianglePatch; linePatch; pairPatch]);
assert(all(strcmp({fittedPatches.primitive},'irregular')));
assert(all(cellfun(@isempty,{fittedPatches.primparams})));

%% TEST case 20007: the curve drawn for a rectangle goes through its corners
rectanglePatch = fcn_INTERNAL_makeRectangle(knownPatch, [5 5], 6, 2, pi/6);
[~, curveHandle] = fcn_P2P_patchInferPrimitive(rectanglePatch, FigNum=8);
curveXY = [get(curveHandle,'XData')' get(curveHandle,'YData')'];
for ith_corner = 1:4
    cornerXY = [rectanglePatch.pointsX(ith_corner) rectanglePatch.pointsY(ith_corner)];
    assert(min(vecnorm(curveXY - cornerXY,2,2))<1e-6);
end

%% TEST case 20008: with a figure number, the results are plotted
figNum = 20008;
rng(1);
fcn_P2P_patchInferPrimitive(fcn_P2P_patchFillSamplePatches, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20009: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchInferPrimitive(struct('X',1)), 'P2P:patchInferPrimitive:badPatches'
    @() fcn_P2P_patchInferPrimitive(fcn_P2P_patchFillSamplePatches, Indices=5), 'P2P:patchInferPrimitive:badOption'
    };
for ith_case = 1:size(badCases,1)
    errorID = '';
    try
        badCases{ith_case,1}();
    catch caughtError
        errorID = caughtError.identifier;
    end
    assert(strcmp(errorID,badCases{ith_case,2}));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% FAST case 80001: fast mode gives the same answers, and no figure
figuresBefore = numel(findall(groot,'Type','figure'));
normalAnswers = cell(1,1);
fastAnswers = cell(1,1);
rng(1);
[normalAnswers{:}] = fcn_P2P_patchInferPrimitive(fcn_P2P_patchFillSamplePatches, FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchInferPrimitive(fcn_P2P_patchFillSamplePatches, FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchInferPrimitive(fcn_P2P_patchFillSamplePatches, FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchInferPrimitive(fcn_P2P_patchFillSamplePatches, FigNum=-1);
end
fastTime = toc(fastTimer);
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',1000*normalTime/numCalls,1000*fastTime/numCalls);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG B008: no call could run, because two variables were never set
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% Shapes with known answers
fittedPatch = fcn_P2P_patchInferPrimitive(knownPatch);
assert(strcmp(fittedPatch.primitive,'circular'));
assert(max(abs(fittedPatch.primparams(:)' - [3 4 2]))<1e-3);

% An L is neither a circle nor a rectangle: it stays irregular, with no
% parameters
shapeLPatch = knownPatch;
shapeLPatch.pointsX = [0; 4; 4; 1; 1; 0];
shapeLPatch.pointsY = [0; 0; 1; 1; 4; 4];
fittedPatch = fcn_P2P_patchInferPrimitive(shapeLPatch);
assert(strcmp(fittedPatch.primitive,'irregular'));
assert(isempty(fittedPatch.primparams));

% With a figure, only a patch whose shape was found gets a curve; and only
% the patch asked for by its index is changed
[fittedPatches, curveHandles] = fcn_P2P_patchInferPrimitive([shapeLPatch; knownPatch], FigNum=7);
assert(isequal(isgraphics(curveHandles(:)'),[false true]));
assert(strcmp(fittedPatches(2).primitive,'circular'));
fittedPatches = fcn_P2P_patchInferPrimitive([knownPatch; knownPatch], FigNum=7, Indices=2);
assert(strcmp(fittedPatches(1).primitive,'irregular'));
assert(strcmp(fittedPatches(2).primitive,'circular'));

%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now means no plot
onePatch = fcn_P2P_patchFillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
boxedPatch = fcn_P2P_patchInferPrimitive(onePatch, FigNum=[]);
assert(isequal(boxedPatch.aabb,[18 -2 22 2]));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% Fail conditions
if 1==0
    % (none: the wrong inputs are tested above)
end

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function patch = fcn_INTERNAL_makeRectangle(patch, centerXY, sideLength, sideWidth, angle)
% Replaces the points of a patch by the four corners of a rectangle, in
% counter-clockwise order
cornerX = [-1; 1; 1; -1]*sideLength/2;
cornerY = [-1; -1; 1; 1]*sideWidth/2;
patch.pointsX = centerXY(1) + cos(angle)*cornerX - sin(angle)*cornerY;
patch.pointsY = centerXY(2) + sin(angle)*cornerX + cos(angle)*cornerY;
end % Ends fcn_INTERNAL_makeRectangle
