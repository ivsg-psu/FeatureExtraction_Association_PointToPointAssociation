% script_test_fcn_P2P_patchInsertPoints.m
% tests fcn_P2P_patchInsertPoints.m
%
% This script was written on 2022_01_26 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_26
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases B018 and B023
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchInsertPoints, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Shared by the sections below: MATLAB runs the code before the first
% section again for every section that is run on its own
close all
% Create an empty figure ready for spatial plotting
figure(5)
clf         % Clear the figure for a new run of this script
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Load some sample patch data to work on
testPatches = fcn_P2P_patchFillSamplePatches;

% Plot the patches with the vertices for visualization
[h,hpts] = fcn_P2P_patchPlotPatch(testPatches, FigNum=5);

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

%% DEMO case 10001: Insert new points into the patch object
% Create test points using the current figure. Click to add points, hit
% enter to finish.
figure(10001);
if batchStartupOptionUsed
    % No one can click, so two points are given: one outside each of two
    % sides of the patch
    x = [72; 48];
    y = [79; 80];
else
    [x,y] = ginput;
end

% Insert the points into the patch structure. Save the returned patch
% structure to the same location to overwrite the old data.
pointsBefore = [testPatches(1).pointsX testPatches(1).pointsY];
testPatches(1) = fcn_P2P_patchInsertPoints(testPatches(1),[x y]);

% The patch holds the old points and the new ones, and nothing else
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
pointsAfter = [testPatches(1).pointsX testPatches(1).pointsY];
assert(isequal(sortrows(pointsAfter),sortrows([pointsBefore; x y])));

% Replot the data by deleting the graphics objects referenced by the first
% elements in the handle vectors, matching with the first patch object in
% the structure array. (If the plotting order was different, the delete
% and reassignment of the handles would need to match the plotting order.)
delete(h(1))
delete(hpts(1))
[h(1),hpts(1)] = fcn_P2P_patchPlotPatch(testPatches, FigNum=10001, Indices=1);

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

%% TEST case 20001: with a figure number, the results are plotted
figNum = 20001;
rng(1);
fcn_P2P_patchInsertPoints(struct('pointsX',[],'pointsY',[],'aabb',[]), [0 0; 4 0; 4 4], FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20002: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchInsertPoints(5, [0 0]), 'P2P:patchInsertPoints:badPatch'
    @() fcn_P2P_patchInsertPoints(struct('pointsX',[],'pointsY',[]), [1 2 3]), 'P2P:patchInsertPoints:badPoints'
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
[normalAnswers{:}] = fcn_P2P_patchInsertPoints(struct('pointsX',[],'pointsY',[],'aabb',[]), [0 0; 4 0; 4 4], FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchInsertPoints(struct('pointsX',[],'pointsY',[],'aabb',[]), [0 0; 4 0; 4 4], FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchInsertPoints(struct('pointsX',[],'pointsY',[],'aabb',[]), [0 0; 4 0; 4 4], FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchInsertPoints(struct('pointsX',[],'pointsY',[],'aabb',[]), [0 0; 4 0; 4 4], FigNum=-1);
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

%% BUG B018: the outline often crossed itself
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The corners of a convex shape, given in any order, must come out in order
% around it, counter-clockwise: then the area of the outline is that of the
% shape. Before, 4 of 10 such shapes came out crossed
rng(1);
emptyPatch = struct('color',[1 0 0],'aabb',[],'pointsX',[],'pointsY',[]);
for ith_shape = 1:200
    numCorners = randi([3 10]);
    cornerAngles = 2*pi*rand(numCorners,1);
    shapeSize = 10^(2*rand-1);
    cornersXY = [50 50] + shapeSize*[2*cos(cornerAngles) sin(cornerAngles)];
    filledPatch = fcn_P2P_patchInsertPoints(emptyPatch,cornersXY);
    x = filledPatch.pointsX;
    y = filledPatch.pointsY;
    signedArea = sum(x.*y([2:end 1]) - x([2:end 1]).*y)/2; % negative if clockwise
    [~,hullArea] = convhull(cornersXY);
    assert(abs(signedArea-hullArea)<1e-6*hullArea);
end

%% BUG B023: the function printed its working values
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
emptyPatch = struct('color',[1 0 0],'aabb',[],'pointsX',[],'pointsY',[]);
printedText = evalc('fcn_P2P_patchInsertPoints(emptyPatch,[0 0; 4 0; 4 4; 0 4]);');
assert(isempty(printedText));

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
% (none)
