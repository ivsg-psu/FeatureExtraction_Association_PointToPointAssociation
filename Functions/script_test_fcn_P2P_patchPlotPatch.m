% script_test_fcn_P2P_patchPlotPatch.m
% tests fcn_P2P_patchPlotPatch.m
%
% This script was written on 2022_01_26 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_26 - C. Beal
% - wrote the code
%
% 2022_07_03 - Shashank Garikipati
% - organized script into 4 examples and added patch for demonstration
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - each example can be run on its own, and none waits for a key press
% - the examples check what was plotted; Examples 5 and 6 are now one, since
%   the second one undoes the first
% - added case B022
%   Clean up the workspace
%   close all
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchPlotPatch, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case 10001: Create and plot a test patch that is orange and very vaguely round
orangePatch = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

orangePatch(1).id = 'bafded';       % Give it a unique identifier
orangePatch(1).color = [1 0.6 0.3]; % Set the color to orange
orangePatch(1).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
% Add some points
orangePatch(1).pointsX = [50.8640552995392; 58.2373271889401; 72.0622119815668; 68.6059907834101; 55.2419354838710];
orangePatch(1).pointsY = [74.2335766423358; 66.9343065693431; 72.4817518248175; 85.3284671532847; 88.8321167883212];

[h1, hpts1] = fcn_P2P_patchPlotPatch(orangePatch, FigNum=10001);      % Plot orange patch with figure number 1

% BUG B009: the points' handles were all 0, so using one stopped with an
% error. (2026_12_25 by S. Brennan, sbrennan@psu.edu, drafted with Claude)
assert(isgraphics(h1) && isgraphics(hpts1));
pointsLine = handle(hpts1);
assert(isequal([pointsLine.XData' pointsLine.YData'],[orangePatch.pointsX orangePatch.pointsY]));
fprintf("\nCall A: At this point, you should have one figure open with an orange patch plotted and\nthe 1x1 handle variables h1 and hpts1 in the workspace.\n\n");

%% DEMO case 10002: Show the points of a patch as black stars
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
threePatches = fcn_INTERNAL_makeThreePatches;
orangePatch = threePatches(1);
figure(10002); clf;
flag_show_points = 1; % 1 shows the points; 0, or leaving it out, hides them
[~, shownPoints] = fcn_P2P_patchPlotPatch(orangePatch, FigNum=10002, ShowPoints=flag_show_points); % [] plots every patch
shownLine = handle(shownPoints);
assert(strcmp(shownLine.Visible,'on') && strcmp(shownLine.Marker,'*'));
assert(isequal([shownLine.XData' shownLine.YData'],[orangePatch.pointsX orangePatch.pointsY]));

% They are shown also when no handles are asked for
figure(10202); clf;
fcn_P2P_patchPlotPatch(orangePatch, FigNum=10202, Indices=1, ShowPoints=true);
assert(isscalar(findall(figure(10202),'Type','line','Marker','*','Visible','on')));

% By default they are hidden, and not even made unless their handles are
% asked for
figure(10203); clf;
fcn_P2P_patchPlotPatch(orangePatch, FigNum=10203);
fcn_P2P_patchPlotPatch(orangePatch, FigNum=10203, Indices=1, ShowPoints=false);
assert(isempty(findall(figure(10203),'Type','line')));
[~, hiddenPoints] = fcn_P2P_patchPlotPatch(orangePatch, FigNum=10203);
hiddenLine = handle(hiddenPoints);
assert(strcmp(hiddenLine.Visible,'off'));

%% DEMO case 10003: Create and plot a test patch that is gray and very vaguely rectangular
figNum = 10003;

grayPatch = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

% Create a test patch that is gray and very vaguely rectangular
grayPatch(1).id = 'cefdab';
grayPatch(1).color = [0.6 0.6 0.6];
grayPatch(1).primitive = 'irregular';
grayPatch(1).pointsX = [69.7580645161290; 86.3479262672811; 83.1221198156682; 79.6658986175115; 72.5230414746544; 69.2972350230415];
grayPatch(1).pointsY = [8.83211678832116; 20.2189781021898; 28.1021897810219; 24.8905109489051; 21.3868613138686; 17.8832116788321];


[h2, hpts2] = fcn_P2P_patchPlotPatch(grayPatch, FigNum=figNum);      % Plot gray patch with figure number
assert(isgraphics(h2) && isgraphics(hpts2));
fprintf("\nCall B: At this point, you should have one figure open with an gray patch plotted and\nthe 1x1 handle variables h2 and hpts2 in the workspace.\n\n");

%% DEMO case 10004: Save orange, gray, and new blue triangle patch into one structure and plot them on the same plot
testPatches = fcn_INTERNAL_makeThreePatches;

% Plot all of the patches (with points) in the patch array on a new figure
% with no return arguments
figure(10004); clf;
fcn_P2P_patchPlotPatch(testPatches, FigNum=10004);
assert(numel(findall(figure(10004),'Type','patch'))==3);
fprintf("\nCall C: At this point, you should have one figure open with an orange, a gray, and a blue patch plotted.");

% Plot all of the patches (with points) in the patch array and save a vector
% of handles to each of the patch objects and point plot objects
[h3, hpts3] = fcn_P2P_patchPlotPatch(testPatches, FigNum=10402);
assert(numel(h3)==3 && all(isgraphics(h3)));
assert(numel(hpts3)==3 && all(isgraphics(hpts3)));
fprintf("\nCall D: At this point, you should have one figure open with an orange, a gray, and a blue patch plotted\nand the 3x1 handle vectors h3 and hpts3 in the workspace.\n\n");

%% DEMO case 10005: Plot into a figure that was made ready before
testPatches = fcn_INTERNAL_makeThreePatches;
figure(10005)
clf         % Clear the figure for a new run of this script
axis equal  % Set the axes to be equal spacing for spatial plotting
grid on     % Turn on the reference grid

% Plot all of the patches (with points) in the patch array into the
% provided figure and save the vectors of handles
[h4,hpts4] = fcn_P2P_patchPlotPatch(testPatches, FigNum=10005);
assert(numel(findall(figure(10005),'Type','patch'))==3);
assert(numel(h4)==3 && numel(hpts4)==3);
fprintf("\nCall E: At this point, you should have figure 5 (specifically) open with an orange, gray, and blue patch plotted.\n\n");

%% DEMO case 10006: plot the gray patch, then add the orange one to the same figure,
% and add its handles to the handle vectors
testPatches = fcn_INTERNAL_makeThreePatches;
figure(10006); clf;
[h6, hpts6] = fcn_P2P_patchPlotPatch(testPatches, FigNum=10006, Indices=2);           % the second patch only: gray
[h6(2,1),hpts6(2,1)] = fcn_P2P_patchPlotPatch(testPatches, FigNum=10006, Indices=1);  % the first patch only: orange
assert(numel(findall(figure(10006),'Type','patch'))==2);
fprintf("\nCall F: At this point, figure 6 (initially with only the gray patch) should have the orange patch added.\nThe handle variables h6 and hpts6 should now be 2x1 to reflect the new plot objects.\n\n");

% Example 6: delete the orange patch again
delete(h6(2))       % Delete the patch object
delete(hpts6(2))    % Delete the points on the object
h6 = h6(1);         % Remove the patch handle from the patch handle vector
hpts6 = hpts6(1);   % Remove the points handle from the points handle vector
remainingPatch = findall(figure(10006),'Type','patch');
assert(isscalar(remainingPatch));
assert(isequal(remainingPatch.FaceColor,testPatches(2).color));
fprintf("\nCall G: This is not a call to the function, per se, but on figure 6, the orange patch should be gone.\nThe object handles h6 and hpts6 should now be 1x1 to reflect this.\n\n");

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

%% TEST case 20001: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchPlotPatch(struct('X',1)), 'P2P:patchPlotPatch:badPatches'
    @() fcn_P2P_patchPlotPatch(fcn_P2P_patchFillSamplePatches, Indices=5), 'P2P:patchPlotPatch:badOption'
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

%% FAST case 80001: fast mode still plots, in a new figure
% Plotting is what this function is for, so fast mode only skips the checks
figuresBefore = findall(groot,'Type','figure');
fcn_P2P_patchPlotPatch(fcn_P2P_patchFillSamplePatches, FigNum=-1);
newFigure = setdiff(findall(groot,'Type','figure'),figuresBefore);
assert(isscalar(newFigure));
assert(~isempty([findall(newFigure,'Type','line'); findall(newFigure,'Type','patch')]));
close(newFigure);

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

%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_P2P_patchFillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_P2P_patchPlotPatch(onePatch, FigNum=[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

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

function threePatches = fcn_INTERNAL_makeThreePatches
% The orange patch of Example 1, the gray one of Example 2, and a blue
% triangle, as a column
threePatches = fcn_P2P_patchFillSamplePatches; % the orange and the gray patch
threePatches = threePatches(:);
threePatches(3,1).id = 'dwqbed';            % Give it a unique identifier
threePatches(3).color = [0.2 0.3 0.8];      % Set the color to blue
threePatches(3).primitive = 'irregular';    % By default, set the primitive shape to 'irregular'
% Add some points
threePatches(3).pointsX = [55; 60; 65];
threePatches(3).pointsY = [30; 50; 20];
end % Ends fcn_INTERNAL_makeThreePatches
