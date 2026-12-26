% script_test_fcn_P2P_pointsPlotTrajectoryFromPath.m
% tests fcn_P2P_pointsPlotTrajectoryFromPath.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_pointsPlotTrajectoryFromPath
%   % * First write of the script
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsPlotTrajectoryFromPath, and brought to the form of the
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

%% DEMO case 10001: a straight path with a line on each side
figNum = 10001;

drivenPath = [0 0; 10 0; 20 0]; % the path's [X Y] points (m), here along the x axis

fcn_P2P_pointsPlotTrajectoryFromPath(drivenPath, FigNum=figNum)

% The lines beside a path along y = 0 are at y = 1 and y = -1
assert(fcn_INTERNAL_hasLine(figNum, drivenPath));
assert(fcn_INTERNAL_hasLine(figNum, drivenPath + [0 1]));
assert(fcn_INTERNAL_hasLine(figNum, drivenPath - [0 1]));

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

%% TEST case 20001: a path along the y axis has its lines left and right
figNum = 20001;
drivenPath = [0 0; 0 10; 0 20];
fcn_P2P_pointsPlotTrajectoryFromPath(drivenPath, FigNum=figNum)
assert(fcn_INTERNAL_hasLine(figNum, drivenPath + [1 0]));
assert(fcn_INTERNAL_hasLine(figNum, drivenPath - [1 0]));

%% TEST case 20002: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsPlotTrajectoryFromPath([1 2]), 'P2P:pointsPlotTrajectoryFromPath:badPath'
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
fcn_P2P_pointsPlotTrajectoryFromPath([0 0; 10 0; 20 0], FigNum=-1);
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

%% BUG B005: stopped with an error with the 2026 release of PathClass
% DEMO 10001 and TEST 20001 fail if this comes back.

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

function isThere = fcn_INTERNAL_hasLine(figNum, expectedXY)
% True if the figure holds a line through exactly these points
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
allLines = findall(fh,'Type','line');
isThere = false;
for ith_line = 1:numel(allLines)
    lineXY = [allLines(ith_line).XData(:) allLines(ith_line).YData(:)];
    if isequal(size(lineXY),size(expectedXY)) && max(abs(lineXY - expectedXY),[],'all')<1e-6
        isThere = true;
    end
end
end % Ends fcn_INTERNAL_hasLine
