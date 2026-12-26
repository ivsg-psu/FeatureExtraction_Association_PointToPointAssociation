% script_test_fcn_P2P_patchFillType3BarricadeAtPoint.m
% tests fcn_P2P_patchFillType3BarricadeAtPoint.m
%
% This script was written on 2022_07_05 by Shashank Garikipati
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_26 - Shashank Garikipati
% - wrote the code
%
% 2022_07_18 - Shashank Garikipati
%   Cahnged functionality of code from gi input to matrix input
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - no longer clears the command window: the lab's release check refuses that
% - added a case with known answers
% - added case B023
%   Clean up the workspace
%   close all
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchFillType3BarricadeAtPoint, and brought to the form of the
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

%% DEMO case 10001: Create and plot a Type3Barricade patch at [0,0] that is oriented at pi/8 angle
Type3Barricade1 = fcn_P2P_patchFillType3BarricadeAtPoint([0 0],[0]);
grid on
fcn_P2P_patchPlotPatch(Type3Barricade1, FigNum=10001);      % Plot orange patch with figure number 1
axis equal

%% DEMO case 10002: Create and plot a Type3Barricade patch at [0,0] that is oriented at pi/8 angle
Type3Barricade2 = fcn_P2P_patchFillType3BarricadeAtPoint([1 1],[pi/8]);
fcn_P2P_patchPlotPatch(Type3Barricade2, FigNum=10002);      % Plot orange patch with figure number 1
grid on
axis equal

%% DEMO case 10003: Create and plot 6 Type3Barricades
Type3Barricades = fcn_P2P_patchFillType3BarricadeAtPoint([0 0; 1 1; 1.5 0; 0.5 0.7; 0 1.5;1.5 1.5],[pi/4; pi/16; pi/8; 0; pi/18; -pi]);
fcn_P2P_patchPlotPatch(Type3Barricades, FigNum=10003);      % Plot orange patch with figure number 1
axis auto
axis equal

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

%% TEST case 20001: a barricade with known places and sizes
% It has 3 patches: the left stand, the right stand, and the board. Turned
% by 90 degrees at (3,5), the board runs along Y: 1.2 m long, 0.1 m wide.
% Each stand is 1 m by 0.05 m, across the board, at its end
oneBarricade = fcn_P2P_patchFillType3BarricadeAtPoint([3 5],pi/2);
assert(numel(oneBarricade)==3);
expectedLimits = [2.5 3.5 4.4 4.45; 2.5 3.5 5.55 5.6; 2.95 3.05 4.4 5.6]; % xMin xMax yMin yMax
for ith_part = 1:3
    partLimits = [min(oneBarricade(ith_part).pointsX) max(oneBarricade(ith_part).pointsX) ...
        min(oneBarricade(ith_part).pointsY) max(oneBarricade(ith_part).pointsY)];
    assert(max(abs(partLimits - expectedLimits(ith_part,:)))<1e-12);
end

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_patchFillType3BarricadeAtPoint([0 0; 1 1], [0; pi/8], FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchFillType3BarricadeAtPoint([1 2 3], 0), 'P2P:patchFillType3BarricadeAtPoint:badLocation'
    @() fcn_P2P_patchFillType3BarricadeAtPoint([1 2; 3 4], 0), 'P2P:patchFillType3BarricadeAtPoint:badOrientation'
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
[normalAnswers{:}] = fcn_P2P_patchFillType3BarricadeAtPoint([0 0; 1 1], [0; pi/8], FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchFillType3BarricadeAtPoint([0 0; 1 1], [0; pi/8], FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillType3BarricadeAtPoint([0 0; 1 1], [0; pi/8], FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillType3BarricadeAtPoint([0 0; 1 1], [0; pi/8], FigNum=-1);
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

%% BUG B023: the function printed its working values
printedText = evalc('fcn_P2P_patchFillType3BarricadeAtPoint([0 0],0);');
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
