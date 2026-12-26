% script_test_fcn_P2P_patchFillPatchArrayViaUserInputs.m
% tests fcn_P2P_patchFillPatchArrayViaUserInputs.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchFillPatchArrayViaUserInputs
%   % * First write of the script. It has not been run with a person yet.
%   % * The case that needs clicks skips itself, so that the other sections
%   %   % can run without a person
%   % * Added a case with made-up clicks, and B024
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchFillPatchArrayViaUserInputs, and brought to the form of the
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

%% DEMO case 10001: make one patch by clicking
if batchStartupOptionUsed % for automatic testing only: nobody can click
    fprintf(1,'SKIPPED: script_test_fcn_P2P_patchFillPatchArrayViaUserInputs needs a person to click.\n');
else
    figNum = 10001;

    fprintf(1,'Choose a color. Then left-click at least three points, right-click to remove one, and double-click to end.\n');
    userPatch = fcn_P2P_patchFillPatchArrayViaUserInputs(FigNum=figNum);

    assert(isscalar(userPatch));
    assert(numel(userPatch.color)==3);
    assert(isequal(size(userPatch.pointsX),size(userPatch.pointsY)));
end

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

%% TEST case 20001: made-up clicks, so that no person is needed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The color is given, so no color window opens; a timer sends the clicks.
% BUG B024: a right-click before there are any points stopped with an error
clickTimer = timer('ExecutionMode','fixedSpacing','Period',0.2,'TimerFcn',@(thisTimer,~) fcn_INTERNAL_sendClicks(thisTimer,20001,{'alt','normal','normal','normal','alt','open'}));
start(clickTimer);
clickedPatch = fcn_P2P_patchFillPatchArrayViaUserInputs(Color=[1 0 0], FigNum=20001);
delete(clickTimer);
assert(isscalar(clickedPatch));
assert(isequal(clickedPatch.color,[1 0 0]));
assert(strcmp(clickedPatch.primitive,'irregular'));
assert(numel(clickedPatch.pointsX)==2 && numel(clickedPatch.pointsY)==2);

%% TEST case 20002: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchFillPatchArrayViaUserInputs(Color=[1 2 3]), 'P2P:patchFillPatchArrayViaUserInputs:badOption'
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

% (none: this function plots, so fast mode only skips its input checks)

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

% (none yet)

%% Fail conditions
if 1==0
    %% FAIL 1: too many inputs
    fcn_P2P_patchFillPatchArrayViaUserInputs(1,2,3);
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

function fcn_INTERNAL_sendClicks(clickTimer, figNum, clickTypes)
% Once the function waits for clicks, sends them the way MATLAB does: it
% calls the figure's own callbacks, first for a move, then for each click
figHandle = findall(groot,'Type','figure','Number',figNum);
if isempty(figHandle) || isempty(get(figHandle,'WindowButtonDownFcn'))
    return; % not ready yet: the timer tries again
end
stop(clickTimer);
feval(get(figHandle,'WindowButtonMotionFcn'),figHandle,[]);
for ith_click = 1:numel(clickTypes)
    if strcmp(clickTypes{ith_click},'close'), delete(figHandle); return; end
    set(figHandle,'SelectionType',clickTypes{ith_click}); % left: normal, right: alt, double: open
    feval(get(figHandle,'WindowButtonDownFcn'),figHandle,[]);
end
end % Ends fcn_INTERNAL_sendClicks
