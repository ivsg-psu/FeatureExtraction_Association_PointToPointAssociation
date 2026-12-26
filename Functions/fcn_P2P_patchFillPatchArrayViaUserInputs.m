function patchStruct = fcn_P2P_patchFillPatchArrayViaUserInputs(options)
% fcn_P2P_patchFillPatchArrayViaUserInputs
% Makes one patch from points that the user clicks in a figure. A left-click
% adds a point, a right-click takes the nearest one away, and a double-click
% ends. The points are kept in order around the patch
%
% FORMAT:
%
%       patchStruct = fcn_P2P_patchFillPatchArrayViaUserInputs((Color=color), ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs, in any order.
%
% INPUTS:
%
%      (none required)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Color: the color of the patch, [R G B] from 0 to 1. Default is []: a
%      window asks the user; Cancel gives gray.
%
%      FigNum: the number of the figure to click in. If its UserData holds a
%      field title_header, that text is the title. Default is []: a new
%      figure. If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      patchStruct: the patch, a structure with the fields id, color,
%      primitive, primparams, aabb, pointsX and pointsY. If the user closes
%      the figure, the patch as it was then
%
% DEPENDENCIES:
%
%      fcn_P2P_patchInsertPoints
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchFillPatchArrayViaUserInputs
%       for a full test suite.
%
% This function was adapted on 2022_01_28 by C. Beal from S. Brennan's
% fcn_Path_fillPathViaUserInputs function from the PSU IVSG path library.
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_01_28
% - adapted for patch objects in a structure array
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - a right-click when there are no points does nothing; it stopped with
%   an error (B024)
% - Cancel in the color window gives a gray patch (B024)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_fillPatchArrayViaUserInputs, and brought to the form of the
%   IVSG template: optional inputs are given as Name=Value pairs, inputs
%   are checked with their own messages, and FigNum=-1 skips the checks

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_P2P_FLAG_CHECK_INPUTS environment variable.
arguments
    options.Color = []
    options.FigNum = []
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_P2P_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_P2P_FLAG_CHECK_INPUTS");
    MATLABFLAG_P2P_FLAG_DO_DEBUG = getenv("MATLABFLAG_P2P_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_P2P_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_P2P_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_P2P_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_P2P_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    _____                   _
%   |_   _|                 | |
%     | |  _ __  _ __  _   _| |_ ___
%     | | | '_ \| '_ \| | | | __/ __|
%    _| |_| | | | |_) | |_| | |_\__ \
%   |_____|_| |_| .__/ \__,_|\__|___/
%               | |
%               |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if 0==flag_max_speed && flag_check_inputs
    if ~isempty(options.Color) && (~isnumeric(options.Color) || numel(options.Color)~=3 || any(options.Color<0 | options.Color>1))
        error('P2P:patchFillPatchArrayViaUserInputs:badOption','The Color option must be [R G B], each from 0 to 1.');
    end
end

% The figure and the axes to plot into. This function's purpose is to plot,
% so without a figure number it makes a new figure
if isempty(options.FigNum) || flag_max_speed
    figHandle = figure;
else
    figHandle = figure(options.FigNum);
end
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    __  __       _
%   |  \/  |     (_)
%   | \  / | __ _ _ _ __
%   | |\/| |/ _` | | '_ \
%   | |  | | (_| | | | | |
%   |_|  |_|\__,_|_|_| |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Make a new patch structure, with a new identifier
[~,patchId] = fileparts(tempname);
patchColor = options.Color;
if isempty(patchColor)
    patchColor = uisetcolor();
    if numel(patchColor) ~= 3
        patchColor = [0.6 0.6 0.6]; % the user pressed Cancel: gray
    end
end
patchStruct = struct('id',patchId,'color',patchColor,'primitive','irregular','primparams',[],'aabb',[],'pointsX',[],'pointsY',[]);

figureData = get(figHandle,'UserData');
if ~isstruct(figureData)
    figureData = struct;
end
if ~isfield(figureData,'title_header')
    figureData.title_header = 'Enter XY point data by clicking';
end
figureData.patch = patchStruct;
figureData.flag_is_done = 0;

% An empty patch, which the clicks fill
figureData.patchHandle = patch(axesHandle, nan, nan, patchColor);
xlim(axesHandle, [0 100]);
ylim(axesHandle, [0 100]);
set(figHandle, 'UserData', figureData);
drawnow

% From here on, MATLAB calls these two functions when the mouse moves, and
% when it is clicked
set(figHandle, 'WindowButtonMotionFcn', @(~,~) fcn_INTERNAL_mouseMoved(axesHandle), ...
    'WindowButtonDownFcn', @(~,~) fcn_INTERNAL_mousePressed(axesHandle));

% Wait until the user double-clicks, or closes the figure
while ishghandle(figHandle) && figureData.flag_is_done == 0
    patchStruct = figureData.patch;
    pause(0.15);
    if ishghandle(figHandle)
        figureData = get(figHandle,'UserData');
    end
end
if ishghandle(figHandle)
    patchStruct = figureData.patch;
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    _____       _
%   |  __ \     | |
%   | |  | | ___| |__  _   _  __ _
%   | |  | |/ _ \ '_ \| | | |/ _` |
%   | |__| |  __/ |_) | |_| | (_| |
%   |_____/ \___|_.__/ \__,_|\__, |
%                             __/ |
%                            |___/
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Debug
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Nothing more to plot: plotting is what this function is for

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    ______                _   _
%   |  ____|              | | (_)
%   | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%   |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%   | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%   |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_mouseMoved
function fcn_INTERNAL_mouseMoved(axesHandle)
% Shows where the mouse is, in the title
figureData = get(ancestor(axesHandle,'figure'),'UserData');
mousePosition = get(axesHandle,'CurrentPoint');
title(axesHandle, sprintf('%s, (X,Y) = %.1f, %.1f', figureData.title_header, mousePosition(1,1), mousePosition(1,2)));
end % Ends fcn_INTERNAL_mouseMoved

%% fcn_INTERNAL_mousePressed
function fcn_INTERNAL_mousePressed(axesHandle)
% Adds a point (left-click), takes the nearest one away (right-click), or
% ends (double-click)
figHandle = ancestor(axesHandle,'figure');
figureData = get(figHandle,'UserData');
mousePosition = get(axesHandle,'CurrentPoint');
switch get(figHandle,'SelectionType')
    case 'normal' % left-click
        figureData.patch = fcn_P2P_patchInsertPoints(figureData.patch,mousePosition(1,1:2));
    case 'alt'    % right-click. Without points, there is nothing to remove
        if ~isempty(figureData.patch.pointsX)
            pointDistances = hypot(figureData.patch.pointsX-mousePosition(1,1), figureData.patch.pointsY-mousePosition(1,2));
            [~,nearestPoint] = min(pointDistances);
            figureData.patch.pointsX(nearestPoint) = [];
            figureData.patch.pointsY(nearestPoint) = [];
        end
    case 'open'   % double-click
        set(figHandle, 'WindowButtonMotionFcn', '', 'WindowButtonDownFcn', '');
        figureData.flag_is_done = 1;
end
set(figureData.patchHandle, 'XData', figureData.patch.pointsX, 'YData', figureData.patch.pointsY);
set(figHandle, 'UserData', figureData);
end % Ends fcn_INTERNAL_mousePressed
