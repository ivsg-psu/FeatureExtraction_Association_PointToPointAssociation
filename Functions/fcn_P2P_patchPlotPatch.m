function [patchHandles, pointHandles] = fcn_P2P_patchPlotPatch(patchArray, options)
% fcn_P2P_patchPlotPatch
% Plots a visual representation of the objects in a patch structure array
%
% FORMAT:
%
%       [patchHandles, pointHandles] = fcn_P2P_patchPlotPatch(patchArray, ...
%           (Indices=indices), (ShowPoints=showPoints), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      patchArray: a structure array, with one element per patch. The outline
%      of patch i is given by the N x 1 vectors
%           patchArray(i).pointsX
%           patchArray(i).pointsY
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Indices: which patches to plot. Default is []: all of them.
%
%      ShowPoints: true to show the points of each patch as black stars.
%
%      FigNum: the number of the figure to plot into. Default is []: a new
%      figure. If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      patchHandles: a vector of handles to the plotted patches, in the order
%      of the Indices option
%
%      pointHandles: a vector of handles to the points of each patch, in the
%      same order. They are hidden, unless the ShowPoints option is true
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchPlotPatch
%       for a full test suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_01_25
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - the points' handles (hpts) can be used again; they were all 0
% - added flag_show_points, to show the points
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - an empty figure number opens a new figure (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_plotPatch, and brought to the form of the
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
    patchArray
    options.Indices = []
    options.ShowPoints = false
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
    if ~isempty(patchArray) && (~isstruct(patchArray) || ~all(isfield(patchArray,{'pointsX','pointsY'})))
        error('P2P:patchPlotPatch:badPatches','patchArray must be a structure array with the fields pointsX and pointsY.');
    end
    if ~isempty(options.Indices) && (~isnumeric(options.Indices) || any(~ismember(options.Indices(:),1:numel(patchArray))))
        error('P2P:patchPlotPatch:badOption','The Indices option must hold numbers from 1 to the number of patches.');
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
flag_is_new_figure = isempty(axesHandle);
if flag_is_new_figure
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

% Which patches?
idxVec = options.Indices;
if isempty(idxVec)
    idxVec = 1:numel(patchArray);
end
if options.ShowPoints
    pointsVisible = 'on';
else
    pointsVisible = 'off';
end

% Keep the hold of the plot as it is, so that this function doesn't affect
% future plotting
flag_was_held = ishold(axesHandle);
hold(axesHandle,'on');

numPatches = numel(idxVec);
patchHandles = gobjects(numPatches,1);
pointHandles = gobjects(numPatches,1);
for ith_patch = 1:numPatches
    thisPatch = patchArray(idxVec(ith_patch));
    patchHandles(ith_patch) = patch(axesHandle, thisPatch.pointsX, thisPatch.pointsY, thisPatch.color);
    % The points are made when the user wants to see them, or asks for their
    % handles. Hidden ones are kept out of legends (HandleVisibility)
    if options.ShowPoints || nargout > 1
        pointHandles(ith_patch) = plot(axesHandle, thisPatch.pointsX, thisPatch.pointsY, 'k*', ...
            'Visible',pointsVisible, 'HandleVisibility',pointsVisible);
    end
end

if ~flag_was_held
    hold(axesHandle,'off');
end

% Add labels, if this is a new figure
if flag_is_new_figure
    axis(axesHandle,'equal');
    grid(axesHandle,'on');
    title(axesHandle,'X vs Y');
    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');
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

% (none)
