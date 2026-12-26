function [patchArray, boxHandles] = fcn_P2P_patchDetermineAABB(patchArray, options)
% fcn_P2P_patchDetermineAABB
% Determine the axis-aligned bounding box for a patch structure or array of
% patch structures
%
% FORMAT:
%
%       [patchArray, boxHandles] = fcn_P2P_patchDetermineAABB(patchArray, ...
%           (Indices=indices), (FigNum=figNum))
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
%      Indices: which patches to work on. Default is []: all of them.
%
%      FigNum: a figure number to plot the boxes. Default is []: no plot. If
%      set to -1, skips any input checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      patchArray: the patches, with their field aabb filled in or updated:
%      [xMin yMin xMax yMax]
%
%      boxHandles: a vector of handles to the plotted boxes, in the order of
%      the Indices option; empty when nothing is plotted
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchDetermineAABB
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
% - an empty figure number means no plot (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_determineAABB, and brought to the form of the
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
        error('P2P:patchDetermineAABB:badPatches','patchArray must be a structure array with the fields pointsX and pointsY.');
    end
    if ~isempty(options.Indices) && (~isnumeric(options.Indices) || any(~ismember(options.Indices(:),1:numel(patchArray))))
        error('P2P:patchDetermineAABB:badOption','The Indices option must hold numbers from 1 to the number of patches.');
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is no plots
if (0==flag_max_speed) && ~isempty(options.FigNum)
    figNum = options.FigNum;
    flag_do_plots = 1;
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

boxHandles = gobjects(0,1);
for ith_patch = idxVec(:)'
    patchArray(ith_patch).aabb = [min(patchArray(ith_patch).pointsX) min(patchArray(ith_patch).pointsY) ...
        max(patchArray(ith_patch).pointsX) max(patchArray(ith_patch).pointsY)];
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

if flag_do_plots
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    flag_was_held = ishold(axesHandle);
    hold(axesHandle,'on');
    boxHandles = gobjects(numel(idxVec),1);
    for ith_box = 1:numel(idxVec)
        thisBox = patchArray(idxVec(ith_box)).aabb;
        boxHandles(ith_box) = plot(axesHandle, thisBox([1 3 3 1 1]), thisBox([2 2 4 4 2]), 'k-', 'LineWidth', 2);
    end
    if ~flag_was_held
        hold(axesHandle,'off');
    end
end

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
