function plotHandles = fcn_P2P_pointsPlotSetsXY(datasets, options)
% fcn_P2P_pointsPlotSetsXY
% Plots the XY positions of all datasets existing in a data structure
%
% FORMAT:
%
%       plotHandles = fcn_P2P_pointsPlotSetsXY(datasets, (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      datasets: a cell array with one N x 2 matrix per data set, with one
%      [X Y] row per point:
%           datasets{i_set}(:,1), the X values
%           datasets{i_set}(:,2), the Y values
%      Note that i_set denotes a data set structure. Each set will be
%      plotted separately.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: the number of the figure to plot into. Default is []: a new
%      figure. If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      plotHandles: a vector of handles to the plotted sets, in their order
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsPlotSetsXY
%       for a full test suite.
%
% This function was adapted on 2022_01_12 by C. Beal from S. Brennan's
% fcn_Path_plotTraversalsXY
% Questions or comments? sbrennan@psu.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_01_12
% - adapted for XY datasets without path ordering
%
% 2023_05_29
% - fixed latent bug if user enters empty figure number
%
% 2026_12_24 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - an empty figure number still stopped with an error; it now opens a new
%   figure, the same as leaving the figure number out
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_plotSetsXY, and brought to the form of the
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
    datasets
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
    if ~iscell(datasets) || ~all(cellfun(@(oneSet) isnumeric(oneSet) && size(oneSet,2)==2, datasets(:)))
        error('P2P:pointsPlotSetsXY:badDatasets','datasets must be a cell array with one N x 2 matrix per data set.');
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

% Keep the hold of the plot as it is, so that this function doesn't affect
% future plotting
flag_was_held = ishold(axesHandle);
hold(axesHandle,'on');

numSets = numel(datasets);
plotHandles = gobjects(numSets,1);
for ith_set = 1:numSets
    plotHandles(ith_set) = plot(axesHandle, datasets{ith_set}(:,1), datasets{ith_set}(:,2), 'o');
end

if ~flag_was_held
    hold(axesHandle,'off');
end

% Add labels, if this is a new figure
if flag_is_new_figure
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
