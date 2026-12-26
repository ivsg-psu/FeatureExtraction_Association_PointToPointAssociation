function [errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(pairedXYdata, options)
% fcn_P2P_pointsCalcPairStatistics
% Calculates the statistics of the errors between two sets of paired XY
% data points and an overall X,Y map shift to match the centroids of the
% data sets.
%
%
% FORMAT:
%
%       [errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(pairedXYdata, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      pairedXYdata: an N x 4 matrix with [X1 Y1 X2 Y2] data in each row.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot an arrow from each point to its
%      partner. Default is []: no plot. If set to -1, skips any input
%      checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      errRMS: the RMS distances associated with the point-to-point match errors
%      errVar: the variance in the point-to-point match error distances
%      meanShift: the [X Y] shift that would cause the centroids of the
%                 two data sets to match
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsCalcPairStatistics
%       for a full test suite.
%
% This function was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_01_21
% - wrote the code
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_calcPairStatistics, and brought to the form of the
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
    pairedXYdata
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
    if ~isnumeric(pairedXYdata) || size(pairedXYdata,2)~=4
        error('P2P:pointsCalcPairStatistics:badPairs','pairedXYdata must be an N x 4 matrix, with [X1 Y1 X2 Y2] in each row.');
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

% Compute a vector of distances between paired points
errDist = sqrt((pairedXYdata(:,3)-pairedXYdata(:,1)).^2 + (pairedXYdata(:,4) - pairedXYdata(:,2)).^2);
% Compute the RMS error distance between paired points
errRMS = sqrt(mean(errDist.^2));
% Compute the variance in the error distance between paired points
errVar = std(errDist)^2;

% Compute a row vector with the mean x,y shift between the centroids of
% the two data sets
meanShift = [mean(pairedXYdata(:,3)-pairedXYdata(:,1),1), mean(pairedXYdata(:,4)-pairedXYdata(:,2),1)];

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
    quiver(axesHandle, pairedXYdata(:,1), pairedXYdata(:,2), pairedXYdata(:,3)-pairedXYdata(:,1), pairedXYdata(:,4)-pairedXYdata(:,2), 0, 'k', 'LineWidth', 1);
    plot(axesHandle, pairedXYdata(:,1), pairedXYdata(:,2), 'bo');
    plot(axesHandle, pairedXYdata(:,3), pairedXYdata(:,4), 'r.');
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
