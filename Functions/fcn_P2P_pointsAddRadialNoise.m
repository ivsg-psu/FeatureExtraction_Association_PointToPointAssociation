function noisyDatasets = fcn_P2P_pointsAddRadialNoise(datasets, noiseRadius, options)
% fcn_P2P_pointsAddRadialNoise
% Moves every point of every data set by a random distance in a random
% direction. The distance is spread evenly from 0 to a radius, or follows a
% normal distribution
%
% FORMAT:
%
%       noisyDatasets = fcn_P2P_pointsAddRadialNoise(datasets, noiseRadius, ...
%           (NoiseType=noiseType), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      datasets: a cell array with one N x 2 matrix per data set, with one
%      [X Y] row per point. Each set is changed separately.
%
%      noiseRadius: how far the points move (m): the largest distance, or
%      for noise type 2 the standard deviation
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      NoiseType: 1: the distance is spread evenly from 0 to noiseRadius; 2:
%      it follows a normal distribution, with noiseRadius as its standard
%      deviation.
%
%      FigNum: a figure number to plot the points as they were (circles) and
%      with the noise (dots). Default is []: no plot. If set to -1, skips
%      any input checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      noisyDatasets: the data sets with the noise, in a cell array of the
%      same size
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsAddRadialNoise
%       for a full test suite.
%
% This function was written on 2022_07_18 by Shashank Garikipati
% Questions or comments?
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_07_18
% - wrote the code
%
% 2023_05_29 - sbrennan@psu.edu
% - better comments, corrected the header
% - vectorized code for speed
% - added flag_noise_type
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - returns every set when the sets are given as a column; before, only the
%   first (B020)
% - plots the points when a figure number is given; before, the figure stayed
%   empty (B020)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_addRadialNoise, and brought to the form of the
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
    noiseRadius
    options.NoiseType = 1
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
        error('P2P:pointsAddRadialNoise:badDatasets','datasets must be a cell array with one N x 2 matrix per data set.');
    end
    if ~isnumeric(noiseRadius) || ~isscalar(noiseRadius) || ~isfinite(noiseRadius)
        error('P2P:pointsAddRadialNoise:badRadius','noiseRadius must be one number.');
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

noisyDatasets = cell(size(datasets));
for ith_set = 1:numel(datasets)
    numPoints = size(datasets{ith_set},1);
    if isequal(options.NoiseType,1)
        % Spread evenly from 0 to the radius
        moveDistance = noiseRadius*rand(numPoints,1);
    elseif isequal(options.NoiseType,2)
        % Normal distribution
        moveDistance = noiseRadius*randn(numPoints,1);
    else
        error('P2P:pointsAddRadialNoise:badOption','Unknown noise type specified: the NoiseType option must be 1 or 2.');
    end
    moveAngle = 2*pi*rand(numPoints,1);
    noisyDatasets{ith_set} = datasets{ith_set} + moveDistance.*[cos(moveAngle) sin(moveAngle)];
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
    for ith_set = 1:numel(datasets)
        plot(axesHandle, datasets{ith_set}(:,1), datasets{ith_set}(:,2), 'bo');
        plot(axesHandle, noisyDatasets{ith_set}(:,1), noisyDatasets{ith_set}(:,2), 'r.');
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
