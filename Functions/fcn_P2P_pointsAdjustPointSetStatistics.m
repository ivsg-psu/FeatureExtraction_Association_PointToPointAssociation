function datasets = fcn_P2P_pointsAdjustPointSetStatistics(datasets, bias, noiseMean, noiseVariance, options)
% fcn_P2P_pointsAdjustPointSetStatistics
% Adjusts the XY positions of all datasets existing in a data structure by
% the provided values
%
% FORMAT:
%
%       datasets = fcn_P2P_pointsAdjustPointSetStatistics(datasets, bias, noiseMean, noiseVariance, ...
%           (FigNum=figNum))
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
%      Note that i_set addresses a particular data set structure. Each set
%      will be modified separately.
%      bias: a matrix that defines constant X and Y offsets for each data 
%            set, hence an N x 2 matrix where N is the number of data sets
%      noiseMean: a matrix that defines the X and Y means for the noise
%            to be added to each of the each data sets, hence N x 2
%      noiseVariance: a matrix that defines the X and Y variance for the
%            noise to be added to each of the each data sets, hence N x 2
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the points as they were (circles) and
%      as they are now (dots). Default is []: no plot. If set to -1, skips
%      any input checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      datasets: the input datasets will be modified and returned
%
% DEPENDENCIES:
%
%      mvnrnd, from MATLAB's Statistics and Machine Learning Toolbox
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsAdjustPointSetStatistics
%       for a full test suite.
%
% This function was written on 2022_01_12 by C. Beal
% Questions or comments? cbeal@bucknell.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_01_28
% - wrote the code
%
% 2023_05_29 - sbrennan@psu.edu
% - Bug fixes in call script, better comments
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_adjustPointSetStatistics, and brought to the form of the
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
    bias
    noiseMean
    noiseVariance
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
        error('P2P:pointsAdjustPointSetStatistics:badDatasets','datasets must be a cell array with one N x 2 matrix per data set.');
    end
    numSets = numel(datasets);
    if ~isequal(size(bias),[numSets 2])
        error('P2P:pointsAdjustPointSetStatistics:badBias','The bias vector should have one row per data set, and two columns, for X and Y.');
    end
    if ~isequal(size(noiseMean),[numSets 2])
        error('P2P:pointsAdjustPointSetStatistics:badNoiseMean','The noise mean vector should have one row per data set, and two columns, for X and Y.');
    end
    if ~isequal(size(noiseVariance),[numSets 2]) || any(noiseVariance(:)<0)
        error('P2P:pointsAdjustPointSetStatistics:badNoiseVariance','The noise variance vector should have one row per data set, and two columns, for X and Y, with no negative values.');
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

originalDatasets = datasets;

% Iterate through each of the datasets and add the bias and noise
for ith_set = 1:numel(datasets)
    % Generate the appropriate noise
    noiseMatrix = mvnrnd(noiseMean(ith_set,:),diag(noiseVariance(ith_set,:)),size(datasets{ith_set},1));
    datasets{ith_set} = datasets{ith_set} + bias(ith_set,:) + noiseMatrix;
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
        plot(axesHandle, originalDatasets{ith_set}(:,1), originalDatasets{ith_set}(:,2), 'bo');
        plot(axesHandle, datasets{ith_set}(:,1), datasets{ith_set}(:,2), 'r.');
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
