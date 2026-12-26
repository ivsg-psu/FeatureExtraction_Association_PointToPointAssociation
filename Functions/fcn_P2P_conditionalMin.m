function [condMinVal,condMinInd] = fcn_P2P_conditionalMin(valueVect, conditionalVect, conditional, options)
% fcn_P2P_conditionalMin
% Finds the minimum value element in a vector of values where the element
% in an associated conditional vector is true. The value vector and
% conditional vector *may* be the same if the conditional is based on the
% values in the value vector (finding the minimum of non-negative values,
% for example).
%
% FORMAT:
%
%       [condMinVal,condMinInd] = fcn_P2P_conditionalMin(valueVect, conditionalVect, conditional, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      valueVect: A vector containing values over which to find the min.
%      conditionalVect: A vector containing values or flags against which
%           the conditional expression will be tested.
%      conditional: A string which assumes that the conditional vector will
%           be prepended as the first word and defines a conditional test
%           (e.g. input '== -1' expands to 'conditionalVect == -1'). This
%           ensures that vectors of any name can be passed into the
%           function and used for the conditional test.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the values, with the smallest one
%      that satisfies the condition circled. Default is []: no plot. If set
%      to -1, skips any input checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      minVal: the minimum value of the valueVector that satisfies the
%           condition
%      minInd: the position of the minimum value in valueVector that
%           satisfies the condition
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_conditionalMin
%       for a full test suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_02_26
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - a row of values with a column of conditions works; it stopped with an
%   error (B019)
% - rows (or columns) of different lengths are refused, as was meant (B019)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from conditionalMin, and brought to the form of the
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
    valueVect
    conditionalVect
    conditional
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
    if ~isnumeric(valueVect) || ~(isnumeric(conditionalVect) || islogical(conditionalVect))
        error('P2P:conditionalMin:badVectors','valueVect and conditionalVect must be numbers.');
    end
    if ~(ischar(conditional) || isstring(conditional))
        error('P2P:conditionalMin:badCondition','conditional must be text, for example ''== 1''.');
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

% Check for size agreement
if ~isequal(size(valueVect),size(conditionalVect))
    % If vectors are the same size but oriented differently, fix and
    % continue but warn the user
    if isvector(valueVect) && isvector(conditionalVect) && numel(valueVect) == numel(conditionalVect)
        warning('P2P:conditionalMin:reshaped','One input is a row and the other a column. Reshaping and continuing.')
        conditionalVect = reshape(conditionalVect,size(valueVect));
    % If the vectors are truly different sizes, error and stop
    else
        error('P2P:conditionalMin:badSizes','Incompatible input vector sizes')
    end
end

% Find the indices of elements of the vector that satisfy the condition
condInds = find(eval(['conditionalVect' char(conditional)]));

% Find the minimum of the sub-vector of the elements that satisfy the condition
[minVal,minInd] = min(valueVect(condInds));

% The conditional minimum is the same as the minimum, but the index must be
% adjusted to address the element in the original vector, not the
% sub-vector with valid elements
condMinVal = minVal;
condMinInd = condInds(minInd);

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
    plot(axesHandle, valueVect, 'k.');
    plot(axesHandle, condMinInd, condMinVal, 'ro');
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
