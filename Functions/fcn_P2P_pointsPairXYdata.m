function [pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyDataA, xyDataB, options)
% fcn_P2P_pointsPairXYdata
% Determines the closest pairs of matching X,Y data points from two
% different data sets of (potentially) different length. The algorithm uses
% a "mutual" pairing approach, where the nearest neighbor point is computed
% for each point in each data set and then the matches between the closest
% points are paired up. The matched pairs are listed in a single matrix,
% followed by unmatched pairs from data set A and then data set B. The
% unmatched data points are padded with NaN values. The number of matched
% points as well as number of unmatched points from data set A and data set
% B are returned.
%
%
% FORMAT:
%
%       [pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyDataA, xyDataB, ...
%           (MaxDistance=maxDistance), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      xyDataA: an N x 2 matrix with [X Y] data in each row.
%      xyDataB: an N x 2 matrix with [X Y] data in each row.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      MaxDistance: points that are farther apart than this are not
%      partners. Default is inf: no limit.
%
%      FigNum: a figure number to plot both sets, with a line between
%      partners. Default is []: no plot. If set to -1, skips any input
%      checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      pairedXYdata: an N x 4 matrix with [X1 Y1 X2 Y2] data in each row
%      numMatches: the number of mutual matches in data sets A and B
%      nonMatchesA: the number of points in data set A without a mutual match
%      nonMatchesB: the number of points in data set B without a mutual match
%
% DEPENDENCIES:
%
%      knnsearch, from MATLAB's Statistics and Machine Learning Toolbox
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsPairXYdata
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
% 2026_12_24 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - fixed an index error when data set B has more points than data set A
%
% 2026_12_26 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - when one set is empty, the points of the other are returned, without
%   partners; before, they were lost (B025)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_pairXYdata, and brought to the form of the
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
    xyDataA
    xyDataB
    options.MaxDistance = inf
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
    if ~isnumeric(xyDataA) || size(xyDataA,2) ~= 2
        error('P2P:pointsPairXYdata:badDataA','XY Dataset A does not contain two coordinates in a column-oriented matrix');
    end
    if ~isnumeric(xyDataB) || size(xyDataB,2) ~= 2
        error('P2P:pointsPairXYdata:badDataB','XY Dataset B does not contain two coordinates in a column-oriented matrix');
    end
    if ~isnumeric(options.MaxDistance) || ~isscalar(options.MaxDistance) || ~(options.MaxDistance>=0)
        error('P2P:pointsPairXYdata:badOption','The MaxDistance option must be one number, 0 or more.');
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

% Binary compatibility analysis (mutually nearest neighbor points)
% First, associate data points in the sets using a nearest neighbor search
if isempty(xyDataA) || isempty(xyDataB)
    % Without points on both sides, there are no neighbors
    idxAtoB = zeros(0,1);
    idxBtoA = zeros(0,1);
else
    [idxAtoB,distAtoB] = knnsearch(xyDataB,xyDataA);
    idxBtoA = knnsearch(xyDataA,xyDataB);
end

% Find mutual matches between nearest neighbors. These points are "most" in
% agreement in that they are mutual nearest neighbor matches. Also check
% the distance between matches to make sure they are appropriately matched
% (one flag per point in data set A, so that it can pick rows of xyDataA)
mutualA = zeros(size(xyDataA,1),1);
for i = 1:length(idxAtoB)
    if(idxBtoA(idxAtoB(i)) == i && distAtoB(i) <= options.MaxDistance)
        mutualA(i) = 1;
    end
end

% Determine the number of matches made for output
numMatches = sum(mutualA);

% Determine the mutual match indices on the vector idxBtoA
mutualB = zeros(size(xyDataB,1),1);
mutualB(idxAtoB(mutualA==1)) = 1;

% Organize the matches in a 4-column output matrix
pairedXYdata = [xyDataA(idxBtoA(idxAtoB(mutualA==1)),:), xyDataB(idxAtoB(mutualA==1),:)];

% Determine the number of non-matches in A
nonMatchesA = size(xyDataA,1) - numMatches;
nonMatchesB = size(xyDataB,1) - numMatches;

% Append the non-matched points at the end of the matrix
pairedXYdata = [pairedXYdata; xyDataA(mutualA == 0,:) nan(nonMatchesA,2)];
pairedXYdata = [pairedXYdata; nan(nonMatchesB,2) xyDataB(mutualB == 0,:)];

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
    plot(axesHandle, xyDataA(:,1), xyDataA(:,2), 'bo');
    plot(axesHandle, xyDataB(:,1), xyDataB(:,2), 'r.', 'MarkerSize', 12);
    partnerX = [pairedXYdata(1:numMatches,[1 3]) nan(numMatches,1)]';
    partnerY = [pairedXYdata(1:numMatches,[2 4]) nan(numMatches,1)]';
    plot(axesHandle, partnerX(:), partnerY(:), 'k-');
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
