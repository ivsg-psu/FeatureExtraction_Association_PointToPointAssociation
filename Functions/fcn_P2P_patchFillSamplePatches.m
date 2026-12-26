function samplePatches = fcn_P2P_patchFillSamplePatches(options)
% fcn_P2P_patchFillSamplePatches
% Produces a pre-defined array of sample patche structures or loads an
% existing dataset from a file.
%
% FORMAT:
%
%       samplePatches = fcn_P2P_patchFillSamplePatches((FileName=fileName), ...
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
%      FileName: the name of a .mat file to load the patches from. Default
%      is '': the built-in patches.
%
%      FigNum: a figure number to plot the patches. Default is []: no plot.
%      If set to -1, skips any input checking or debugging, and plots
%      nothing.
%
% OUTPUTS:
%
%      samplePatches: a structure array of patches
%
% DEPENDENCIES:
%
%      fcn_P2P_patchPlotPatch
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchFillSamplePatches
%       for a full test suite.
%
% This function was written on 2022_01_28 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2020_01_28
% - wrote the code
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_fillSamplePatches, and brought to the form of the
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
    options.FileName = ''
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
    if ~(ischar(options.FileName) || isstring(options.FileName))
        error('P2P:patchFillSamplePatches:badOption','The FileName option must be the name of a file.');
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

if strlength(options.FileName) > 0
    % The user has provided a file name
    if ~isfile(options.FileName) && ~exist(options.FileName,'file')
        error('P2P:patchFillSamplePatches:noFile','No file exists at the specified location');
    end
    loadedData = load(options.FileName);
    loadedNames = fieldnames(loadedData);
    if numel(loadedNames) ~= 1
        error('P2P:patchFillSamplePatches:badFile','Specified file is not formatted for loading a patch structure array: it must hold one variable.');
    end
    samplePatches = loadedData.(loadedNames{1});
else
    % Create the empty scalar structure for the patches
    samplePatches = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

    % Create a test patch that is orange and very vaguely round
    samplePatches(1).id = 'bafded';       % Give it a unique identifier
    samplePatches(1).color = [1 0.6 0.3]; % Set the color to orange
    samplePatches(1).primitive = 'irregular'; % By default, set the primitive shape to 'irregular'
    % Add some points
    samplePatches(1).pointsX = [50.8640552995392; 58.2373271889401; 72.0622119815668; 68.6059907834101; 55.2419354838710];
    samplePatches(1).pointsY = [74.2335766423358; 66.9343065693431; 72.4817518248175; 85.3284671532847; 88.8321167883212];

    % Create a test patch that is gray and very vaguely rectangular
    samplePatches(2).id = 'cefdab';
    samplePatches(2).color = [0.6 0.6 0.6];
    samplePatches(2).primitive = 'irregular';
    % Add some points
    samplePatches(2).pointsX = [69.7580645161290; 86.3479262672811; 83.1221198156682; 79.6658986175115; 72.5230414746544; 69.2972350230415];
    samplePatches(2).pointsY = [8.83211678832116; 20.2189781021898; 28.1021897810219; 24.8905109489051; 21.3868613138686; 17.8832116788321];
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
    fcn_P2P_patchPlotPatch(samplePatches,FigNum=figNum);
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
