function fcn_P2P_pointsCheckInputsToFunctions(variable, variableType, options)
% fcn_P2P_pointsCheckInputsToFunctions
% Checks the variable types commonly used in the Dataset class to ensure that
% they are correctly formed. This function is typically called at the top
% of most Dataset class functions. The input is a variable and a string
% defining the "type" of the variable. This function checks to see that
% they are compatible. For example, the 'dataset' type variables in the class
% function are N x 2 arrays of [x y] pairs; if someone had a dataset variable
% called "data_example", they could check that this fit the dataset type by
% calling fcn_P2P_pointsCheckInputsToFunctions(dataset_example,'dataset'). This
% function would then check that the array was N x 2, and if it was not, it
% would send out an error warning.
%
% FORMAT:
%
%       fcn_P2P_pointsCheckInputsToFunctions(variable, variableType, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      variable: the variable to check
% 
%      variableType: a string representing the variable type to
%      check. Any other string is refused. The current strings are:
%
%            'dataset' - checks that the dataset type is N x 2 with N>=1
%
%            'station' - checks that the station type is N x 1 and is a
%            number.
% 
%            'stations' - checks that the station type is N x 1 and is a
%            number, with N >= 2
% 
%            'path'  - checks that the path type is N x 2 with N>=2
% 
%            'path2or3D'  - checks that the path type is N x 2 or N x 3, with N>=2
% 
%            'elevated_path'  - checks that the elevated path type is N x 3 
%            with N>=2
% 
%            'paths'  - checks that the path type is N x 2 with N>=3
% 
%            'traversal' - checks if a structure with X, Y, Z, and Station,
%            and that each has an N x 1 vector within all of same length.
%            Further, the Station field must be strictly increasing.
% 
%            'traversals' - checks if a structure containing a subfield
%            that is a cell array of traveral{i}, e.g. "data.traversal{3}",
%            with each traversal also meeting traversal requirements.
% 
%      Note that the variableType is not case sensitive: for
%      example, 'station' and 'Station' or 'STAtion' all give the same
%      result.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: accepted as in the other functions, but this function has
%      nothing to plot. Default is []. If set to -1, skips the checks of
%      variableType itself, and debugging.
%
% OUTPUTS:
%
%      No explicit outputs, but produces MATLAB error outputs if conditions
%      not met, with explanation within the error outputs of the problem.
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsCheckInputsToFunctions
%       for a full test suite.
%
% This function was written on 2021_01_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2021_01_06
% - first write of the code moving this functionality out of
%   fcn_Path_FindOrthogonalScatterFromPathToPaths.m
%
% 2021_01_07
% - fixed errors in comments as 'traversals' description was missing
% - created 'path' and 'paths' checks
%
% 2021_03_06
% - created 'elevated_path' checks
%
% 2021_03_20
% - created 'path2or3D' checks
% - updated traversal type to allow above as type, added comments
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - the 'traversals' check calls this function for each traversal; it
%   called a PathClass function that no longer exists
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - checks the 'dataset' type, and refuses a type that is not in the
%   list; before, both passed whatever the variable was (B021)
% - an empty variable is refused with this function's own message (B021)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_checkInputsToFunctions, and brought to the form of the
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
    variable
    variableType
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
    % Check the string input, make sure it is characters
    if ~ischar(variableType)
        error('P2P:pointsCheckInputsToFunctions:badType','The variableType input must be a string type, for example: ''Path'' ');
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

% Grab the variable name
variable_name = inputname(1);

% Make the variable lower case
variableType = lower(variableType);

% A type that is not in the list would pass every check below
known_types = {'dataset','station','stations','path','path2or3d','elevated_path','paths','traversal','traversals'};
if ~any(strcmp(variableType,known_types))
    error('The variable type ''%s'' is not known. The types are: %s.',variableType,strjoin(known_types,', '));
end

%% Dataset
% Must be an N x 2 with N>=1
if strcmpi(variableType,'dataset')
    if (size(variable,2)~=2) || size(variable,1)<1 || ~isnumeric(variable)
        error('The %s input must be a dataset type, namely an N x 2 vector with N>=1',variable_name);
    end
end

%% Station
if strcmpi(variableType,'station')
    % Check the station input
    if size(variable,1)<1 || (size(variable,2)~=1) || ~isnumeric(variable)
        error('The %s input must be a station type, namely an N x 1 vector with N>=1',variable_name);
    end
end

%% Stations
if strcmpi(variableType,'stations')
    % Check the station input type (e.g. stations must be a station)
    if (size(variable,2)~=1) || ~isnumeric(variable)
        error('The %s input must be a stations type, namely an N x 1 vector with N>1',variable_name);
    end

    % Check the station input row length
    if size(variable,1)==1
        error('The %s input must be a stations type, namely an N x 1 vector with N>1',variable_name);
    end
end

%% Path
% Must be an N x 2 with N>=2
if strcmpi(variableType,'path')
    % Check the paths input type (e.g. paths must be a matrix of numbers)
    if (size(variable,2)~=2) || ~isnumeric(variable)
        error('The %s input must be a path type, namely an N x 2 vector with N>=2',variable_name);
    end

    % Check the paths input row length
    if size(variable,1)<2
        error('The %s input must be a path type, namely an N x 2 vector with N>=2',variable_name);
    end
end

%% path2or3D
% Must be an N x 2 or N x 3, with N>=2
if strcmpi(variableType,'path2or3D')
    % Check the paths input type (e.g. paths must be a matrix of numbers)
    if (size(variable,2)~=2 && size(variable,2)~=3) || ~isnumeric(variable)
        error('The %s input must be a path2or3D type, namely an N x 2 or N x 3 vector with N>=2',variable_name);
    end

    % Check the paths input row length
    if size(variable,1)<2
        error('The %s input must be a path2or3D type, namely an N x 2 or N x 3 vector with N>=2',variable_name);
    end
end

%% Elevated Path
% Must be a N x 3 with N>=2
if strcmpi(variableType,'elevated_path')
    % Check the elevated paths input type (e.g. elevated paths must be a matrix of numbers)
    if (size(variable,2)~=3) || ~isnumeric(variable)
        error('The %s input must be a elevated path type, namely an N x 3 vector with N>=2',variable_name);
    end

    % Check the paths input row length
    if size(variable,1)<2
        error('The %s input must be a elevated path type, namely an N x 3 vector with N>=2',variable_name);
    end
end

%% Paths
% Must be an N x 2 with N>=3
if strcmpi(variableType,'paths')
    % Check the paths input type (e.g. paths must be a matrix of numbers)
    if (size(variable,2)~=2) || ~isnumeric(variable)
        error('The %s input must be a paths type, namely an N x 2 vector with N>=3',variable_name);
    end

    % Check the paths input row length
    if size(variable,1)<3
        error('The %s input must be a paths type, namely an N x 2 vector with N>=3',variable_name);
    end
end

%% Traversal
if strcmpi(variableType,'traversal')
    % Check the reference_traversal subfields exist
    try
        X_central = variable.X;
        Y_central = variable.Y;
        Z_central = variable.Z;
        Station_central = variable.Station;
    catch
        error('The %s input must be a traversal type, namely being a structure with fields X, Y, Z, and Station, each N x 1 numeric arrays. The fields were not found. ',variable_name);
    end

    % Check that all are numeric
    if  ~isnumeric(X_central) ||  ~isnumeric(Y_central) ||  ~isnumeric(Z_central) ||  ~isnumeric(Station_central)
        error('The %s input must be a traversal type, namely a structure with fields X, Y, Z, and Station, each N x 1 numeric arrays. At least one data field is non-numeric.',variable_name);
    end

    % Check that all are 1-dimensional columns
    if (length(X_central(1,:))~=1) || (length(Y_central(1,:))~=1) || (length(Z_central(1,:))~=1) ||  (length(Station_central(1,:))~=1)
        error('The %s input must be a traversal type, namely a structure with fields X, Y, Z, and Station, each N x 1 numeric arrays. At least one data field has multiple columns.',variable_name);
    end

    % Check that their lengths are all the same
    if (length(X_central(:,1))~=length(Y_central(:,1))) || ((length(X_central(:,1))~=length(Z_central(:,1))))  || ((length(X_central(:,1))~=length(Station_central(:,1))))
        warning('The %s input has variables whose lengths do not match. See the workspace for variable information.',variable_name);
        fprintf(1,'\tX length is: %.0d.\n',length(X_central(:,1)));
        fprintf(1,'\tY length is: %.0d.\n',length(Y_central(:,1)));
        fprintf(1,'\tZ length is: %.0d.\n',length(Z_central(:,1)));
        fprintf(1,'\tStation length is: %.0d.\n',length(Station_central(:,1)));
        error('The %s input must be a traversal type, namely a structure with fields X, Y, Z, and Station, each N x 1 numeric arrays. The lengths do not match.',variable_name);
    end

    % Make sure the station field is sorted
    if ~issorted(Station_central,'strictascend')
        error('The Station field on the %s input must be strictly increasing',variable_name);
    end
end

%% Traversals
if strcmpi(variableType,'traversals')
    % Check the all_traversals variables
    try
        test = variable.traversal{1}; %#ok<NASGU>
    catch
        error('The variable: %s is expected to be a traversals type, and must a subfield called traversal which is a cell array (e.g. variable.traversal{2}). An array was not found.',variable_name);
    end

    for i_traversal = 1:length(variable.traversal)
        try
        fcn_P2P_pointsCheckInputsToFunctions(...
            variable.traversal{i_traversal},'traversal');
        catch ME
            error('The variable: %s is expected to be a traversals type, and must have a subfield called traversal which is a cell array; for eexample: variable.traversal{2}. An error in structure type was found in the %.0d index. The detail is: %s',variable_name,i_traversal,ME.message);
        end
    end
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
    % Nothing to plot here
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
