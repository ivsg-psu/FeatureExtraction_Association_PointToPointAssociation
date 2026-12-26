function patchStruct = fcn_P2P_patchInsertPoints(patchStruct, pointArray, options)
% fcn_P2P_patchInsertPoints
% Inserts a set of points into a patch, keeping its points in order around it,
% counter-clockwise, so that it can be plotted as a closed outline
%
% FORMAT:
%
%       patchStruct = fcn_P2P_patchInsertPoints(patchStruct, pointArray, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      patchStruct: one patch, a structure with at least the fields pointsX
%      and pointsY, each an N x 1 vector (m), or empty
%
%      pointArray: an N x 2 matrix with column-wise X and Y coordinates
%      of points to insert into the patch
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the patch, with the new points as
%      stars. Default is []: no plot. If set to -1, skips any input checking
%      or debugging, and plots nothing.
%
% OUTPUTS:
%
%      patchStruct: the updated patch structure with the points added
%
% DEPENDENCIES:
%
%      fcn_P2P_patchDetermineAABB
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchInsertPoints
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
% - each point goes into the side where it adds the least length; the old
%   rule, next to the nearest point, often made an outline that crosses
%   itself (B018)
% - a third point just to the left of the first two no longer makes the
%   patch clockwise (B018)
% - prints nothing (B023)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_insertPoints, and brought to the form of the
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
    patchStruct
    pointArray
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
    if ~isstruct(patchStruct) || ~isscalar(patchStruct) || ~all(isfield(patchStruct,{'pointsX','pointsY'}))
        error('P2P:patchInsertPoints:badPatch','patchStruct must be one patch: a structure with the fields pointsX and pointsY.');
    end
    if ~isempty(pointArray) && (~isnumeric(pointArray) || size(pointArray,2) ~= 2)
        error('P2P:patchInsertPoints:badPoints','Wrong format for point array input: it must be an N x 2 matrix.');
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

% Check to see that there were any points provided
if isempty(pointArray)
    warning('P2P:patchInsertPoints:noPoints','Empty array of points to add, nothing to do.');
    return
end

NumPoints = size(pointArray,1);


for i = 1:NumPoints

    % If there are no existing points, start the points array
    if isempty(patchStruct.pointsX)
        patchStruct.pointsX = pointArray(i,1);
        patchStruct.pointsY = pointArray(i,2);
        % If there is only one point, there is no sense of an ordering, so just
        % add the point to the point vectors
    elseif 1 == length(patchStruct.pointsX)
        patchStruct.pointsX = [patchStruct.pointsX(1:end); pointArray(i,1)];
        patchStruct.pointsY = [patchStruct.pointsY(1:end); pointArray(i,2)];
        % If there are two points, need to determine whether the third point
        % is to the right or left of the existing line segment
    elseif 2 == length(patchStruct.pointsX)
        crossProd = cross([patchStruct.pointsX(2,1) - patchStruct.pointsX(1,1);...
            patchStruct.pointsY(2,1) - patchStruct.pointsY(1,1); 0],...
            [pointArray(i,1) - patchStruct.pointsX(1,1);...
            pointArray(i,2) - patchStruct.pointsY(1,1); 0]);
        % If the cross product is negative, the point is to the right of the line segment
        % formed by the existing two points and should go in between the two existing points
        if 0 > crossProd(3)
            patchStruct.pointsX = [patchStruct.pointsX(1); pointArray(i,1); patchStruct.pointsX(2)];
            patchStruct.pointsY = [patchStruct.pointsY(1); pointArray(i,2); patchStruct.pointsY(2)];
            % Otherwise, the point is to the left of the segment and can go after the existing
            % two points
        else
            patchStruct.pointsX = [patchStruct.pointsX; pointArray(i,1)];
            patchStruct.pointsY = [patchStruct.pointsY; pointArray(i,2)];
        end
    else
        % Put the point into the side of the patch where it makes the
        % outline longer by the least. For points around a convex shape, the
        % shortest way around is the one that does not cross itself, so
        % this keeps them in order whatever order they come in
        pointsXY = [patchStruct.pointsX patchStruct.pointsY];
        nextXY = pointsXY([2:end 1],:);
        addedLength = vecnorm(pointsXY - pointArray(i,:),2,2) + ...
            vecnorm(nextXY - pointArray(i,:),2,2) - vecnorm(nextXY - pointsXY,2,2);
        [~,insertAfter] = min(addedLength);
        patchStruct.pointsX = [patchStruct.pointsX(1:insertAfter); pointArray(i,1); patchStruct.pointsX(insertAfter+1:end)];
        patchStruct.pointsY = [patchStruct.pointsY(1:insertAfter); pointArray(i,2); patchStruct.pointsY(insertAfter+1:end)];
    end
end

% Update the axis-aligned bounding box (aabb)
patchStruct = fcn_P2P_patchDetermineAABB(patchStruct);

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
    patchColor = [0.6 0.6 0.6];
    if isfield(patchStruct,'color') && ~isempty(patchStruct.color)
        patchColor = patchStruct.color;
    end
    patch(axesHandle, patchStruct.pointsX, patchStruct.pointsY, patchColor);
    plot(axesHandle, pointArray(:,1), pointArray(:,2), 'k*');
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
