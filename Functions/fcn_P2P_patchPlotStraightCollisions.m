function fcn_P2P_patchPlotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle, h0, options)
% fcn_P2P_patchPlotStraightCollisions
% Plots a vehicle on a straight path at the moment it hits each object, or
% passes closest to it. Its inputs come from
% fcn_P2P_patchCheckStraightCollisions
%
% FORMAT:
%
%       fcn_P2P_patchPlotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle, h0, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      collFlags: an N x 1 vector of flags denoting whether there is a
%           collision with each of the objects
%      collLoc: a N x 2 vector of collision locations, where N is the
%           number of patch objects and the columns are the x and y
%           coordinates of the collision. Elements of the location matrix
%           will be set to NaN if there is no overlap with the vehicle
%           path.
%       clearance: an N x 1 vector of minimum clearance distances between
%           the vehicle and the patch objects, where N is the number of
%           patch objects. Elements of the clearance vector will be set to
%           NaN if there is a collision with the object.
%       bodyCollLoc: an N x 2 vector of collision locations in vehicle body
%           fixed coordinates, where N is the number of patch objects and
%           the columns are the x and y coordinates of the collision.
%           Elements of the location matrix will be set to NaN if there is
%           no overlap with the vehicle path
%       vehicle: [1x1] cell struct with vehicle properties
%       h0: [1x1] scalar, representing initial heading of the vehicle
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: the number of the figure to plot into. Default is []: a new
%      figure. If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      (none)
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchPlotStraightCollisions
%       for a full test suite.
%
% This function was written by Shashank Garikipati
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_07_06
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - fixed an index error when the flags are a column, as described above
% - corrected the header, which described another function
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - draws the vehicle in its place when the object is right behind it (B012)
% - an empty figure number opens a new figure (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_plotStraightCollisions, and brought to the form of the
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
    collFlags
    collLoc
    clearance
    bodyCollLoc
    vehicle
    h0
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
    numObjects = numel(collFlags);
    if ~isequal(size(collLoc),[numObjects 2]) || ~isequal(size(bodyCollLoc),[numObjects 2]) || numel(clearance)~=numObjects
        error('P2P:patchPlotStraightCollisions:badCollisions','collFlags, collLoc, clearance and bodyCollLoc must each have one row per object.');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchPlotStraightCollisions:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchPlotStraightCollisions:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchPlotStraightCollisions:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchPlotStraightCollisions:badVehicle','Vehicle width empty.');
    end
    if ~isnumeric(h0) || ~isscalar(h0)
        error('P2P:patchPlotStraightCollisions:badHeading','h0 must be one angle (rad).');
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
if isempty(axesHandle)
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

flag_mediumRes = true; % draw the hood, the windshield and the roof too

grid(axesHandle,'on')
hold(axesHandle,'on')
axis(axesHandle,'equal')
for collInd = 1:length(collFlags)
    plotOffset(1) = bodyCollLoc(collInd,1);
    if isnan(clearance(collInd))
        plotOffset(2) = bodyCollLoc(collInd,2);
    elseif bodyCollLoc(collInd,1) < 0
        % The object is right behind the vehicle: the clearance is measured
        % along the vehicle, from the rear bumper
        plotOffset(1) = bodyCollLoc(collInd,1) - clearance(collInd);
        plotOffset(2) = bodyCollLoc(collInd,2);
    else
        plotOffset(2) = bodyCollLoc(collInd,2) + sign(bodyCollLoc(collInd,2))*clearance(collInd);
    end
    bodyLoc(1,1) = collLoc(collInd,1) + (vehicle.df - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
    bodyLoc(1,2) = collLoc(collInd,2) + (vehicle.df - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);
    bodyLoc(2,1) = collLoc(collInd,1) + (vehicle.df - plotOffset(1))*cos(h0) - (-vehicle.w/2-plotOffset(2))*sin(h0);
    bodyLoc(2,2) = collLoc(collInd,2) + (vehicle.df - plotOffset(1))*sin(h0) + (-vehicle.w/2-plotOffset(2))*cos(h0);
    bodyLoc(3,1) = collLoc(collInd,1) + (-vehicle.dr - plotOffset(1))*cos(h0) - (-vehicle.w/2-plotOffset(2))*sin(h0);
    bodyLoc(3,2) = collLoc(collInd,2) + (-vehicle.dr - plotOffset(1))*sin(h0) + (-vehicle.w/2-plotOffset(2))*cos(h0);
    bodyLoc(4,1) = collLoc(collInd,1) + (-vehicle.dr - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
    bodyLoc(4,2) = collLoc(collInd,2) + (-vehicle.dr - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);

    plot(axesHandle,bodyLoc([1:end 1],1),bodyLoc([1:end 1],2),'b-','linewidth',1);

    if flag_mediumRes
        body1Loc(1,1) = collLoc(collInd,1) + (vehicle.df - plotOffset(1))*cos(h0) - (((vehicle.w/2-(1/2)*vehicle.w/2))-plotOffset(2))*sin(h0);
        body1Loc(1,2) = collLoc(collInd,2) + (vehicle.df - plotOffset(1))*sin(h0) + (((vehicle.w/2-(1/2)*vehicle.w/2))-plotOffset(2))*cos(h0);
        body1Loc(2,1) = collLoc(collInd,1) + ((vehicle.df-(1/3.5)*vehicle.df) - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
        body1Loc(2,2) = collLoc(collInd,2) + ((vehicle.df-(1/3.5)*vehicle.df) - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);
        body1Loc(3,1) = collLoc(collInd,1) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
        body1Loc(3,2) = collLoc(collInd,2) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);
        body1Loc(4,1) = collLoc(collInd,1) + (-vehicle.dr - plotOffset(1))*cos(h0) - ((vehicle.w/2-(1/2)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body1Loc(4,2) = collLoc(collInd,2) + (-vehicle.dr - plotOffset(1))*sin(h0) + ((vehicle.w/2-(1/2)*vehicle.w/2)-plotOffset(2))*cos(h0);

        body1Loc(5,1) = collLoc(collInd,1) + (-vehicle.dr - plotOffset(1))*cos(h0) - (((-vehicle.w/2+(1/2)*vehicle.w/2))-plotOffset(2))*sin(h0);
        body1Loc(5,2) = collLoc(collInd,2) + (-vehicle.dr - plotOffset(1))*sin(h0) + (((-vehicle.w/2+(1/2)*vehicle.w/2))-plotOffset(2))*cos(h0);
        body1Loc(6,1) = collLoc(collInd,1) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - plotOffset(1))*cos(h0) - (-vehicle.w/2-plotOffset(2))*sin(h0);
        body1Loc(6,2) = collLoc(collInd,2) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - plotOffset(1))*sin(h0) + (-vehicle.w/2-plotOffset(2))*cos(h0);
        body1Loc(7,1) = collLoc(collInd,1) + ((vehicle.df-(1/3.5)*vehicle.df) - plotOffset(1))*cos(h0) - (-vehicle.w/2-plotOffset(2))*sin(h0);
        body1Loc(7,2) = collLoc(collInd,2) + ((vehicle.df-(1/3.5)*vehicle.df) - plotOffset(1))*sin(h0) + (-vehicle.w/2-plotOffset(2))*cos(h0);
        body1Loc(8,1) = collLoc(collInd,1) + (vehicle.df - plotOffset(1))*cos(h0) - (((-vehicle.w/2+(1/2)*vehicle.w/2))-plotOffset(2))*sin(h0);
        body1Loc(8,2) = collLoc(collInd,2) + (vehicle.df - plotOffset(1))*sin(h0) + (((-vehicle.w/2+(1/2)*vehicle.w/2))-plotOffset(2))*cos(h0);
        plot(axesHandle,body1Loc([1:end 1],1),body1Loc([1:end 1],2),'k','linewidth',1);

        body2Loc(1,1) = collLoc(collInd,1) + ((vehicle.df-(1/3)*vehicle.df) - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
        body2Loc(1,2) = collLoc(collInd,2) + ((vehicle.df-(1/3)*vehicle.df) - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);
        body2Loc(2,1) = collLoc(collInd,1) + ((vehicle.df-(1/3.8)*vehicle.df) - plotOffset(1))*cos(h0) - ((vehicle.w/2-(1/2)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body2Loc(2,2) = collLoc(collInd,2) + ((vehicle.df-(1/3.8)*vehicle.df) - plotOffset(1))*sin(h0) + ((vehicle.w/2-(1/2)*vehicle.w/2)-plotOffset(2))*cos(h0);
        body2Loc(3,1) = collLoc(collInd,1) + ((vehicle.df-(1/3.8)*vehicle.df) - plotOffset(1))*cos(h0) - ((-vehicle.w/2+(1/2)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body2Loc(3,2) = collLoc(collInd,2) + ((vehicle.df-(1/3.8)*vehicle.df) - plotOffset(1))*sin(h0) + ((-vehicle.w/2+(1/2)*vehicle.w/2)-plotOffset(2))*cos(h0);
        body2Loc(4,1) = collLoc(collInd,1) + ((vehicle.df-(1/3)*vehicle.df) - plotOffset(1))*cos(h0) - ((-vehicle.w/2)-plotOffset(2))*sin(h0);
        body2Loc(4,2) = collLoc(collInd,2) + ((vehicle.df-(1/3)*vehicle.df) - plotOffset(1))*sin(h0) + ((-vehicle.w/2)-plotOffset(2))*cos(h0);

        body2Loc(5,1) = collLoc(collInd,1) + ((vehicle.df-(1/1.8)*vehicle.df) - plotOffset(1))*cos(h0) - ((-vehicle.w/2+(1/4)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body2Loc(5,2) = collLoc(collInd,2) + ((vehicle.df-(1/1.8)*vehicle.df) - plotOffset(1))*sin(h0) + ((-vehicle.w/2+(1/4)*vehicle.w/2)-plotOffset(2))*cos(h0);
        body2Loc(6,1) = collLoc(collInd,1) + ((vehicle.df-(1/1.8)*vehicle.df) - plotOffset(1))*cos(h0) - ((vehicle.w/2-(1/4)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body2Loc(6,2) = collLoc(collInd,2) + ((vehicle.df-(1/1.8)*vehicle.df) - plotOffset(1))*sin(h0) + ((vehicle.w/2-(1/4)*vehicle.w/2)-plotOffset(2))*cos(h0);

        plot(axesHandle,body2Loc([1:end 1],1),body2Loc([1:end 1],2),'k','linewidth',1);

        body3Loc(1,1) = collLoc(collInd,1) + ((-vehicle.dr/6) - plotOffset(1))*cos(h0) - ((vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body3Loc(1,2) = collLoc(collInd,2) + ((-vehicle.dr/6) - plotOffset(1))*sin(h0) + ((vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*cos(h0);
        body3Loc(2,1) = collLoc(collInd,1) + ((-vehicle.dr/6) - plotOffset(1))*cos(h0) - (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body3Loc(2,2) = collLoc(collInd,2) + ((-vehicle.dr/6) - plotOffset(1))*sin(h0) + (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*cos(h0);
        body3Loc(3,1) = collLoc(collInd,1) + ((-vehicle.dr/1.5) - plotOffset(1))*cos(h0) - (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body3Loc(3,2) = collLoc(collInd,2) + ((-vehicle.dr/1.5) - plotOffset(1))*sin(h0) + (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*cos(h0);
        body3Loc(4,1) = collLoc(collInd,1) + ((-vehicle.dr/1.4) - plotOffset(1))*cos(h0) - (-plotOffset(2))*sin(h0);
        body3Loc(4,2) = collLoc(collInd,2) + ((-vehicle.dr/1.4) - plotOffset(1))*sin(h0) + (-plotOffset(2))*cos(h0);
        body3Loc(5,1) = collLoc(collInd,1) + ((-vehicle.dr/1.5) - plotOffset(1))*cos(h0) - ((vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*sin(h0);
        body3Loc(5,2) = collLoc(collInd,2) + ((-vehicle.dr/1.5) - plotOffset(1))*sin(h0) + ((vehicle.w/2-(1.5/4)*vehicle.w/2)-plotOffset(2))*cos(h0);

        plot(axesHandle,body3Loc([1:end 1],1),body3Loc([1:end 1],2),'k','linewidth',1);

        if 0 == collFlags(collInd)
            a = sqrt((body1Loc(1,1) - collLoc(collInd,1))^2 + (body1Loc(1,2) - collLoc(collInd,2))^2);
            b = sqrt((body1Loc(4,1) - collLoc(collInd,1))^2 + (body1Loc(4,2) - collLoc(collInd,2))^2);
            if b > a
                quiver(axesHandle,body1Loc(1,1),body1Loc(1,2) ,collLoc(collInd,1) - body1Loc(1,1),collLoc(collInd,2) - body1Loc(1,2),0,'k','linewidth',1);
            else
                quiver(axesHandle,body1Loc(4,1),body1Loc(4,2) ,collLoc(collInd,1) - body1Loc(4,1),collLoc(collInd,2) - body1Loc(4,2),0,'k','linewidth',1);
            end
        end
    end

    % Plot the collision or closest clearance point
    plot(axesHandle,collLoc(collInd,1),collLoc(collInd,2),'r*')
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
