function patchStruct = fcn_Patch_insertPoints(patchStruct,pointArray)
% fcn_Patch_insertPoints
% Inserts a set of points into a patch structure, preserving the CCCW
% ordering of the points such that a patch graphics object can be plotted
%
% FORMAT:
%
%       updatedPatch = fcn_Patch_insertPoints(patchStruct,pointArray)
%
% INPUTS:
%
%      patchStruct: a structure containing subfields of X and Y coordinates
%      in the following form
%           patchArray{i_patch}.X
%           patchArray{i_patch}.Y
%      Note that i_patch denotes an array of patch structures. Each
%      structure will be plotted separately.
%      pointArray: an N x 2 matrix with column-wise X and Y coordinates
%                  of points to insert into the patch
%
% OUTPUTS:
%
%      patchStruct: the updated patch structure with the points added
%
% DEPENDENCIES:
%
%      fcn_Patch_determineAABB
%
%      ## NOT CURRENTLY USED: fcn_Patch_checkInputsToFunctions
%
% EXAMPLES:
%
%       See the script: script_test_fcn_Patch_insertPoints.m for a full test
%       suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history:
%     2022_01_25
%     -- wrote the code
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     - each point goes into the side where it adds the least length; the old
%     rule, next to the nearest point, often made an outline that crosses
%     itself (B018)
%     - a third point just to the left of the first two no longer makes the
%     patch clockwise (B018)
%     - prints nothing (B023)

flag_do_debug = 0; % Flag to plot the results for debugging
flag_check_inputs = 1; % Flag to perform input checking

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    
end


%% check input arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_check_inputs == 1
    % Are there the right number of inputs?
    if nargin ~= 2
        error('Incorrect number of input arguments')
    end
    
    % Check to see that there were any points provided
    if isempty(pointArray)
        warning('Empty array of points to add, nothing to do.');
        return
    end
    
    % Check the point array input
    if size(pointArray,2) ~= 2
        error('Wrong format for point array input')
    end
end



%% Main body of the code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
NumPoints = size(pointArray,1);


for i = 1:NumPoints
    if flag_do_debug
        % Address the proper figure
        figure(11);
        clf
        hold on
        hp = patch(patchStruct.pointsX,patchStruct.pointsY,patchStruct.color);
        hpts = plot(patchStruct.pointsX,patchStruct.pointsY,'k*');
        for j = 1:length(patchStruct.pointsX)
            hlab = text(patchStruct.pointsX(j)+1,patchStruct.pointsY(j),num2str(j));
        end
        plot(pointArray(i,1),pointArray(i,2),'rd')
    end
    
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
        if flag_do_debug
            fprintf('New point goes after point %d\n',insertAfter);
        end
        patchStruct.pointsX = [patchStruct.pointsX(1:insertAfter); pointArray(i,1); patchStruct.pointsX(insertAfter+1:end)];
        patchStruct.pointsY = [patchStruct.pointsY(1:insertAfter); pointArray(i,2); patchStruct.pointsY(insertAfter+1:end)];
    end
    if flag_do_debug
        pause;
        % Address the proper figure
        figure(11);
        clf
        hold on
        hp = patch(patchStruct.pointsX,patchStruct.pointsY,patchStruct.color);
        hpts = plot(patchStruct.pointsX,patchStruct.pointsY,'k*');
        for j = 1:length(patchStruct.pointsX)
            hlab = text(patchStruct.pointsX(j)+2,patchStruct.pointsY(j)+1,num2str(j));
        end
    end
end

% Update the axis-aligned bounding box (aabb)
patchStruct = fcn_Patch_determineAABB(patchStruct);


%% Any debugging?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_debug
    % Nothing in here yet
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end
end

