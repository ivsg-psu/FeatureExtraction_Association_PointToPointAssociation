% script_test_fcn_P2P_patchCalcCircularTrajectoryGeometry.m
% tests fcn_P2P_patchCalcCircularTrajectoryGeometry.m
%
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases with known answers
% - the comments on df and dr were the wrong way round
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchCalcCircularTrajectoryGeometry, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case 10001: plot the radii of a left turn
% Vehicle trajectory information
vx = 20;        % longitudinal speed (m/s)
R = 20;         % path radius (m) with sign (+ left, - right)
p0 = [10,-5];     % initial position of vehicle (m,m)
h0 = pi/2;     % initial heading of vehicle (rad)
a0 = 5*pi/180; % vehicle body slip angle (rad)
tf = 1;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; a0; vx; R];
% Vehicle dimensional information
vehicle.dr = 2.2;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Set up a new figure (or clear the existing one)
figure(10001)
clf
hold on
grid on
axis equal

% Plot the vehicle CG at the initial location
plot(p0(1),p0(2),'ko','markersize',8)
% Plot a plus sign over the circle to make something akin to a CG symbol
plot(p0(1),p0(2),'k+','markersize',8)

% Calculate center point of vehicle trajectory circle
pc(1) = p0(1) + R*cos(h0+pi/2);
pc(2) = p0(2) + R*sin(h0+pi/2);

% Generate a trajectory for the given time horizon
del_t = 0.01;
t = (0:del_t:tf)';
theta = vx*t/R + h0-pi/2;
N = length(t);
pv = zeros(N,2);
pv(:,1) = R*cos(theta) + pc(1);
pv(:,2) = R*sin(theta) + pc(2);
% Plot the trajectory
plot(pv(:,1),pv(:,2),'k-.')

% Calculate the various pertinent radii and corner points of the vehicle
[radii,vehicleBB,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry(x0,vehicle);

% Parse out which radii are which
Rinside = sign(R)*radii(1);
RoutsideFront = sign(R)*radii(2);
RoutsideRear = sign(R)*radii(3);
Rmin = sign(R)*radii(6);
Rmax = sign(R)*radii(7);

% Calculate the offset to the angular position based on the back end of the
% vehicle (in order to plot the extra portion of the clearance curves)
rear_offset = 1.1*sign(R)*atan2(-vehicle.dr,sign(R)*R+vehicle.w/2);
% Create an angular range over which to plot the various radii
theta_arcs = linspace(rear_offset,theta(end),100);
% Plot the various radii 
plot(Rinside*cos(theta_arcs) + pc(1),Rinside*sin(theta_arcs) + pc(2),'-','color',[0.7 0.7 0.7]);
plot(RoutsideFront*cos(theta_arcs) + pc(1),RoutsideFront*sin(theta_arcs) + pc(2),'-','color',[0.7 0.7 0.7]);
plot(RoutsideRear*cos(theta_arcs) + pc(1),RoutsideRear*sin(theta_arcs) + pc(2),'-','color',[0.7 0.7 0.7]);
plot(Rmin*cos(theta_arcs) + pc(1),Rmin*sin(theta_arcs) + pc(2),'r-');
plot(Rmax*cos(theta_arcs) + pc(1),Rmax*sin(theta_arcs) + pc(2),'b-');

% Finally, plot the vehicle body over the top of it all
plot(vehicleBB([1:4 1],1),vehicleBB([1:4 1],2),'k.-')
% If the inner tangent is the limiting inner radii, plot the tangent point
if 5 == radiiFlags(1)
    plot(vehicleBB(5,1),vehicleBB(5,2),'r*')
end

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case 20001: a left turn without body slip
% The vehicle is at (10,-5) and heads up (+Y), so it turns around the point
% (-10,-5), 20 m to its left. All the distances can be worked out by hand.
vehicle = struct('df',3.5,'dr',2.2,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
[radii,vehicleBB,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20],vehicle);
% The corners: left front, right front, right rear, left rear; then the
% point of the left side that is closest to the center of the turn
expectedXY = [8.85 -1.5; 11.15 -1.5; 11.15 -7.2; 8.85 -7.2; 8.85 -5];
assert(max(abs(vehicleBB - expectedXY),[],'all')<1e-9);
% Their distances from the center, then the smallest and the largest
expectedRadii = [hypot(18.85,3.5) hypot(21.15,3.5) hypot(21.15,2.2) hypot(18.85,2.2) 18.85 18.85 hypot(21.15,3.5)];
assert(max(abs(radii(:)' - expectedRadii))<1e-9);
assert(isequal(radiiFlags(:)',[5 2])); % smallest at the side, largest at the right front corner

%% TEST case 20002: the same vehicle in a right turn
% The center is now 20 m to its right, at (30,-5): left and right swap
vehicle = struct('df',3.5,'dr',2.2,'w',2.3);
[radii,vehicleBB,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; -20],vehicle);
assert(max(abs(vehicleBB(5,:) - [11.15 -5]))<1e-9);
expectedRadii = [hypot(21.15,3.5) hypot(18.85,3.5) hypot(18.85,2.2) hypot(21.15,2.2) 18.85 18.85 hypot(21.15,3.5)];
assert(max(abs(radii(:)' - expectedRadii))<1e-9);
assert(isequal(radiiFlags(:)',[5 1])); % largest at the left front corner

%% TEST case 20003: with a lot of body slip, a corner is closest to the center
% At 30 degrees of slip, the point of the side's line that is closest to the
% center is 20*sin(30 deg) = 10 m from the CG along the vehicle, beyond
% either bumper. So there is no such point on the side, and its radius is NaN
vehicle = struct('df',3.5,'dr',2.2,'w',2.3);
[radii,vehicleBB,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; pi/6; 20; 20],vehicle);
assert(size(vehicleBB,1)==4);
assert(isnan(radii(5)));
cornerRadii = hypot(vehicleBB(:,1)+10, vehicleBB(:,2)+5)';
assert(max(abs(radii(1:4) - cornerRadii))<1e-9);
assert(abs(radii(6) - min(cornerRadii))<1e-9 && abs(radii(7) - max(cornerRadii))<1e-9);
assert(abs(radii(radiiFlags(1)) - radii(6))<1e-9 && abs(radii(radiiFlags(2)) - radii(7))<1e-9);

%% TEST case 20004: with a figure number, the results are plotted
figNum = 20004;
rng(1);
fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20], struct('df',3.5,'dr',2.2,'w',2.3), FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20005: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchCalcCircularTrajectoryGeometry([1; 2; 3], struct('df',3.5,'dr',2.2,'w',2.3)), 'P2P:patchCalcCircularTrajectoryGeometry:badState'
    @() fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 0], struct('df',3.5,'dr',2.2,'w',2.3)), 'P2P:patchCalcCircularTrajectoryGeometry:badState'
    @() fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 2; 20; 20], struct('df',3.5,'dr',2.2,'w',2.3)), 'P2P:patchCalcCircularTrajectoryGeometry:badState'
    @() fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20], struct('df',3.5,'dr',2.2)), 'P2P:patchCalcCircularTrajectoryGeometry:badVehicle'
    };
for ith_case = 1:size(badCases,1)
    errorID = '';
    try
        badCases{ith_case,1}();
    catch caughtError
        errorID = caughtError.identifier;
    end
    assert(strcmp(errorID,badCases{ith_case,2}));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% FAST case 80001: fast mode gives the same answers, and no figure
figuresBefore = numel(findall(groot,'Type','figure'));
normalAnswers = cell(1,3);
fastAnswers = cell(1,3);
rng(1);
[normalAnswers{:}] = fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20], struct('df',3.5,'dr',2.2,'w',2.3), FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20], struct('df',3.5,'dr',2.2,'w',2.3), FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20], struct('df',3.5,'dr',2.2,'w',2.3), FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchCalcCircularTrajectoryGeometry([10; -5; pi/2; 0; 20; 20], struct('df',3.5,'dr',2.2,'w',2.3), FigNum=-1);
end
fastTime = toc(fastTimer);
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',1000*normalTime/numCalls,1000*fastTime/numCalls);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% (none yet)

%% Fail conditions
if 1==0
    % (none: the wrong inputs are tested above)
end

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)
