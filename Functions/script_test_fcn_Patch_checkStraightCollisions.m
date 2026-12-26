%script_test_fcn_Patch_checkStraightCollisions
% Script to generate vehicle path and collision data using a straight line
% model of the vehicle behavior. Currently assumes that there is zero
% sideslip angle.

% Notation: px denotes points. For example, p0 is initial point, pc is the
% center point, etc.

%% Revision History
% Original Write of code 
% -- C.Beal
% Functionalized code and added example, creating test suite with
% different cases
% 2022_07_)6-- Shashank Garikipati
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% -- corrected the expected points in Examples 1, 4, 6 and 7, which did not
%    fit the barrels in those examples. The new values were worked out
%    separately, by walking along each barrel's outline in small steps.
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - case B010 makes its own variables, so that it can be run on its own
% - the comments on df and dr were the wrong way round
% - added cases B011 to B013, B016, B017, B019 and B022, and random objects

%% Example 1
% vehicle vertex to object left edge collision with figure num

fig_num = 1;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 5*pi/8;      % initial heading of vehicle (rad)
t_h = 1.5;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.5;       % CG-rear bumper distance (m)
vehicle.df = 3.0;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle1 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle1(1).id = 'qwert';
obstacle1(1).color = [ 0.4 0.4 0.4];
obstacle1(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184];
obstacle1(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+8;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacle1,t_h,fig_num);
ET = toc;

fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(1)
a1 = gca;
f2 = figure(2);
clf
a2 = copyobj(a1,f2);
figure(2)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(collFlags(:),1));
assert(all(abs(collLoc - [-5.7348 29.6786])<0.001,'all'));
%% Example 2
% vehicle vertex to right object edge collision with figure num

fig_num = 3;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 5*pi/8;      % initial heading of vehicle (rad)
t_h = 1.5;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.5;       % CG-rear bumper distance (m)
vehicle.df = 3.0;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle1 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle1(1).id = 'qwert';
obstacle1(1).color = [ 0.4 0.4 0.4];
obstacle1(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184];
obstacle1(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569];

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacle1,t_h,fig_num);
ET = toc;

fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(3)
a1 = gca;
f2 = figure(4);
clf
a2 = copyobj(a1,f2);
figure(4)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(round(collLoc,2),[-4.93 21.74]));

%% Example 3
% object vertex to vehicle edge collision 

fig_num = 5;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle2 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle2(1).id = 'qweit';
obstacle2(1).color = [ 0.4 0.4 0.4];
obstacle2(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-2;
obstacle2(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacle2,t_f,fig_num);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(5)
a1 = gca;
f2 = figure(6);
clf
a2 = copyobj(a1,f2);
figure(6)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(round(collLoc,2),[-6.36 17.12]));

%% Example 4
% vehicle vertex to right object edge collision with figure num

fig_num = 7;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 5*pi/8;      % initial heading of vehicle (rad)
t_h = 1.5;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.5;       % CG-rear bumper distance (m)
vehicle.df = 3.0;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle1 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle1(1).id = 'qwert';
obstacle1(1).color = [ 0.4 0.4 0.4];
obstacle1(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+1;
obstacle1(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569];

obstacle1(2).id = 'qwert';
obstacle1(2).color = [ 0.4 0.4 0.4];
obstacle1(2).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+5;
obstacle1(2).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-8;

obstacle1(3).id = 'qwert';
obstacle1(3).color = [ 0.4 0.4 0.4];
obstacle1(3).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-2;
obstacle1(3).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+8;


% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacle1,t_h,fig_num);
ET = toc;

fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(7)
a1 = gca;
f2 = figure(8);
clf
a2 = copyobj(a1,f2);
figure(8)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(collFlags(:),[1;1;1]));
assert(all(abs(collLoc - [-4.184 21.569; -0.184 13.569; -7.184 29.569])<0.001,'all'));
%% Example 5
% vehicle "misses" object

fig_num = 9;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [1,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle3 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle3(1).id = 'qwwrt';
obstacle3(1).color = [ 0.4 0.4 0.4];
obstacle3(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-8;
obstacle3(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacle3,t_f,fig_num);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(9)
a1 = gca;
f2 = figure(10);
clf
a2 = copyobj(a1,f2);
figure(10)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure near miss point is correct
assert(isequal(round(collLoc,2),[-12.72,18.92]));

%% Example 6
% vehicle "misses" multiple object

fig_num = 11;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [1,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle3 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle3(1).id = 'qwwrt';
obstacle3(1).color = [ 0.4 0.4 0.4];
obstacle3(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-8;
obstacle3(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

obstacle3(2).id = 'qwwrt';
obstacle3(2).color = [ 0.4 0.4 0.4];
obstacle3(2).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+ 5;
obstacle3(2).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

obstacle3(3).id = 'qwwrt';
obstacle3(3).color = [ 0.4 0.4 0.4];
obstacle3(3).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-9;
obstacle3(3).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+7;
% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacle3,t_f,fig_num);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(11)
a1 = gca;
f2 = figure(12);
clf
a2 = copyobj(a1,f2);
figure(12)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure near miss point is correct
assert(isequal(collFlags(:),[0;0;0]));
assert(all(abs(collLoc - [-12.715 18.923; -1.159 16.763; -15.159 28.763])<0.001,'all'));
%% Example 7
% multiple objects => multiple collision and misses

fig_num = 13;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacles(1).id = 'qweot';
obstacles(1).color = [ 0.4 0.4 0.4];
obstacles(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-3;
obstacles(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

% Defineing second obstacle patch
obstacles(2).id = 'qwept';
obstacles(2).color = [ 0.4 0.4 0.4];
obstacles(2).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+3;
obstacles(2).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-13;

% Defineing third obstacle patch
obstacles(3).id = 'qwipt';
obstacles(3).color = [ 0.4 0.4 0.4];
obstacles(3).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-7;
obstacles(3).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+6  ;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacles,t_f,fig_num);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(13)
a1 = gca;
f2 = figure(14);
clf
a2 = copyobj(a1,f2);
figure(14)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision and near miss points are correct
assert(isequal(collFlags(:),[1;1;0]));
assert(all(abs(collLoc - [-7.357 17.122; -1.256 9.6296; -13.159 27.763])<0.001,'all'));

%% BUG B010: an empty rear distance or width was not noticed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The checks looked at the front distance three times
x0 = [2; 8; 6*pi/8; 20]; % x, y (m), heading (rad), speed (m/s)
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
obstacles = fcn_Patch_fillSquareAtPoint([-8 18], 0);
for fieldName = {'dr','w'}
    incompleteVehicle = vehicle;
    incompleteVehicle.(fieldName{1}) = [];
    errorText = '';
    try
        fcn_Patch_checkStraightCollisions(x0,incompleteVehicle,obstacles);
    catch caughtError
        errorText = caughtError.message;
    end
    assert(endsWith(errorText,'empty.'));
end

%% BUG B011: the plot was drawn once per object
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% With 3 objects, 9 patches and 3 paths were drawn on top of each other
close all
obstacles = fcn_Patch_fillSquareAtPoint([20 0; 30 8; 40 -8], [0; 0; 0]);
fcn_Patch_checkStraightCollisions([0; 0; 0; 10], struct('df',3.5,'dr',1.8,'w',2), obstacles, 1, 90011);
fh = findall(groot,'Type','figure','Number',90011);
assert(numel(findall(fh,'Type','patch'))==3);
assert(isscalar(findall(fh,'Type','line','LineStyle','-.')));

%% BUG B012: an object right behind the vehicle had a negative clearance
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The square reaches from x = -22 to -18, and the rear bumper is at x = -1.8
close all
vehicle = struct('df',3.5,'dr',1.8,'w',2);
obstacles = fcn_Patch_fillSquareAtPoint([-20 0], 0);
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions([0; 0; 0; 10], vehicle, obstacles, 1, 90012);
assert(collFlags==0 && collTime==0);
assert(abs(clearance-16.2)<1e-9);
assert(abs(collLoc(1)+18)<1e-9 && abs(bodyCollLoc(1)+1.8)<1e-9);
% The vehicle is drawn where it starts
vehicleBox = findall(groot,'Type','line','LineStyle','-','Color',[0 0 1],'LineWidth',1);
assert(any(arrayfun(@(oneLine) max(abs([min(oneLine.XData) max(oneLine.XData)] - [-1.8 3.5]))<1e-9, vehicleBox)));
% A part beside the vehicle can be closer than the part behind it. This L
% ends 8.2 m behind the bumper, and its long arm passes 0.5 m to the side
shapeL = struct('color',[1 0 0],'pointsX',[-12; -10; -10; 5; 5; -12],'pointsY',[-3; -3; 1.5; 1.5; 3; 3]);
[collFlags,~,~,clearance] = fcn_Patch_checkStraightCollisions([0; 0; 0; 10], vehicle, shapeL);
assert(collFlags==0 && abs(clearance-0.5)<1e-9);

%% BUG B013: the time was wrong when the object covers the rear of the vehicle
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The square reaches from x = -4 to 0 and covers both rear corners, at
% x = -1.8. The front bumper, at x = 3.5, passed there 0.53 s ago
obstacles = fcn_Patch_fillSquareAtPoint([-2 0], 0);
[collFlags,collTime] = fcn_Patch_checkStraightCollisions([0; 0; 0; 10], struct('df',3.5,'dr',1.8,'w',2), obstacles);
assert(collFlags==1 && abs(collTime+0.53)<1e-9);

%% BUG B016, B017 and B022: no objects, columns, and an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
vehicle = struct('df',3.5,'dr',1.8,'w',2);
obstacles = fcn_Patch_fillSquareAtPoint([20 0; 30 8], [0; 0]);
warning('off','all'); % the function warns that there is nothing to do
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions([0; 0; 0; 10], vehicle, obstacles([]));
warning('on','all');
assert(isempty(collFlags) && isempty(collTime) && isempty(collLoc) && isempty(clearance) && isempty(bodyCollLoc));
figuresBefore = numel(findall(groot,'Type','figure'));
[collFlags,collTime,~,clearance] = fcn_Patch_checkStraightCollisions([0; 0; 0; 10], vehicle, obstacles, 1, []);
assert(isequal(size(collFlags),[2 1]) && isequal(size(collTime),[2 1]) && isequal(size(clearance),[2 1]));
assert(numel(findall(groot,'Type','figure'))==figuresBefore); % no plot

%% BUG B019: conditionalMin with a row and a column, or different lengths
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This helper has no test script of its own yet; the examples above use it
warning('off','all'); % it warns that it turns one of the two
[smallest,place] = conditionalMin([3 1 2],[1; 0; 1],'== 1');
assert(smallest==2 && place==3);
[smallest,place] = conditionalMin([3; 1; 2],[1 0 1],'== 1');
assert(smallest==2 && place==3);
warning('on','all');
errorText = '';
try
    conditionalMin([5 4 3 2 1],[1 1 1],'== 1');
catch caughtError
    errorText = caughtError.message;
end
assert(contains(errorText,'Incompatible'));

%% TEST: 300 random objects, checked with a second method
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The object is cut with the strip that the vehicle sweeps, with MATLAB's
% polyshape. What is left of it says when the vehicle gets there; if
% nothing is, the rest of the object says how much room there is
rng(1);
for ith_case = 1:300
    vehicle = struct('df',1+3*rand,'dr',1+2*rand,'w',1+2*rand);
    x0 = [10*randn(2,1); 2*pi*rand; 5+20*rand];
    % A shape with 3 to 8 corners, first as seen from the vehicle
    numCorners = randi([3 8]);
    cornerAngles = (0:numCorners-1)'*2*pi/numCorners + 0.3*rand;
    bodyXY = 3*(0.3+rand(numCorners,1)).*[cos(cornerAngles) sin(cornerAngles)] + [60*rand-15 6*randn];
    turn = [cos(x0(3)) sin(x0(3)); -sin(x0(3)) cos(x0(3))];
    worldXY = bodyXY*turn + x0(1:2)';
    [collFlags,collTime,~,clearance] = fcn_Patch_checkStraightCollisions(x0, vehicle, struct('pointsX',worldXY(:,1),'pointsY',worldXY(:,2)));
    shape = polyshape(bodyXY);
    halfWidth = vehicle.w/2;
    ahead  = intersect(shape, polyshape([-vehicle.dr 1e4 1e4 -vehicle.dr],[-1 -1 1 1]*halfWidth));
    behind = intersect(shape, polyshape([-1e4 -vehicle.dr -vehicle.dr -1e4],[-1 -1 1 1]*halfWidth));
    beside = intersect(shape, polyshape([-vehicle.dr 1e4 1e4 -vehicle.dr],[-1 -1 1 1]*1e4));
    assert(collFlags==(area(ahead)>1e-9));
    if collFlags
        assert(abs(collTime - (min(ahead.Vertices(:,1))-vehicle.df)/x0(4))<1e-6);
    elseif area(behind)>1e-9
        room = -vehicle.dr - max(behind.Vertices(:,1));
        if area(beside)>1e-9
            room = min(room, min(abs(beside.Vertices(:,2)))-halfWidth);
        end
        assert(abs(clearance-room)<1e-6);
    else
        assert(abs(clearance - (min(abs(bodyXY(:,2)))-halfWidth))<1e-6);
    end
end

%%
%%
% %%
%
% getNewData = 1;
% if 1 == getNewData
%     clearvars
%     getNewData = 1;
% end
% 
% % Vehicle trajectory information
% vx = 20;        % longitudinal speed (m/s)
% p0 = [2,8];     % initial position of vehicle (m,m)
% h0 = 5*pi/8;      % initial heading of vehicle (rad)
% tf = 1.5;         % time horizon to check (s)
% % Create a vector of the trajectory information
% x0 = [p0'; h0; vx];
% % Vehicle dimensional information
% vehicle.dr = 2.2;       % CG-rear bumper distance (m)
% vehicle.df = 3.5;        % CG-front bumper distance (m)
% vehicle.w = 2.3;        % vehicle width (m)
% 
% % Plot the points
% figure(1)
% clf
% hold on
% grid on
% axis equal
% plot(p0(1),p0(2),'k*')
% 
% % Generate a trajectory for the given time horizon
% del_t = 0.01;
% t = (0:del_t:tf)';
% d = vx*t;
% N = length(t);
% pv = zeros(N,2);
% pv(:,1) = d*cos(h0) + p0(1);
% pv(:,2) = d*sin(h0) + p0(2);
% % And plot the trajectory
% plot(pv(:,1),pv(:,2),'k-.')
% 
% % Plot the outer limits of the vehicle trajectory
% %plot(pv(:,1)+vehicle.w/2*sin(h0),pv(:,2)-vehicle.w/2*cos(h0),'b');
% plot(pv(:,1)-vehicle.dr*cos(h0)-vehicle.w/2*sin(h0),pv(:,2)-vehicle.dr*sin(h0)+vehicle.w/2*cos(h0),'b');
% plot(pv(:,1)-vehicle.dr*cos(h0)+vehicle.w/2*sin(h0),pv(:,2)-vehicle.dr*sin(h0)-vehicle.w/2*cos(h0),'r');
% %axis([-10+p0(1) 10+p0(1) -10+p0(2) 10+p0(2)])
% 
% % Now determine where the front corners of the vehicle are at each moment
% % plf = zeros(N,2);
% % prf = zeros(N,2);
% % plr = zeros(N,2);
% % prr = zeros(N,2);
% % plf(:,1) = pv(:,1) + vehicle.df*cos(theta+h0) + vehicle.w/2*cos(theta+h0+pi/2);
% % plf(:,2) = pv(:,2) + vehicle.df*sin(theta+h0) + vehicle.w/2*sin(theta+h0+pi/2);
% % prf(:,1) = pv(:,1) + vehicle.df*cos(theta+h0) + vehicle.w/2*cos(theta+h0-pi/2);
% % prf(:,2) = pv(:,2) + vehicle.df*sin(theta+h0) + vehicle.w/2*sin(theta+h0-pi/2);
% % plr(:,1) = pv(:,1) - vehicle.dr*cos(theta+h0) + vehicle.w/2*cos(theta+h0+pi/2);
% % plr(:,2) = pv(:,2) - vehicle.dr*sin(theta+h0) + vehicle.w/2*sin(theta+h0+pi/2);
% % prr(:,1) = pv(:,1) - vehicle.dr*cos(theta+h0) + vehicle.w/2*cos(theta+h0-pi/2);
% % prr(:,2) = pv(:,2) - vehicle.dr*sin(theta+h0) + vehicle.w/2*sin(theta+h0-pi/2);
% % And plot the front corners continuously
% % plot(plf(:,1),plf(:,2),'r-')
% % plot(prf(:,1),prf(:,2),'b-')
% % plot(plr(:,1),plr(:,2),'r-.')
% % plot(prr(:,1),prr(:,2),'b-.')
% % Plot a few of the rear corners
% % inds = 1;%;[1; floor(N/4); floor(N/2); floor(3*N/4)];%
% % for i = 1:length(inds)
% %     plot(pv(inds(i),1),pv(inds(i),2),'ko')
% %     plot([plf(inds(i),1) prf(inds(i),1) prr(inds(i),1) plr(inds(i),1) plf(inds(i),1)],...
% %         [plf(inds(i),2) prf(inds(i),2) prr(inds(i),2) plr(inds(i),2) plf(inds(i),2)],'k');
% % end
% 
% if 1 == getNewData
%     Nobstacles = 3;
%     % Add an obstacle by clicking to generate the points and then turning the
%     % points into a patch object
%     obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
%     obstacles = fcn_Patch_fillBarrelAtPoint(Nobstacles,-pi/16)
% %     for obstacleInd = 1:Nobstacles
% %         
% % %         [xobst,yobst] = ginput;
% % %         obstacles(obstacleInd).pointsX = xobst;
% % %         obstacles(obstacleInd).pointsY = yobst;
% % %         obstacles(obstacleInd).color = [0.4 0.4 0.4];
% %     end
% end
% % Plot the patch object over the trajectory lines using the patch plotting
% % utility
% [h,hpts] = fcn_Patch_plotPatch(obstacles,1);
% axis auto
% 
% %% Check for a collision at the initial configuration
% initial_collision_flag = 0;
% % matA = [vehicle.df*ones(2,1) vehicle.w/2*[1; -1]; -vehicle.dr*ones(2,1) vehicle.w/2*[-1; 1]; vehicle.df vehicle.w/2];
% % matB = [cosd(h0) sind(h0); sind(h0) -cosd(h0)];
% % carBoundBox = matA*matB;
% % 
% % for obstacleInd = 1:Nobstacles
% %     [XI,YI] = polyxpoly(carBoundBox(:,1),carBoundBox(:,2),obstacles(obstacleInd).pointsX([1:end 1]),obstacles(obstacleInd).pointsY([1:end 1]));
% %     
% %     if ~isempty(XI)
% %         initial_collision_flag = 1;
% %         fprintf(1,'Vehicle initial position is in conflict with obstacle %d.\n',obstacleInd);
% %         collisionPoly = intersect(polyshape(carBoundBox(:,1),carBoundBox(:,2)),polyshape(obstacles(obstacleInd).pointsX([1:end 1]),obstacles(obstacleInd).pointsY([1:end 1])));
% %         plot(collisionPoly,'facecolor','red')
% %     end
% % end
% 
% %% Determine the nearest collision
% if 0 == initial_collision_flag
%     tic
%     [collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkStraightCollisions(x0,vehicle,obstacles);
%     ET = toc;
%     
%     fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);
%     
% %plot(pv(:,1)-vehicle.dr*cos(h0)-vehicle.w/2*sin(h0),pv(:,2)-vehicle.dr*sin(h0)+vehicle.w/2*cos(h0),'b');
% %plot(pv(:,1)-vehicle.dr*cos(h0)+vehicle.w/2*sin(h0),pv(:,2)-vehicle.dr*sin(h0)-vehicle.w/2*cos(h0),'r');
%     % Determine the offsets from the collision (or near miss) location in
%     % order to plot the vehicle body in the correct location
%     % Plot the car body
%     for collInd = 1:length(collFlags)
%         plotOffset(1) = bodyCollLoc(collInd,1);
%         if isnan(clearance(collInd))
%             plotOffset(2) = bodyCollLoc(collInd,2);
%         else
%             plotOffset(2) = bodyCollLoc(collInd,2) + sign(bodyCollLoc(collInd,2))*clearance(collInd);
%         end
%         bodyLoc(1,1) = collLoc(collInd,1) + (vehicle.df - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
%         bodyLoc(1,2) = collLoc(collInd,2) + (vehicle.df - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);
%         bodyLoc(2,1) = collLoc(collInd,1) + (vehicle.df - plotOffset(1))*cos(h0) - (-vehicle.w/2-plotOffset(2))*sin(h0);
%         bodyLoc(2,2) = collLoc(collInd,2) + (vehicle.df - plotOffset(1))*sin(h0) + (-vehicle.w/2-plotOffset(2))*cos(h0);
%         bodyLoc(3,1) = collLoc(collInd,1) + (-vehicle.dr - plotOffset(1))*cos(h0) - (-vehicle.w/2-plotOffset(2))*sin(h0);
%         bodyLoc(3,2) = collLoc(collInd,2) + (-vehicle.dr - plotOffset(1))*sin(h0) + (-vehicle.w/2-plotOffset(2))*cos(h0);
%         bodyLoc(4,1) = collLoc(collInd,1) + (-vehicle.dr - plotOffset(1))*cos(h0) - (vehicle.w/2-plotOffset(2))*sin(h0);
%         bodyLoc(4,2) = collLoc(collInd,2) + (-vehicle.dr - plotOffset(1))*sin(h0) + (vehicle.w/2-plotOffset(2))*cos(h0);
%         figure(1)
%         plot(bodyLoc([1:end 1],1),bodyLoc([1:end 1],2),'b-','linewidth',1);
%         
%         % Plot the collision or closest clearance point
%         plot(collLoc(collInd,1),collLoc(collInd,2),'r*')
%         
%         if 1 == collFlags(collInd)
%             fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
%         else
%             fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
%         end
%     end
%     
%     [~,firstColl] = conditionalMin(collTime,collFlags,'== 1');
%     
%     % Create another copy of the figure
%     figure(1)
%     a1 = gca;
%     f2 = figure(2);
%     clf
%     a2 = copyobj(a1,f2);
%     figure(2)
%     axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);
% end