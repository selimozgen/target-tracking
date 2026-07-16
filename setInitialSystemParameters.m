%% Parameters for forming and plotting the trajectory
global A G C H Q R T kappa minInf vmax rolloutHorizon gatingChoice Pg Pd betaFA V xdata

T = 1; %sampling time is 1 sec

%Q = diag([0.1^2 0.1^2]); %this is process noise covariance for tracks
%Q = diag([0.5^2 0.5^2]); %this is process noise covariance for tracks
Q = diag([1^2 1^2]); %this is process noise covariance for tracks
%Q = diag([4^2 4^2]);

%R = diag([40^2 40^2]); %this is measurement noise covariance for tracks
R = diag([20^2 20^2]); %this is measurement noise covariance for tracks
%R = diag([10^2 10^2]); %this is measurement noise covariance for tracks
%R = diag([5^2 5^2]); %this is measurement noise covariance for tracks
%R = diag([1^2 1^2]); %this is measurement noise covariance for tracks

%constant velocity model
A = [1 0 T 0; 0 1 0 T; 0 0 1 0; 0 0 0 1]; 
G = [T^2/2 0 T 0; 0 T^2/2 0 T]';
C = [1 0 0 0; 0 1 0 0];
H = [1 0; 0 1];

kappa = 3; %this number determines the standart deviation. (kappa*sigma) kappa = 3,4,5
vmax = 50; %this is the maximum velocity of the aircraft (m/sec). necessary for opening gates
%vmax = 20;

rolloutHorizon = 7; %the rollout algorithm is to apply optimal filter for each measurement and then apply the base algorithm
minInf = -10^10;

gatingChoice = 'ellipsoidal';
%gatingChoice = 'rectangular';

Pg = 0.999; %gating should be large
%Pg = 1;

Pd = 0.99;

%sigmaMult = 1; %this coefficient is used to open large gates while data generation
%NMEASMAX = 7; %this coefficient determines the number of measurements at each time instant

%this is the number of false alarms per area per scan
%betaFA = 1e-04;
%betaFA = 3e-05;
%betaFA = 1e-05;
betaFA = 6e-06;
%betaFA = 3e-06; 
%betaFA = 1e-07; 
%betaFA = 1e-08;
%betaFA = 1e-10;

V = 3000*3000; %the volume of the survaillance region

%% true target
%must be adapted for multiple targets
realTimeLength = 150; %this is the whole scenario time
scenarioLength = 1 + realTimeLength/T; %discrete time instants
numofTargets = 1;
xdata = cell(1,numofTargets);
%if the target will be from the database

targetInstantsCell = cell(1,numofTargets); %this shows the time instants that the target exists
for i = 1:numofTargets
    targetInstantsCell{i} = 1:scenarioLength;
end

if strcmp(useBackupTarget,'Y')
    load ('trueTarget.mat')
    trueTarget = trueTarget(:,1:scenarioLength);
    velx = diff(trueTarget(2,1:scenarioLength))/T;
    vely = diff(trueTarget(3,1:scenarioLength))/T;
    velx = [velx(1) velx];
    vely = [vely(1) vely];
    xdata{1} = [trueTarget ; velx; vely];
    % xdata{1} = x1data;
    % xdata{2} = x2data;
    % xdata{3} = x3data;
else
    x = [1000 1000 17.6777 17.6777]';
    wx = cell(1,numofTargets);
    for i =1:numofTargets
        targetInsLength = length(targetInstantsCell{i});
        w = sqrt(Q)*randn(2,targetInsLength-1);
        for timeStep = 1:targetInsLength-1
            x = A*x + G*w(:,timeStep);
            xdata{i} = [xdata{i} x];
        end
        xdata{i} = [targetInstantsCell{i}; x];
    end  
end
    

