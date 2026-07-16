function initiator = initializer(initiatingMeasurement,R,vmax,kappa)
initiator = struct('trackState',1,... %only allocated. will be used when track is confimed
    'collectedMeasurements', 1,... % number of collected measurements
    'missedMeasurements',0,...
    'age',1,... % to show the age of the initiator
    'measurement',[],...
    'state',zeros(4,1),... 
    'covariance', zeros(4,4));
initiator.state(1:2,1) = initiatingMeasurement; %single point initiation
initiator.covariance = diag([R(1,1) R(2,2) (vmax/kappa)^2 (vmax/kappa)^2]);
end




