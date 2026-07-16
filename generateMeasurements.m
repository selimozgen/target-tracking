%% measurement generation
if strcmp(useBackupMeasurements,'N')
    %noise generation for measurements
    vx = cell(1,numofTargets);
    vy = cell(1,numofTargets);
    for i =1:numofTargets
        targetInsLength = length(targetInstantsCell{i});
        vx{i}=sqrt(R(1,1))*randn(1,targetInsLength);
        vy{i}=sqrt(R(2,2))*randn(1,targetInsLength);
    end
    
    pd = cell(1,numofTargets);
    for i =1:numofTargets
        targetInsLength = length(targetInstantsCell{i});
        for j = 1:targetInsLength
            pd{i}(j) = random('Uniform',0,1);
        end
    end
    
    %% clutter generation inside the gate
    %we need initial system parameters before tracking due to this special way
    %to create measurements
    
    Cdata = [0 1 0 0 0; 0 0 1 0 0];
    targetMeasurementData = cell(1,scenarioLength);
    targetDatatoPlot = cell(1,numofTargets);
    isTargetDetected = cell(1,numofTargets);
    for i = 1:numofTargets
        for timeStep = targetInstantsCell{i}
            
            if pd{i}(timeStep) > Pd
                isTargetDetected{i} = [isTargetDetected{i} 0];
            else
                targetPos = Cdata * xdata{i}(:,timeStep) + [vx{i}(timeStep) vy{i}(timeStep)]';
                targetMeasurementData{timeStep} = [targetMeasurementData{timeStep} targetPos];
                targetDatatoPlot{i} = [targetDatatoPlot{i} targetPos];
                isTargetDetected{i} = [isTargetDetected{i} 1];
            end
        end
    end
       
    measurementData = cell(1,scenarioLength); 
    %Nmeasurements = zeros(1,scenarioLength);
%     Pg0 = 0.99; %this is for generating the measurements
%     %first open a gate and then generate measurements inside this gate
%     Sigma0 = diag([R(1,1) R(2,2) (vmax/kappa)^2 (vmax/kappa)^2]);
%     Sigma0 = sigmaMult * Sigma0;
%     Sigma1_0 =  A * Sigma0 * A' + G * Q * G';
%     
%     S0 = C * Sigma1_0 * C' + H * R * H';
%     gammaG0 = chi2inv(Pg0,2);
%     %two dimensional gate volume
%     Vg = pi * gammaG0 * sqrt(det(S0)); 

    Sigma0 = diag([R(1,1) R(2,2) (vmax/kappa)^2 (vmax/kappa)^2]);
    Sigma1_0 =  A * Sigma0 * A' + G * Q * G';
    S0 = C * Sigma1_0 * C' + H * R * H';
    Pg0 = 0.9999;
    gammaG0 = chi2inv(Pg0,2);
    measurementsInS0 = [];
    measurementsInS0Number = [];
    %for timeStep = 1:scenarioLength
    for timeStep = 10:scenarioLength
        [clutterPos, NmeasurementsTrack] = clutter(betaFA,V);
        measurementData{timeStep} =  [measurementData{timeStep} clutterPos];
        %NmeasurementsTrack = floor(random('Uniform',0,NMEASMAX)); %number of measurements for this track
        %Nmeasurements(timeStep) = Nmeasurements(timeStep) + NmeasurementsTrack;
        for i=1:numofTargets
            insideGate = zeros(1,NmeasurementsTrack);
            for j = 1 : NmeasurementsTrack
                yMeas = clutterPos(:,j);
                for k = 1:numofTargets
                    if not(isempty(xdata{k}(:,timeStep)))     
                        yReal = Cdata * xdata{k}(:,timeStep);
                        if(yMeas-yReal)'*inv(S0)*(yMeas-yReal)<gammaG0
                            insideGate(j) = 1;
                        end
                    end
                end
            end
            %ytilda = randn(2,1);
            %currentStatistic = (ytilda)'*inv(S0)*(ytilda);
            %scaleStat = gammaG0/currentStatistic;
            %indScaleStat = random('Uniform',0,scaleStat);
            %measurementData{timeStep}(:,end+1) = targetMeasurementData{i,timeStep} - sqrt(indScaleStat)*ytilda;
        end
        insideGate = insideGate == 1;
        measurementsInS0 = [measurementsInS0 clutterPos(:,insideGate)];
        measurementsInS0Number = [measurementsInS0Number sum(insideGate)];
    end

    % adding measurements from the target to the clutter
    for timeStep = 1:scenarioLength
        %Ts(i) = floor(random('Uniform',0,51-epsilon)); %this is the start time for the ith target
        %Ts = 0;
        if ~isempty(targetMeasurementData{timeStep})
            measurementData{timeStep} = [measurementData{timeStep} targetMeasurementData{timeStep}];
            %Nmeasurements(timeStep) = Nmeasurements(timeStep) + size(targetMeasurementData{timeStep},2);
        end
    end
end

% %plotting the measurements
% figure
% hold
% for timeStep = 1:scenarioLength
%     plot(measurementData{timeStep}(1,:),measurementData{timeStep}(2,:),'.')
% end
% xlabel('x(m)')
% ylabel('y(m)')
% title('measurements')