%rollout algorithm with different base policies (PDA, NN)

close all
clear all

%% initialization

%associationType = 'JPDA';
associationType = 'PDA';
%associationType = 'NN';
%associationType = 'GNN';

useBackupMeasurements = 'Y';
%useBackupMeasurements = 'N';

%load 'xdata.mat'
load ('trueTarget.mat')
T = 1; %sampling time is 1 sec
realTimeLength = 150;
scenarioLength = 1 + realTimeLength/T; %from 0 to 150

rolloutHorizon = 3; %the rollout algorithm is to apply optimal filter for each measurement and then apply the base algorithm

setInitialSystemParameters;
kappa = 3;
vmax = 50;
%vmax = 20;

%betaFA = 1e-06;
betaFA = 1e-07;
%betaFA = 1e-08;

V = 1e08;

sigmaMult = 10;
NMEASMAX = 7;
%% true target illustration

numofTargets = 1;
xdata = cell(1,numofTargets);
xdata{1} = [trueTarget ; zeros(2,scenarioLength)];
% xdata{1} = x1data;
% xdata{2} = x2data;
% xdata{3} = x3data;

realTargetLife = zeros(1,numofTargets);
for i = 1:numofTargets
    realTargetLife(i) = size(xdata{i},2);
end

%% measurement generation

Pd = 0.99;

if strcmp(useBackupMeasurements,'N')
    %noise generation for measurements
    Rx = 20^2;
    Ry = 20^2;
    
    vx = cell(1,numofTargets);
    vy = cell(1,numofTargets);
    for i =1:numofTargets
        vx{i}=sqrt(Rx)*randn(1,realTargetLife(i));
        vy{i}=sqrt(Ry)*randn(1,realTargetLife(i));
    end
    save vx.mat vx
    save vy.mat vy
    
    pd = cell(1,numofTargets);
    for i =1:numofTargets
        for j = 1:realTargetLife(i)
            pd{i}(j) = random('Uniform',0,1);
        end
    end
    save pd.mat pd
    
    %% clutter generation inside the gate
    %we need initial system parameters before tracking due to this special way
    %to create measurements
    
    Pg = 0.99; %this is for generating the measurements
    %first open a gate and then generate measurements inside this gate
    Sigma0 = diag([R(1,1) R(2,2) (vmax/kappa)^2 (vmax/kappa)^2]);
    Sigma0 = sigmaMult * Sigma0;
    Sigma1_0 =  A * Sigma0 * A' + G * Q * G';
    S0 = C * Sigma1_0 * C' + H * R * H';
    
    Cdata = [0 1 0 0 0; 0 0 1 0 0];
    targetMeasurementData = cell(numofTargets,scenarioLength);
    targetDatatoPlot = cell(1,numofTargets);
    isTargetDetected = cell(1,numofTargets);
    for i = 1:numofTargets
        for timeStep = 1:realTargetLife(i)
            if pd{i}(timeStep) > Pd
                isTargetDetected{i} = [isTargetDetected{i} 0];
            else
                targetPos = Cdata * xdata{i}(:,timeStep) + [vx{i}(timeStep) vy{i}(timeStep)]';
                targetMeasurementData{i,(xdata{i}(1,timeStep)/T)+1} = targetPos;
                targetDatatoPlot{i} = [targetDatatoPlot{i}  targetPos];
                isTargetDetected{i} = [isTargetDetected{i} 1];
            end
        end
    end
    
    measurementData = cell(1,scenarioLength);
    Nmeasurements = zeros(1,scenarioLength);
    gammaG = chi2inv(Pg,2);
    for timeStep = 1:scenarioLength
        for i=1:numofTargets
            if ~isempty(targetMeasurementData{i,timeStep})
                NmeasurementsTrack = floor(random('Uniform',0,NMEASMAX)); %number of measurements for this track
                Nmeasurements(timeStep) = Nmeasurements(timeStep) + NmeasurementsTrack;
                for j = 1 : NmeasurementsTrack
                    ytilda = randn(2,1);
                    currentStatistic = (ytilda)'*inv(S0)*(ytilda);
                    scaleStat = gammaG/currentStatistic;
                    indScaleStat = random('Uniform',0,scaleStat);
                    measurementData{timeStep}(:,end+1) = targetMeasurementData{i,timeStep} - sqrt(indScaleStat)*ytilda;
                end
            end
        end
    end
    
    
    % adding measurements from the target to the clutter
    for timeStep = 1:scenarioLength
        %Ts(i) = floor(random('Uniform',0,51-epsilon)); %this is the start time for the ith target
        %Ts = 0;
        for i = 1:numofTargets
            if ~isempty(targetMeasurementData{i,timeStep})
                measurementData{timeStep} = [measurementData{timeStep} targetMeasurementData{i,timeStep}];
                Nmeasurements(timeStep) = Nmeasurements(timeStep) +1;
            end
        end
    end
    
    save measurementData.mat measurementData
    save Nmeasurements.mat Nmeasurements
    
    
else  
    %load('vx.mat')
    %load('vy.mat')
    %load pd.mat
    load measurementData.mat
    load Nmeasurements.mat  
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

%% tracking 
NHMAX = 10; %maximum number of hypothesis at each turn
initiatorArrayCell = cell(1,NHMAX); %this array is to hold all the tentative tracks
trackArrayCell = cell(1,NHMAX); %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexesCell = cell(1,NHMAX); %this shows the index of the deleted tracks
trackDataToPlotArrayCell = cell(1,NHMAX); %this array is to hold the tracker output(with history)
NconfirmationsArray = zeros(1,NHMAX); %every hypothesis has a different number of confirmations
Pg = 1; %this is for tracking and different from the Pg used for measurement generation

gatingChoice = 'ellipsoidal';
%gatingChoice = 'rectangular';

Nh = 1; %at the beginning there is only the base hypothesis
indbh = 1;
for timeStep = rolloutHorizon+1:scenarioLength
    actualTimeScore = [];
    outerTimeStep = timeStep-rolloutHorizon;
    actualTime = (outerTimeStep-1)*T;
    actualTimeScore = [actualTimeScore actualTime];
    %% we now gave a decision about rolloutHorizon steps back
    %first we have to decide which hypothesis we will continue with
    
    %now we have decided our hypothesis
    trackArray = trackArrayCell{indbh}; %all the hypothesis might have different track histories
    initiatorArray = initiatorArrayCell{indbh};
    deletedTrackIndexes = deletedTrackIndexesCell{indbh};
    trackDataToPlotArray = trackDataToPlotArrayCell{indbh} ; %for the moment we will keep all the track histories
    Nconfirmations = NconfirmationsArray(indbh);
    
    tracksNotToDelete = 1:length(trackArray);
    tracksNotToDelete(deletedTrackIndexes) = [];%trackers that are not deleted
    Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
    
    %we can start creating the new hypothesis
    measurementArray = measurementData{timeStep-rolloutHorizon}; %holds the current measurement array
    currentNmeasurements= Nmeasurements(timeStep-rolloutHorizon); %number of measurements
    RewardMatrix = (-10^10)*ones(currentNmeasurements,Ntracks);
    cnctMatrix = (-10^10)*ones(currentNmeasurements);
    cnctMatrix = cnctMatrix + (log(betaFA)+10^10)*eye(currentNmeasurements);
    RewardMatrix = [RewardMatrix cnctMatrix];%reward matrix
    
    %kalman prediction for tracks. arrive at xkk_1 and Pkk_1
    for i = tracksNotToDelete
        trackArray(i).state = A * trackArray(i).state;
        disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state')])
        trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Q * G';
    end
    
    [gatingDecisionsTrack,SforGating,yhatforGating]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,...
        C,H,R,kappa,Pg,gatingChoice);
    
    for i=1:Ntracks,
        MeasurementIndices=find(gatingDecisionsTrack(i,:)>0);%indices of measurements in the gate of the track
        S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
        for j = MeasurementIndices
            RewardMatrix(j,i) = log(Pd*exp(-0.5*gatingDecisionsTrack(i,j))/sqrt(det(2*pi*S))/(1-Pd*Pg));%likelihood factor
        end
    end
    [~,associationDecisionsMatrix,Nh] = Murty(RewardMatrix,NHMAX);
    
    trackArrayCell = cell(1,Nh); %this array is to hold all confirmed tracks (even if deleted)
    initiatorArrayCell = cell(1,Nh);
    deletedTrackIndexesCell = cell(1,Nh); %this shows the index of the deleted tracks
    trackDataToPlotArrayCell = cell(1,Nh); %this array is to hold the tracker output(with history)
    NconfirmationsArray = zeros(1,Nh); %every hypothesis has a different number of confirmations
    
    %% track initiation
    tentativeTrackNumber = length(initiatorArray);
    %kalman prediction for initiatiors. arrive at
    %xkk_1 and Pkk_1
    for i = 1:tentativeTrackNumber
        initiatorArray(i).state = A * initiatorArray(i).state;
        initiatorArray(i).covariance = A * initiatorArray(i).covariance * A' + G * Q * G';
        %initiatorArray(i).measurement = C * initiatorArray(i).state;
    end
    
    for indh = 1:Nh
        measurementArray = measurementData{timeStep-rolloutHorizon}; %holds the current measurement array
        currentNmeasurements= Nmeasurements(timeStep-rolloutHorizon); %number of measurements
        
        [trackArrayCell{indh},deletedTrackIndexesCell{indh},trackDataToPlotArrayCell{indh},measurementArray]= updateTracksNN(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisionsMatrix(indh,1:Ntracks),C,H,R,actualTime,gatingDecisionsTrack);

        % C, H and R are sent to calculate innovation covariance
        gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray,C,H,R,kappa,Pg,gatingChoice);
        associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions);
        %disp(['at time ' num2str(actualTime) ' association for tentative tracks are ' num2str(associationDecisions)])
        [initiatorArrayCell{indh},measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions,C,H,R);
        flagsConfirm = checkConfirmTentativeTrack(initiatorArrayCell{indh});
        
        if(sum(flagsConfirm)~=0)
            disp([num2str(sum(flagsConfirm)) ' track was formed at time ' num2str(actualTime) '!'])
        end
        
        flagsDelete = checkDeleteTentativeTrack(initiatorArrayCell{indh});
        outofSystem = flagsConfirm + flagsDelete;
        
        confirmedFlagIndices = find(flagsConfirm==1);
        
        for i = confirmedFlagIndices
            Nconfirmations = Nconfirmations+1;
            tracker = confirmTrack (initiatorArray(i),outerTimeStep);
            trackArrayCell{indh} = [trackArrayCell{indh} tracker];
        end
        
        for i = 1:length(confirmedFlagIndices)
            trackDataToPlot = plotter(initiatorArray(confirmedFlagIndices(i)).state,actualTime);
            trackDataToPlotArrayCell{indh} = [trackDataToPlotArrayCell{indh} trackDataToPlot];
        end
        
        initiatorArrayCell{indh}(outofSystem==1) = [];
        tentativeTrackNumber  = size(measurementArray,2);
        
        % initiate tentative tracks from excess measurements
        for i = 1:tentativeTrackNumber
            initiator = initializer(measurementArray(:,i),R,vmax,kappa);
            initiatorArrayCell{indh} = [initiatorArrayCell{indh} initiator];
        end
        
        NconfirmationsArray(indh) = Nconfirmations;
    end
    %% for all the hypotheses apply the base policy
    score = 10^10; %infinity
    for indh = 1:Nh
        trackArray = trackArrayCell{indh}; %all the hypothesis might have different track histories
        initiatorArray = initiatorArrayCell{indh};
        deletedTrackIndexes = deletedTrackIndexesCell{indh};
        trackDataToPlotArray = trackDataToPlotArrayCell{indh}; %for the moment we will keep all the track histories
        Nconfirmations = NconfirmationsArray(indh);
                
        for innerTimeStep = timeStep-rolloutHorizon+1:timeStep
            actualTime = (innerTimeStep-1)*T;
            actualTimeScore = [actualTimeScore actualTime];
            tracksNotToDelete = 1:length(trackArray);
            tracksNotToDelete(deletedTrackIndexes) = [];%trackers that are not deleted
            Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
            measurementArray = measurementData{innerTimeStep}; %holds the current measurement array
            currentNmeasurements= Nmeasurements(innerTimeStep); %number of measurements
            
            %kalman prediction for trackers. arrive at xkk_1 and Pkk_1
            for i = tracksNotToDelete
                trackArray(i).state = A * trackArray(i).state;
                disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state')])
                trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Q * G';
            end
            
            [gatingDecisions,SforGating,yhatforGating]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,...
                C,H,R,kappa,Pg,gatingChoice);
            
            %NmArray(tracksNotToDelete,timeStep) = sum(gatingDecisions>0,2);
            
            if (strcmp(associationType,'NN')) %nearest neighbor association
                associationDecisions = associateTracks(trackArray,tracksNotToDelete,gatingDecisions);
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,C,H,R,actualTime,gatingDecisions);
                
            elseif  (strcmp(associationType,'GNN')) %global nearest neighbor association
                RewardMatrix = (-10^10)*ones(currentNmeasurements,Ntracks);
                cnctMatrix = (-10^10)*ones(currentNmeasurements);
                cnctMatrix = cnctMatrix + (log(betaFA)+10^10)*eye(currentNmeasurements);
                RewardMatrix = [RewardMatrix cnctMatrix];%reward matrix
                for i=1:Ntracks,
                    MeasurementIndices=find(gatingDecisions(i,:)>0);%indices of measurements in the gate of the track
                    S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
                    for j = MeasurementIndices
                        RewardMatrix(j,i) = log(Pd*exp(-0.5*gatingDecisions(i,j))/sqrt(det(2*pi*S))/(1-Pd*Pg));%likelihood factor
                    end
                end
                [~,associationDecisions] = Auction(RewardMatrix);
                associationDecisions = associationDecisions(1:Ntracks);
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,C,H,R,actualTime);
                
            elseif  (strcmp(associationType,'PDA')) %probabilistic density association
                PDAprobs=zeros(Ntracks,currentNmeasurements+1);%PDA probability matrix
                for i=1:Ntracks,
                    PDAprobs(i,currentNmeasurements+1)=betaFA*(1-Pd*Pg);%No measurement association factor
                    MeasurementIndices=find(gatingDecisions(i,:)>0);%indices of measurements in the gate of the track
                    S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
                    for j = MeasurementIndices
                        PDAprobs(i,j) = Pd*exp(-0.5*gatingDecisions(i,j))/sqrt(det(2*pi*S));%likelihood factor
                    end
                    PDAprobs(i,:) = PDAprobs(i,:)/sum(PDAprobs(i,:));
                end
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,PDAprobs,C,H,R,actualTime);
                
            elseif  (strcmp(associationType,'JPDA')) %joint probabilistic density association
                JPDAprobs = calculateJPDAProbs(Ntracks,gatingDecisions,C,H,R,trackArray,tracksNotToDelete,Pd,Pg);
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,JPDAprobs,C,H,R,actualTime);
            end
            
            %% track initiation
            tentativeTrackNumber = length(initiatorArray);
            %kalman prediction for initiatiors. arrive at
            %xkk_1 and Pkk_1
            for i = 1:tentativeTrackNumber
                initiatorArray(i).state = A * initiatorArray(i).state;
                initiatorArray(i).covariance = A * initiatorArray(i).covariance * A' + G * Q * G';
                %initiatorArray(i).measurement = C * initiatorArray(i).state;
            end
            
            % C, H and R are sent to calculate innovation covariance
            gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray,C,H,R,kappa,Pg,gatingChoice);
            associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions);
            %disp(['at time ' num2str(actualTime) ' association for tentative tracks are ' num2str(associationDecisions)])
            [initiatorArray,measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions,C,H,R);
            flagsConfirm = checkConfirmTentativeTrack(initiatorArray);
            
            if(sum(flagsConfirm)~=0)
                disp([num2str(sum(flagsConfirm)) ' track was formed at time ' num2str(actualTime) '!'])
            end
            
            flagsDelete = checkDeleteTentativeTrack(initiatorArray);
            outofSystem = flagsConfirm + flagsDelete;
            
            confirmedFlagIndices = find(flagsConfirm==1);
            
            for i = confirmedFlagIndices
                Nconfirmations = Nconfirmations+1;
                tracker = confirmTrack (initiatorArray(i),innerTimeStep);
                trackArray = [trackArray tracker];
            end
            
            for i = 1:length(confirmedFlagIndices)
                trackDataToPlot = plotter(initiatorArray(confirmedFlagIndices(i)).state,actualTime);
                trackDataToPlotArray = [trackDataToPlotArray trackDataToPlot];
            end
            
            initiatorArray(outofSystem==1) = [];
            tentativeTrackNumber  = size(measurementArray,2);
            
            % initiate tentative tracks from excess measurements
            for i = 1:tentativeTrackNumber
                initiator = initializer(measurementArray(:,i),R,vmax,kappa);
                initiatorArray = [initiatorArray initiator];
            end
        end
        
        %this score function looks at the mean square distance of the
        %best track to the target and calculates according to this
        %strategy
        for i=1:length(tracksNotToDelete)
            %ismember(actualTimeScore,trackTime)
            iprime = tracksNotToDelete(i);
            trackTime = trackDataToPlotArray(iprime).timeStamp;
            targetTime = trueTarget(1,:);
            trackPosition = trackDataToPlotArray(iprime).state(1:2,ismember(trackTime,targetTime));
            targetPosition = trueTarget(2:3,ismember(targetTime,trackTime));
            scoreDummy = 0;
            for j=1:size(trackPosition,2)
                scoreDummy = scoreDummy + norm(trackPosition(:,j)-targetPosition(:,j));
            end
            scoreDummy = scoreDummy/size(trackPosition,2);
            if score > scoreDummy
                score = scoreDummy;
                indbh = indh;
            end
        end
    end
end

disp(['a total of ' num2str(Nconfirmations) ' track(s) were formed!'])

%% plotting track history at the end of the scenario

axisString = 'xy';
hCell = cell(1,2);
Tstring = ['T1','T2','T3'];
cstring = 'bmkcy';

%plotting positions with time information
for j = 2:3
    hCell{j-1} = figure;
    hold on
    axis([0 300 2000 8000])
    for i = 1:numofTargets
        plot(xdata{i}(1,:),xdata{i}(j,:),cstring(i))
    end
    %legend('T1','T2','T3')
end

if ~isempty(trackDataToPlotArray)
    for j = 1:2
        figure(hCell{j})
        hold on
        axis([0 150 0 3000])
        for k = 1:length(trackArray)
            timeStep = trackDataToPlotArray(k).timeStamp;
            c = [cstring(mod(k-1,4)+1) '.'];
            plot(timeStep,trackDataToPlotArray(k).state(j,:),'.');
        end
        title([axisString(j) ' position of the tracks for ' associationType])
        trackStr = strtrim(cellstr(int2str((1:length(trackArray)).')));
        trackStr = strcat('Track',trackStr);
        %title([axisString(j) ' position of the targets'])
        legend([Tstring(1:numofTargets) , trackStr(:)'], 'Location', 'Best')
        %legend(trackStr{:} , 'Location', 'Best')
    end
end

%plotting results in xy domain with time information
h3 = figure;
%axis([0 10000 0 10000])
axis([0 3000 0 3000])
MSE = 0;
counter = 0;
for timeStep = 1:T:realTimeLength
    hold on
    error = 0;
    for i = 1:numofTargets
        c = [cstring(mod(i-1,4)+1) 'o'];
        xtarget = xdata{i}(2:3,xdata{i}(1,:)==timeStep);
        plot(xtarget(1),xtarget(2),c)
    end
    
    if ~isempty(trackDataToPlotArray)
        for k = 1:length(trackArray)
            timeInd = timeStep == trackDataToPlotArray(k).timeStamp;
            if any(timeInd)
                c = [cstring(mod(k-1,4)+1) '+'];
                xtrack = trackDataToPlotArray(k).state(1:2,timeInd);
                plot(xtrack(1),xtrack(2),c);
                error = norm(xtarget-xtrack);
                MSE = MSE + error;
                counter = counter+1;
            end
        end
        %legend([Tstring(1:numofTargets) , trackStr(1)'], 'Location',
        %'Best') legend(trackStr{:} , 'Location', 'Best')
    end
    
    
    title(['target vs track trajectories ' associationType ' MSE=' num2str(MSE/counter)])
    xlabel('x axis (m)')
    ylabel('y axis (m)')
    
    if ~isempty(measurementData{timeStep/T+1})
        plot(measurementData{timeStep/T+1}(1,:),measurementData{timeStep/T+1}(2,:),'k.')
    end

    %pause(1)
end

