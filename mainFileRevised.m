%Multi TT with PDA, NN, GNN, JPDA

close all
clear all

%associationType = 'JPDA';
%associationType = 'PDA';
%associationType = 'NN';
associationType = 'GNN';

%% true target illustration

load 'xdata.mat'
T = 4; %sampling time is 4 sec
realTimeLength = 300;
scenarioLength = 1 + realTimeLength/T; %from 0 to 75

numofTargets = 3;
xdata = cell(1,numofTargets);
xdata{1} = x1data;
xdata{2} = x2data;
xdata{3} = x3data;

cstring = 'cybmk';

realTargetLife = zeros(1,numofTargets);
for i = 1:numofTargets
    realTargetLife(i) = size(xdata{i},2);
end

figure
hold
axis([0 10000 0 10000])
for i = 1:numofTargets
    plot(xdata{i}(2,:),xdata{i}(3,:),cstring(i))
end
title('real target trajectories')
legend('T1','T2','T3')
xlabel('x axis (m)')
ylabel('y axis (m)')

axisString = 'xy';
%plotting positions with time information
for j = 2:3
    figure
    hold
    axis([0 300 2000 8000])
    for i = 1:numofTargets
        plot(xdata{i}(1,:),xdata{i}(j,:),[cstring(i) '.'])
    end
    title([axisString(j-1) ' position of the targets'])
    legend('T1','T2','T3')
end


%% clutter generation
%betaFA = 1e-06;
betaFA = 1e-07;
%betaFA = 1e-08;

V = 1e08;

% measurementData = cell(1,scenarioLength);
% Nmeasurements = zeros(1,scenarioLength);
% for timeStep = 1:scenarioLength
%     [measurementData{timeStep}, Nmeasurements(timeStep)]=clutter(betaFA,V);
% end
% save measurementData.mat measurementData
% save Nmeasurements.mat Nmeasurements

load measurementData.mat
load Nmeasurements.mat

%% measurement generation

Pd = 0.9;
%noise generation for measurements
Rx = 50^2;
Ry = 50^2;

vx = cell(1,numofTargets);
vy = cell(1,numofTargets);
for i =1:numofTargets
    vx{i}=sqrt(Rx)*randn(1,realTargetLife(i));
    vy{i}=sqrt(Ry)*randn(1,realTargetLife(i));
end
save vx.mat vx
save vy.mat vy

% load('vx.mat')
% load('vy.mat')

pd = cell(1,numofTargets);
for i =1:numofTargets
    for j = 1:realTargetLife(i)
        pd{i}(j) = random('Uniform',0,1);
    end
end
save pd.mat pd

%load pd.mat


Cdata = [0 1 0 0 0; 0 0 1 0 0];
targetMeasurementData = cell(numofTargets,scenarioLength);
targetDatatoPlot = cell(1,numofTargets);
isTargetDetected = cell(1,numofTargets);
for i = 1:numofTargets
    for timeStep = 1:realTargetLife(i)
        if pd{i}(timeStep) > Pd
            isTargetDetected{i} = [isTargetDetected{i} 0];
        else
            targetMeasurementData{i,(xdata{i}(1,timeStep)/T)+1} = Cdata * xdata{i}(:,timeStep) + [vx{i}(timeStep) vy{i}(timeStep)]';
            targetDatatoPlot{i} = [targetDatatoPlot{i}  Cdata * xdata{i}(:,timeStep) + [vx{i}(timeStep) vy{i}(timeStep)]'];
            isTargetDetected{i} = [isTargetDetected{i} 1];
        end
    end
end

%plotting noisy measurements in x-y direction
figure
hold
axis([0 10000 0 10000])
for i = 1:numofTargets
    plot(targetDatatoPlot{i}(1,:),targetDatatoPlot{i}(2,:),[cstring(i) '.'])
end
title('sensor output')
legend('T1','T2','T3')
xlabel('x axis (m)')
ylabel('y axis (m)')

%plotting noisy measurements with time information
for j = 1:2
    figure
    hold
    axis([0 300 2000 8000])
    for i = 1:numofTargets
        detectedIndices = find(isTargetDetected{i}==1);
        plot(xdata{i}(1,detectedIndices),targetDatatoPlot{i}(j,:),[cstring(i) '.'])
    end
    title([axisString(j) ' measurements in MTT illustration'])
    legend('T1','T2','T3')
end

%adding measurements from the target to the clutter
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

setInitialSystemParameters;
initiatorArray = []; %this array is to hold all the tentative tracks
trackArray = []; %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexes = []; %this shows the index of the deleted tracks
trackDataToPlotArray = []; %this array is to hold the tracker output(with history)
kappa = 3;
vmax = 100;
Pg = 0.99;

gatingChoice = 'ellipsoidal';
%gatingChoice = 'rectangular';

Nconfirmations = 0;

% figure
% axis([0 10000 0 10000])
% title('measurements and tracker gates','Interpreter','Latex')
% xlabel('x(m)')
% ylabel('y(m)')
% grid on; hold on;
for timeStep = 1:scenarioLength      
    %% tracker  
    %cla;
    actualTime = (timeStep-1)*T;
    tracksNotToDelete = 1:length(trackArray);
    tracksNotToDelete(deletedTrackIndexes) = [];%trackers that are not deleted
    Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
    measurementArray = measurementData{timeStep}; %holds the current measurement array
    currentNmeasurements= Nmeasurements(timeStep); %number of measurements
 
    %kalman prediction for trackers. arrive at xkk_1 and Pkk_1
    for i = tracksNotToDelete
        trackArray(i).state = A * trackArray(i).state;
        disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state')])
        trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Q * G';
    end
    [gateDecisions,SforGating,yhatforGating]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,...
        C,H,R,kappa,Pg,gatingChoice);
    
    if (strcmp(associationType,'NN')) %nearest neighbor association
        associationDecisions = associateTracks(trackArray,tracksNotToDelete,gateDecisions);
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,C,H,R,actualTime);
        
    elseif  (strcmp(associationType,'GNN')) %global nearest neighbor association
        RewardMatrix = (-10^10)*ones(currentNmeasurements,Ntracks);
        cnctMatrix = (-10^10)*ones(currentNmeasurements);
        cnctMatrix = cnctMatrix + (log(betaFA)+10^10)*eye(currentNmeasurements);
        RewardMatrix = [RewardMatrix cnctMatrix];%reward matrix
        for i=1:Ntracks,
            MeasurementIndices=find(gateDecisions(i,:)>0);%indices of measurements in the gate of the track
            S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
            for j = MeasurementIndices
                RewardMatrix(j,i) = log(Pd*exp(-0.5*gateDecisions(i,j))/sqrt(det(2*pi*S))/(1-Pd*Pg));%likelihood factor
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
            MeasurementIndices=find(gateDecisions(i,:)>0);%indices of measurements in the gate of the track
            S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';  
            for j = MeasurementIndices
                PDAprobs(i,j) = Pd*exp(-0.5*gateDecisions(i,j))/sqrt(det(2*pi*S));%likelihood factor
            end
            PDAprobs(i,:) = PDAprobs(i,:)/sum(PDAprobs(i,:));
        end        
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,PDAprobs,C,H,R,actualTime);
        
    elseif  (strcmp(associationType,'JPDA')) %joint probabilistic density association
        TracksPossibleAssociations=cell(1,Ntracks);%Cell array holding the possible associations for the tracks
        TracksNofPossibleAssociations=zeros(1,Ntracks);%Array holding the number of possible associations to the tracks
        for i=1:Ntracks,
            MeasurementIndices=find(gateDecisions(i,:)>0);%indices of measurements in the gate of the track
            TracksPossibleAssociations{i}=[0 MeasurementIndices];%all possible associations to the track. 0 represents no measurement association
            TracksNofPossibleAssociations(i)=length(MeasurementIndices)+1;%number of all possible associations
        end
        Nhypotheses=prod(TracksNofPossibleAssociations);%Number of all possible hypotheses (both valid and invalid hypotheses)
        JPDAhypothesisMatrix=zeros(Nhypotheses,Ntracks);%Hypotheses matrix. Each row represents a hypothesis. Each column represents a track.
        %Elements keep the index of the measurement associated to the track for the
        %hypothesis with zero representing no measurement association for the corresponding track (column).
        HypothesisProbabilities=ones(Nhypotheses,1);% Hypotheses probabilities
        
        IndexMatrix=zeros(Nhypotheses,Ntracks);%This is an index matrix that will be useful in generating all possible hypotheses
        Numbers=0:(Nhypotheses-1);
        ModeNumber=Nhypotheses;
        for i=1:Ntracks,
            ModeNumber=ModeNumber/TracksNofPossibleAssociations(i);
            IndexMatrix(:,i)=floor(Numbers/ModeNumber)+1;
            Numbers=rem(Numbers,ModeNumber);
        end
        %Check the IndexMatrix to see what it looks like.
        
        for i=1:Ntracks,%For all tracks
            TrackPossibleAssociations=TracksPossibleAssociations{i};%Get the possible associations to the track
            TrackNofPossibleAssociations=TracksNofPossibleAssociations(i);%Get the number of possible associations
            
            ProbabilityFactors=zeros(TrackNofPossibleAssociations,1);%Probability factors for calculating the probabilities
            
            S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';  
            for j=1:TrackNofPossibleAssociations,%For all possible associations
                MeasurementIndex=TrackPossibleAssociations(j);%Get the index of the measurement associated (it can be nonzero of zero)
                if MeasurementIndex>0 %Track is associated to a measurement
                    ProbabilityFactors(j)=Pd*exp(-0.5*gateDecisions(i,MeasurementIndex))/sqrt(det(2*pi*S));%likelihood factor
                else %Track is not associated to a measurement
                    ProbabilityFactors(j)=1-Pd*Pg;%No measurement association factor
                end
            end
            JPDAhypothesisMatrix(:,i)=TrackPossibleAssociations(IndexMatrix(:,i));%Fill in the associations corresponding to the tracks
            HypothesisProbabilities=HypothesisProbabilities.*ProbabilityFactors(IndexMatrix(:,i));%Update the hypothesis probabilities
        end
        HypothesisProbabilities=HypothesisProbabilities.*(betaFA.^(-sum(JPDAhypothesisMatrix>0,2)));%Multiply with the false alarm terms
        %(m-sum(JPDAhypothesisMatrix>0,2)) is number of false alarms for the
        %hypotheses. Since m is constant for all hypotheses, it was deleted above
        for i=1:currentNmeasurements,
            HypothesisProbabilities(sum(JPDAhypothesisMatrix==i,2)>1)=0;%set the probability of infeasible hypotheses to zero
            % The number sum(JPDAhypothesisMatrix==i,2) is the number the ith measurement appears in each
            % hypothesis. If that number is greater than 1, the hypothesis is
            % invalid i.e., a measurement is associated to more than one track
        end
        HypothesisProbabilities=HypothesisProbabilities/sum(HypothesisProbabilities); %Normalize the probabilities
        
        JPDAprobs=zeros(Ntracks,currentNmeasurements+1);%JPDA probability matrix
        %Rows represent tracks
        %Columns represent associations. Last column represents no measurement
        %association.
        for i=1:Ntracks,%For all tracks
            TrackPossibleAssociations=TracksPossibleAssociations{i};%Get the possible associations to the track
            TrackNofPossibleAssociations=TracksNofPossibleAssociations(i);%Get the number of possible associations
            for j=1:TrackNofPossibleAssociations,
                MeasIndex=TrackPossibleAssociations(j);
                if MeasIndex>0 %Track is associated to a measurement
                    JPDAprobs(i,MeasIndex)=sum(HypothesisProbabilities(IndexMatrix(:,i)==j));%Sum the corresponding elements in the list of  hypothesis probabilities to obtain the corresponding probability
                else %Track is not associated to a measurement
                    JPDAprobs(i,currentNmeasurements+1)=sum(HypothesisProbabilities(IndexMatrix(:,i)==j));%Sum the corresponding elements in the list of  hypothesis probabilities to obtain the corresponding probability
                end
            end
        end
        %JPDA Probabilities calculated. QED
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,JPDAprobs,C,H,R,actualTime);
    end
    
%     plot(measurementData{timeStep}(1,:),measurementData{timeStep}(2,:),'.')
%     index = 0;
%     for k = tracksNotToDelete
%         index = index +1;
%         if strcmp(gatingChoice,'rectangular')
%             gate = zeros(2,5);
%             sigmax = sqrt(SforGating(1,1,index));
%             sigmay = sqrt(SforGating(2,2,index));
%             gate(:,1) = yhatforGating(:,index) + kappa * [sigmax sigmay]';
%             gate(:,2) = yhatforGating(:,index) + kappa * [sigmax -sigmay]';
%             gate(:,3) = yhatforGating(:,index) + kappa * [-sigmax -sigmay]';
%             gate(:,4) = yhatforGating(:,index) + kappa * [-sigmax sigmay]';
%             gate(:,5) = yhatforGating(:,index) + kappa * [sigmax sigmay]';
%             plot(gate(1,:), gate(2,:),'k')
%             
%             %here we need the gamma number to calculate this
%             %ellipse
%         elseif strcmp(gatingChoice,'ellipsoidal')
%             gammaG = chi2inv(Pg,2);
%             [eigV,eigD] = eig(SforGating(:,:,index));
%             [gateX gateY] = calculateEllipse(yhatforGating(1,index), yhatforGating(2,index),...
%                 sqrt(gammaG*eigD(1,1)),  sqrt(gammaG*eigD(2,2)), atand(eigV(2,1)/eigV(1,1)),30);
%             plot(gateX,gateY,'k')
%         end
%     end
    %pause(0.2);
    %cla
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
    gateDecisions = gatingTentativeTracks(initiatorArray,measurementArray,C,H,R,kappa,Pg,gatingChoice);
    associationDecisions = associateTentativeTracks(initiatorArray,gateDecisions);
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
        tracker = confirmTrack (initiatorArray(i),timeStep);
        trackArray = [trackArray tracker];
    end
    
    for i = 1:length(confirmedFlagIndices)
        trackerDataToPlot = plotter(initiatorArray(confirmedFlagIndices(i)).state,actualTime);
        trackDataToPlotArray = [trackDataToPlotArray trackerDataToPlot];
    end
       
    initiatorArray(find(outofSystem==1)) = [];
    tentativeTrackNumber  = size(measurementArray,2);
    
    % initiate tentative tracks from excess measurements
    for i = 1:tentativeTrackNumber
        initiator = initializer(measurementArray(:,i),R,vmax,kappa);
        initiatorArray = [initiatorArray initiator];
    end 
    
    % to observe the tracker covariances when they are first built
%     tentativeTrackNumber = length(initiatorArray);
%     for i = 1:tentativeTrackNumber
%         gammaG = chi2inv(Pg,2);
%         [eigV,eigD] = eig(initiatorArray(i).covariance(1:2,1:2));
%         [gateX gateY] = calculateEllipse(initiatorArray(i).state(1), initiatorArray(i).state(2),...
%             sqrt(gammaG*eigD(1,1)),  sqrt(gammaG*eigD(2,2)), atand(eigV(2,1)/eigV(1,1)),30);
%         plot(gateX,gateY,'r')
%     end
end
 
disp(['a total of ' num2str(Nconfirmations) ' track(s) were formed!'])

%% plotting tracker history at the end of the scenario
if ~isempty(trackDataToPlotArray)
    for j = 1:2
        figure
        hold
        axis([0 300 2000 8000])
        for k = 1:length(trackArray)           
            c = [cstring(mod(k-1,4)+1) '.'];
            plot(trackDataToPlotArray(k).timeStamp,trackDataToPlotArray(k).state(j,:),c);
        end
        title([axisString(j) ' position of the tracks for ' associationType])
        trackerStr = strtrim(cellstr(int2str((1:length(trackArray)).')));
        trackerStr = strcat('Track',trackerStr);
        legend(trackerStr{:} , 'Location', 'Best')      
    end
end


