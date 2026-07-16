%MHT algorithm

% close all
% clear
% 
% %% initialization
% %useBackupMeasurements = 'Y';
% useBackupMeasurements = 'N';


%% tracking 
NHMAX = 10; %maximum number of hypothesis to remember
dynNh = 1; %at the beginning there is only one hypothesis

initiatorArrayCell = cell(1,dynNh); %this array is to hold all the tentative tracks
trackArrayCell = cell(1,dynNh); %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexesCell = cell(1,dynNh); %this shows the index of the deleted tracks
trackDataToPlotArrayCell = cell(1,dynNh); %this array is to hold the tracker output(with history)
NconfirmationsArray = zeros(1,dynNh); %every hypothesis has a different number of confirmations
Pg = 1; %this is for tracking and different from the Pg used for measurement generation
minInf = -10^10;

gatingChoice = 'ellipsoidal';
%gatingChoice = 'rectangular';
totalRewards = 0;
%we assume that the scenario starts from time 0
for timeStep = 1:scenarioLength
    actualTime = (timeStep-1)*T;
    
    dynamicIndices = [];
    dynamicRewards = [];
    associationDecisionsMatrixCell = cell(1,dynNh);
    gatingDecisionsTrackCell = cell(1,dynNh);
    
    measurementArray = measurementData{timeStep}; %holds the current measurement array
    currentNmeasurements= Nmeasurements(timeStep); %number of measurements
    %calculate the reward matrices and sort the hypotheses
    for indh = 1:dynNh
        trackArray = trackArrayCell{indh}; %all the hypothesis might have different track histories
        %initiatorArray = initiatorArrayCell{indh};
        deletedTrackIndexes = deletedTrackIndexesCell{indh};
        %trackDataToPlotArray = trackDataToPlotArrayCell{indh} ; %for the moment we will keep all the track histories
        %Nconfirmations = NconfirmationsArray(indh);
        
        tracksNotToDelete = 1:length(trackArray);
        tracksNotToDelete(deletedTrackIndexes) = [];%trackers that are not deleted
        Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
        
        %we can start creating the new hypothesis
        RewardMatrix = (minInf)*ones(currentNmeasurements,Ntracks);
        cnctMatrix = (minInf)*ones(currentNmeasurements);
        cnctMatrix = cnctMatrix + (log(betaFA)-minInf)*eye(currentNmeasurements);
        RewardMatrix = [RewardMatrix cnctMatrix];%reward matrix
        
        %kalman prediction for tracks. arrive at xkk_1 and Pkk_1
        for i = tracksNotToDelete
            trackArray(i).state = A * trackArray(i).state;
            %disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state') ' time:' num2str(actualTime')])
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
        
        [~,associationDecisionsMatrix,Nh,rewards] = Murty(RewardMatrix,NHMAX);
        counter = 0;
        for i = Nh:-1:1
            if rewards(i)<minInf
                counter = counter+1;
                associationDecisionsMatrix(i,:) = [];
            end
        end
        Nh = Nh - counter;
     
        indices = (indh-1) * NHMAX + (0:Nh-1);
        
        associationDecisionsMatrixCell{indh} = associationDecisionsMatrix;
        trackArrayCell{indh} = trackArray; % prediction updates are performed
        %RewardMatrixCell{indh} = RewardMatrix;
        %associationDecisionsMatrixCell{indh} = associationDecisionsMatrix;
        gatingDecisionsTrackCell{indh} = gatingDecisionsTrack;
        %NhArray(indh) = Nh;
        
        dynamicIndices = [dynamicIndices indices];
        dynamicRewards = [dynamicRewards totalRewards(indh)+rewards'];
    end
    
    [Y,I] = sort(dynamicRewards,'descend');
    if length(I)>NHMAX
        I = I(1:NHMAX);
    end
    totalRewards = dynamicRewards(I);
    dynamicIndices = dynamicIndices(I);
    dynNh = length(I);
    
    %we will calculate the best dynNh hypothesis
    dynTrackArrayCell = cell(1,dynNh); %this array is to hold all confirmed tracks (even if deleted)
    dynInitiatorArrayCell = cell(1,dynNh);
    dynDeletedTrackIndexesCell = cell(1,dynNh); %this shows the index of the deleted tracks
    dynTrackDataToPlotArrayCell = cell(1,dynNh); %this array is to hold the tracker output(with history)
    dynNconfirmationsArray = zeros(1,dynNh); %every hypothesis has a different number of confirmations
    
    indh = 0; %this is for the surviving hypotheses
    for dynInd = dynamicIndices
        indh = indh + 1;
        
        measurementArray = measurementData{timeStep}; %holds the current measurement array
        currentNmeasurements= Nmeasurements(timeStep); %number of measurements
        
        indbh = floor(dynInd/NHMAX)+1; %this is the old hypothesis
        hypNum = mod(dynInd,NHMAX)+1;
        
        trackArray = trackArrayCell{indbh}; %all the hypothesis might have different track histories
        initiatorArray = initiatorArrayCell{indbh};
        deletedTrackIndexes = deletedTrackIndexesCell{indbh};
        trackDataToPlotArray = trackDataToPlotArrayCell{indbh} ; %for the moment we will keep all the track histories
        associationDecisionsMatrix = associationDecisionsMatrixCell{indbh};
        gatingDecisionsTrack = gatingDecisionsTrackCell{indbh};
        Nconfirmations = NconfirmationsArray(indbh);
        
        tracksNotToDelete = 1:length(trackArray);
        tracksNotToDelete(deletedTrackIndexes) = [];
        Ntracks = length(tracksNotToDelete);
        
        %% track initiation
        tentativeTrackNumber = length(initiatorArray);
        %kalman prediction for initiatiors. arrive at
        %xkk_1 and Pkk_1
        for i = 1:tentativeTrackNumber
            initiatorArray(i).state = A * initiatorArray(i).state;
            initiatorArray(i).covariance = A * initiatorArray(i).covariance * A' + G * Q * G';
            %initiatorArray(i).measurement = C * initiatorArray(i).state;
        end
      
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisionsMatrix(hypNum,1:Ntracks),...
            C,H,R,actualTime,gatingDecisionsTrack,Pd,Pg,betaFA);
        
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
            track = confirmTrack (initiatorArray(i),timeStep);
            trackArray = [trackArray track];
        end
        
        for i = 1:length(confirmedFlagIndices)
            trackDataToPlot = plotter(initiatorArray(confirmedFlagIndices(i)).state,actualTime);
            trackDataToPlot.score = log(betaFA);
            trackDataToPlotArray = [trackDataToPlotArray trackDataToPlot];
        end
        
        initiatorArray(outofSystem==1) = [];
        tentativeTrackNumber  = size(measurementArray,2);
        
        % initiate tentative tracks from excess measurements
        for i = 1:tentativeTrackNumber
            initiator = initializer(measurementArray(:,i),R,vmax,kappa);
            initiatorArray = [initiatorArray initiator];
        end
        
        %we will calculate the best dynNh hypothesis
        dynTrackArrayCell{indh} = trackArray; %this array is to hold all confirmed tracks (even if deleted)
        dynInitiatorArrayCell{indh} = initiatorArray;
        dynDeletedTrackIndexesCell{indh} = deletedTrackIndexes; %this shows the index of the deleted tracks
        dynTrackDataToPlotArrayCell{indh} = trackDataToPlotArray; %this array is to hold the track output(with history)
        dynNconfirmationsArray(indh) = Nconfirmations;
    end
    
    trackArrayCell = dynTrackArrayCell;
    initiatorArrayCell = dynInitiatorArrayCell;
    deletedTrackIndexesCell = dynDeletedTrackIndexesCell;
    trackDataToPlotArrayCell = dynTrackDataToPlotArrayCell; 
    NconfirmationsArray = dynNconfirmationsArray; 
end

%now we have decided our hypothesis
trackArray = trackArrayCell{1}; %all the hypothesis might have different track histories
initiatorArray = initiatorArrayCell{1};
deletedTrackIndexes = deletedTrackIndexesCell{1};
trackDataToPlotArray = trackDataToPlotArrayCell{1} ; %for the moment we will keep all the track histories
Nconfirmations = NconfirmationsArray(1);

disp(['a total of ' num2str(Nconfirmations) ' track(s) were formed!'])

%plotting the results
plotResults

MSE = MSE/counter;
title(['target vs track trajectories MHT MSE=' num2str(MSE)])
xlabel('x axis (m)')
ylabel('y axis (m)')
