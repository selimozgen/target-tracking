%during the rollout MHT steps, new tracks are not created to save some time
%rollout algorithm with MHT
global A G C H Q R T kappa minInf vmax rolloutHorizon Pg Pd betaFA xdata

%% tracking 
NHMAX = 7; %maximum number of hypothesis at each turn
initiatorArrayCell = cell(1,NHMAX); %this array is to hold all the tentative tracks
trackArrayCell = cell(1,NHMAX); %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexesCell = cell(1,NHMAX); %this shows the index of the deleted tracks
trackDataToPlotArrayCell = cell(1,NHMAX); %this array is to hold the track output(with history)
NconfirmationsArray = zeros(1,NHMAX); %every hypothesis has a different number of confirmations

Nh = 1; %at the beginning there is only the base hypothesis
indbh = 1;
innerRolloutHorizon = rolloutHorizon;
%we assume that the scenario starts from time 0
for timeStep = rolloutHorizon+1:scenarioLength+rolloutHorizon
    if timeStep>scenarioLength
        timeStep = scenarioLength;
        innerRolloutHorizon = innerRolloutHorizon - 1;
    end
    outerTimeStep = timeStep-innerRolloutHorizon;
    outerActualTime = (outerTimeStep-1)*T;
    
    %% we now gave a decision about rolloutHorizon steps back    
    trackArray = trackArrayCell{indbh}; %all the hypothesis might have different track histories
    initiatorArray = initiatorArrayCell{indbh};
    deletedTrackIndexes = deletedTrackIndexesCell{indbh};
    trackDataToPlotArray = trackDataToPlotArrayCell{indbh} ; %for the moment we will keep all the track histories
    Nconfirmations = NconfirmationsArray(indbh);
    
    tracksNotToDelete = 1:length(trackArray);
    tracksNotToDelete(deletedTrackIndexes) = [];%tracks that are not deleted
    Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
    
    %we can start creating the new hypothesis
    measurementArray = measurementData{outerTimeStep}; %holds the current measurement array
    currentNmeasurements= size(measurementArray,2); %number of measurements
    RewardMatrix = minInf*ones(currentNmeasurements,Ntracks);
    cnctMatrix = minInf*ones(currentNmeasurements);
    cnctMatrix = cnctMatrix + (log(betaFA)-minInf) * eye(currentNmeasurements);
    RewardMatrix = [RewardMatrix cnctMatrix];%reward matrix
    
    %kalman prediction for tracks. arrive at xkk_1 and Pkk_1
    for i = tracksNotToDelete
        trackArray(i).state = A * trackArray(i).state;
        %disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state') ' time:' num2str(actualTime')])
        trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Q * G';
    end
    
    [gatingDecisionsTrack,SforGating,yhatforGating]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,Pg);
    
    for i=1:Ntracks,
        MeasurementIndices=find(gatingDecisionsTrack(i,:)>0);%indices of measurements in the gate of the track
        S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
        for j = MeasurementIndices
            %RewardMatrix(j,i) = log(Pd*exp(-0.5*gatingDecisionsTrack(i,j))/sqrt(det(2*pi*S))/(1-Pd));%likelihood factor
            RewardMatrix(j,i) = log((Pd/(1-Pd*Pg))*exp(-0.5*gatingDecisionsTrack(i,j))/sqrt(det(2*pi*S)));%likelihood factor
        end
    end
    [~,associationDecisionsMatrix,Nh,rewards] = Murty(RewardMatrix,NHMAX);
    
    counter = 0;
    for i = Nh:-1:1
        if rewards(i)<=minInf
            counter = counter+1;
            associationDecisionsMatrix(i,:) = [];
        end
    end
    Nh = Nh - counter;
    
    trackArrayCell = cell(1,Nh); 
    initiatorArrayCell = cell(1,Nh);
    deletedTrackIndexesCell = cell(1,Nh); 
    trackDataToPlotArrayCell = cell(1,Nh);
    NconfirmationsArray = zeros(1,Nh);

    %% initiator prediction updates are also same for all hypotheses
    tentativeTrackNumber = length(initiatorArray);
    %kalman prediction for initiatiors. arrive at
    %xkk_1 and Pkk_1
    for i = 1:tentativeTrackNumber
        initiatorArray(i).state = A * initiatorArray(i).state;
        initiatorArray(i).covariance = A * initiatorArray(i).covariance * A' + G * Q * G';
        %initiatorArray(i).measurement = C * initiatorArray(i).state;
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %this is the measurement update for all of the hypotheses
    for indh = 1:Nh
        NconfirmationsArray(indh) = Nconfirmations;
        
        measurementArray = measurementData{outerTimeStep}; %holds the current measurement array
        currentNmeasurements= size(measurementArray,2); %number of measurements
        
%         [trackArrayCell{indh},deletedTrackIndexesCell{indh},trackDataToPlotArrayCell{indh},measurementArray]= updateTracksNN(trackArray,...
%             deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisionsMatrix(indh,1:Ntracks),outerActualTime,...
%             gatingDecisionsTrack,R,xdata);
        
        [trackArrayCell{indh},deletedTrackIndexesCell{indh},trackDataToPlotArrayCell{indh},measurementArray]= updateTracksNNR(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisionsMatrix,indh,outerActualTime,gatingDecisionsTrack,R);
        
        % C, H and R are sent to calculate innovation covariance
        gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray);
        associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions);
        %disp(['at time ' num2str(actualTime) ' association for tentative tracks are ' num2str(associationDecisions)])
        [initiatorArrayCell{indh},measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions);
        flagsConfirm = checkConfirmTentativeTrack(initiatorArrayCell{indh});
        
        if(sum(flagsConfirm)~=0)
            disp([num2str(sum(flagsConfirm)) ' track was formed at time ' num2str(outerActualTime) '!'])
        end
        
        flagsDelete = checkDeleteTentativeTrack(initiatorArrayCell{indh});
        outofSystem = flagsConfirm + flagsDelete;
        
        confirmedFlagIndices = find(flagsConfirm==1);
        
        for i = confirmedFlagIndices
            NconfirmationsArray(indh) = NconfirmationsArray(indh)+1;
            track = confirmTrack (initiatorArrayCell{indh}(i),outerActualTime);
            trackArrayCell{indh} = [trackArrayCell{indh} track];
        end
        
        for i = confirmedFlagIndices
            trackDataToPlot = plotter(initiatorArrayCell{indh}(i),outerActualTime,xdata,Pg);
            trackDataToPlot.score = log(betaFA);
            trackDataToPlotArrayCell{indh} = [trackDataToPlotArrayCell{indh} trackDataToPlot];
        end
        
        initiatorArrayCell{indh}(outofSystem==1) = [];
        tentativeTrackNumber  = size(measurementArray,2);
        
        % initiate tentative tracks from excess measurements
        for i = 1:tentativeTrackNumber
            initiator = initializer(measurementArray(:,i),R,vmax,kappa);
            initiatorArrayCell{indh} = [initiatorArrayCell{indh} initiator];
        end
    end
    
    maxScore = minInf;
    
    %% for all the hypotheses apply MHT
    for indh = 1:Nh
        dynNh = 1; %at the beginning there is only one hypothesis
        innerNHMAX = 3;

        %dynInitiatorArrayCell = cell(1,dynNh); %this array is to hold all the tentative tracks
        dynTrackArrayCell = cell(1,dynNh); %this array is to hold all confirmed tracks (even if deleted)
        dynDeletedTrackIndexesCell = cell(1,dynNh); %this shows the index of the deleted tracks
        dynTrackDataToPlotArrayCell = cell(1,dynNh); %this array is to hold the tracker output(with history)
        dynNconfirmationsArray = zeros(1,dynNh); %every hypothesis has a different number of confirmations
            
        %dynInitiatorArrayCell{1} = initiatorArrayCell{indh}; %this array is to hold all the tentative tracks
        dynTrackArrayCell{1} = trackArrayCell{indh}; %this array is to hold all confirmed tracks (even if deleted)
        dynDeletedTrackIndexesCell{1} = deletedTrackIndexesCell{indh}; %this shows the index of the deleted tracks
        dynTrackDataToPlotArrayCell{1} = trackDataToPlotArrayCell{indh}; %this array is to hold the tracker output(with history)
        dynNconfirmationsArray(1) = NconfirmationsArray(indh); %every hypothesis has a different number of confirmations
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %this parameter determines if the first reward will be taken into
        %consideration
        %totalRewards = rewards(indh);
        totalRewards = 0;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
%         %we assume that the scenario starts from time 0
%         [totalRewards,dynTrackArrayCell,dynInitiatorArrayCell,dynDeletedTrackIndexesCell,dynTrackDataToPlotArrayCell,dynNconfirmationsArray] =...
%             updateMHT(innerNHMAX,outerTimeStep+1,timeStep,dynNh,measurementData,Nmeasurements,dynTrackArrayCell,dynInitiatorArrayCell,...
%             dynDeletedTrackIndexesCell,dynTrackDataToPlotArrayCell,dynNconfirmationsArray,totalRewards);
        
        %we assume that the scenario starts from time 0
        [totalRewards,dynTrackArrayCell,dynDeletedTrackIndexesCell,dynTrackDataToPlotArrayCell,dynNconfirmationsArray] =...
            updateMHTRollout(innerNHMAX,outerTimeStep+1,timeStep,dynNh,measurementData,dynTrackArrayCell,...
            dynDeletedTrackIndexesCell,dynTrackDataToPlotArrayCell,dynNconfirmationsArray,totalRewards);
        
        if any(max(totalRewards)>maxScore)
            maxScore = max(totalRewards);
            maxScore = maxScore(1);
            indbh = indh;
        end
    end
end

%now we have decided our hypothesis
trackArray = trackArrayCell{indbh}; %all the hypothesis might have different track histories
initiatorArray = initiatorArrayCell{indbh};
deletedTrackIndexes = deletedTrackIndexesCell{indbh};
trackDataToPlotArray = trackDataToPlotArrayCell{indbh} ; %for the moment we will keep all the track histories
Nconfirmations = NconfirmationsArray(indbh);

disp(['a total of ' num2str(Nconfirmations) ' track(s) were formed!'])


