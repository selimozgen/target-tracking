%v3 initiators are also updated for the rollout horizon
%score is calculated for both the existing and the new tracks emergin in the
%rollout horizon
%rollout algorithm with different base policies (PDA, NN, JPDA, GNN)
global A G C H Q R T kappa minInf vmax rolloutHorizon Pg Pd betaFA

if (strcmp(associationType,'JPDA'))
    trackScoreAllJPDA = [];
end

if (strcmp(associationType,'GNN'))
    trackScoreAllGNN = [];
end
%% tracking 
NHMAX = 10; %maximum number of hypothesis at each turn
logMinInf = log(10^-10);
initiatorArrayCell = cell(1,NHMAX); %this array is to hold all the tentative tracks
trackArrayCell = cell(1,NHMAX); %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexesCell = cell(1,NHMAX); %this shows the index of the deleted tracks
trackDataToPlotArrayCell = cell(1,NHMAX); %this array is to hold the track output with history
NconfirmationsArray = zeros(1,NHMAX); %every hypothesis has a different number of confirmations

Nh = 1; %at the beginning there is only the base hypothesis
indbh = 1;
innerRolloutHorizon = rolloutHorizon;
newTrackTimes = [];
%we assume that the scenario starts from time 0
for timeStep = rolloutHorizon+1:scenarioLength+rolloutHorizon
    if timeStep>scenarioLength
        timeStep = scenarioLength;
        innerRolloutHorizon = innerRolloutHorizon - 1;
    end
    outerTimeStep = timeStep-innerRolloutHorizon;
    outerActualTime = (outerTimeStep-1)*T;
    
    ifNewTrack = [];
    %% we now gave a decision about rolloutHorizon steps back    
    trackArray = trackArrayCell{indbh}; 
    initiatorArray = initiatorArrayCell{indbh};
    deletedTrackIndexes = deletedTrackIndexesCell{indbh};
    trackDataToPlotArray = trackDataToPlotArrayCell{indbh} ;
    Nconfirmations = NconfirmationsArray(indbh);
    
    tracksNotToDelete = 1:length(trackArray);
    tracksNotToDelete(deletedTrackIndexes) = [];%tracks that are not deleted
    Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
    
    %we can start creating the new hypotheses
    measurementArray = measurementData{outerTimeStep}; %holds the current measurement array
    currentNmeasurements= Nmeasurements(outerTimeStep); %number of measurements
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
    
    trackArrayCell = cell(1,Nh); %this array is to hold all confirmed tracks (even if deleted)
    initiatorArrayCell = cell(1,Nh);
    deletedTrackIndexesCell = cell(1,Nh); %this shows the index of the deleted tracks
    trackDataToPlotArrayCell = cell(1,Nh); %this array is to hold the tracker output(with history)
    NconfirmationsArray = zeros(1,Nh); %every hypothesis has a different number of confirmations
    
    %% initiator prediction updates are also same for all hypotheses
    tentativeTrackNumber = length(initiatorArray);
    %kalman prediction for initiatiors. arrive at
    %xkk_1 and Pkk_1
    for i = 1:tentativeTrackNumber
        initiatorArray(i).state = A * initiatorArray(i).state;
        initiatorArray(i).covariance = A * initiatorArray(i).covariance * A' + G * Q * G';
        %initiatorArray(i).measurement = C * initiatorArray(i).state;
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %this is the measurement update for all of the hypotheses
    for indh = 1:Nh
        NconfirmationsArray(indh) = Nconfirmations;
        
        measurementArray = measurementData{outerTimeStep}; %holds the current measurement array
        currentNmeasurements= size(measurementArray,2); %number of measurements;
            
        [trackArrayCell{indh},deletedTrackIndexesCell{indh},trackDataToPlotArrayCell{indh},measurementArray]= updateTracksNNR(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisionsMatrix,indh,...
            outerActualTime,gatingDecisionsTrack,R);
        
        % C, H and R are sent to calculate innovation covariance
        gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray);
        associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions);
        %disp(['at time ' num2str(actualTime) ' association for tentative tracks are ' num2str(associationDecisions)])
        [initiatorArrayCell{indh},measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions);
        flagsConfirm = checkConfirmTentativeTrack(initiatorArrayCell{indh});
        
        if(sum(flagsConfirm)~=0)
            disp([num2str(sum(flagsConfirm)) ' track was formed at time ' num2str(outerActualTime) '!'])
            ifNewTrack = [ifNewTrack 1];
        else
            ifNewTrack = [ifNewTrack 0];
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
    
    scoreIndexArray = -10^10 * ones(1,Nh);
    dummyTrackScore =[];
    %Rheur = diag([60^2 60^2]);
    %Rheur = diag([20^2 20^2]);
    Rheur = R;
    %% for all the hypotheses apply the base policy
    for indh = 1:Nh
        trackArray = trackArrayCell{indh}; %all the hypothesis might have different track histories
        initiatorArray = initiatorArrayCell{indh};
        deletedTrackIndexes = deletedTrackIndexesCell{indh};
        trackDataToPlotArray = trackDataToPlotArrayCell{indh}; %for the moment we will keep all the track histories
        Nconfirmations = NconfirmationsArray(indh);
                
        for innerTimeStep = outerTimeStep+1:timeStep
            actualTime = (innerTimeStep-1)*T;
            tracksNotToDelete = 1:length(trackArray);
            tracksNotToDelete(deletedTrackIndexes) = [];%tracks that are not deleted
            Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
            
            measurementArray = measurementData{innerTimeStep}; %holds the current measurement array
            currentNmeasurements= size(measurementArray,2); %number of measurements;
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %deleted tracks should also be scored
            for kprime = deletedTrackIndexes
                %instantScore = log(betaFA);
                instantScore = logMinInf;
                trackArray(kprime).score = trackArray(kprime).score + instantScore;
                trackDataToPlotArray(kprime).score = [trackDataToPlotArray(kprime).score instantScore];
                trackDataToPlotArray(kprime).timeStamp = [trackDataToPlotArray(kprime).timeStamp actualTime];
            end
            
            %Qheur = diag([10^2 10^2]);
            %kalman prediction for tracks. arrive at xkk_1 and Pkk_1
            for i = tracksNotToDelete
                trackArray(i).state = A * trackArray(i).state;
                %disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state')])
                trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Q * G';
                %trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Qheur * G';
            end
            
            [gatingDecisions,SforGating,yhatforGating]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,Pg);
            
            likelihoodM=zeros(Ntracks,currentNmeasurements+1);%measurement likelihood matrix
            for i=1:Ntracks,
                likelihoodM(i,currentNmeasurements+1)=betaFA;%No measurement association factor
                MeasurementIndices=find(gatingDecisions(i,:)>0);%indices of measurements in the gate of the track
                
                S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * Rheur * H';
                %S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
                for j = MeasurementIndices
                    likelihoodM(i,j) = (Pd/(1-Pd*Pg))*exp(-0.5*gatingDecisions(i,j))/sqrt(det(2*pi*S));%likelihood factor
                end
            end
            
            if (strcmp(associationType,'NN')) %nearest neighbor association
                associationDecisions = associateTracks(trackArray,tracksNotToDelete,gatingDecisions);
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,actualTime,...
                    gatingDecisions,Rheur);
        
            elseif (strcmp(associationType,'GNN')) %global nearest neighbor association
                RewardMatrix = minInf*ones(currentNmeasurements,Ntracks);
                cnctMatrix = minInf*ones(currentNmeasurements);
                cnctMatrix = cnctMatrix + (log(betaFA)-minInf)*eye(currentNmeasurements);
                RewardMatrix = [RewardMatrix cnctMatrix];%reward matrix
                for i=1:Ntracks,
                    MeasurementIndices=find(gatingDecisions(i,:)>0);%indices of measurements in the gate of the track
                    for j = MeasurementIndices
                        RewardMatrix(j,i) = log(likelihoodM(i,j));%likelihood factor
                    end
                end
                [~,associationDecisions] = Auction(RewardMatrix);
                associationDecisions = associationDecisions(1:Ntracks);
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,actualTime,gatingDecisions,Rheur);
                
            elseif  (strcmp(associationType,'PDA')) %probabilistic density association
                PDAprobs=zeros(Ntracks,currentNmeasurements+1);%PDA probability matrix
                for i=1:Ntracks,
                    PDAprobs(i,:) = likelihoodM(i,:)/sum(likelihoodM(i,:));
                end
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,likelihoodM,PDAprobs,actualTime,Rheur);
                
            elseif  (strcmp(associationType,'JPDA')) %joint probabilistic density association
                JPDAprobs = calculateJPDAProbs(Ntracks,currentNmeasurements,gatingDecisions,trackArray,tracksNotToDelete);
                [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
                    deletedTrackIndexes,trackDataToPlotArray,measurementArray,likelihoodM,JPDAprobs,actualTime,Rheur);
            end
            
            %% track initiation
            tentativeTrackNumber = length(initiatorArray);
            %kalman prediction for initiatiors. arrive at xkk_1 and Pkk_1
            for i = 1:tentativeTrackNumber
                initiatorArray(i).state = A * initiatorArray(i).state;
                initiatorArray(i).covariance = A * initiatorArray(i).covariance * A' + G * Q * G';
                %initiatorArray(i).measurement = C * initiatorArray(i).state;
            end
            
            % C, H and R are sent to calculate innovation covariance
            gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray);
            associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions);
            %disp(['at time ' num2str(actualTime) ' association for tentative tracks are ' num2str(associationDecisions)])
            [initiatorArray,measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions);
            flagsConfirm = checkConfirmTentativeTrack(initiatorArray);
            
            if(sum(flagsConfirm)~=0)
                %disp([num2str(sum(flagsConfirm)) ' track was formed at time ' num2str(actualTime) '!'])
            end
            
            flagsDelete = checkDeleteTentativeTrack(initiatorArray);
            outofSystem = flagsConfirm + flagsDelete;
            
            confirmedFlagIndices = find(flagsConfirm==1);
            
            for i = confirmedFlagIndices
                Nconfirmations = Nconfirmations+1;
                track = confirmTrack (initiatorArray(i),actualTime);
                trackArray = [trackArray track];
            end
            
            for i = 1:length(confirmedFlagIndices)
                trackDataToPlot = plotter(initiatorArray(confirmedFlagIndices(i)),actualTime,xdata,Pg);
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
        end
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %scoring the history
        if not(innerRolloutHorizon == rolloutHorizon)
            timeHorizon = (outerTimeStep:timeStep);
        else
            timeHorizon = (outerTimeStep+1:timeStep);
            %timeHorizon = (timeStep-innerRolloutHorizon:timeStep);
        end
        
        trackScoreMatrix = logMinInf * ones(length(trackDataToPlotArray),length(timeHorizon));
        %trackScoreMatrix = log(betaFA) * ones(length(trackDataToPlotArray),innerRolloutHorizon);
        
        for k = 1:length(trackDataToPlotArray)
            timeIndexes = ismember((timeHorizon-1)*T,trackDataToPlotArray(k).timeStamp);
            scoreHorizon = ismember(trackDataToPlotArray(k).timeStamp,(timeHorizon-1)*T);
            trackScoreMatrix(k,timeIndexes) = trackDataToPlotArray(k).score(scoreHorizon);
        end
        
        
        if not(isempty(trackScoreMatrix))
            if size(trackScoreMatrix,1)>1
                trackScore = mean(trackScoreMatrix);
                %trackScore = trackScoreMatrix(end,:);
            else
                trackScore = trackScoreMatrix;
            end
            %trackScore(trackScore == -(10^10)) = log(betaFA);
            %trackScore(trackScore == -(10^10)) = log(10^-10);
            %trackScore = sum(trackScore);
            trackScore = sum(trackScore(2:end));
            scoreIndexArray(indh) = trackScore;
        end
        
        if (strcmp(associationType,'JPDA')) && outerTimeStep<scenarioLength-rolloutHorizon
            dummyTrackScore = [dummyTrackScore ; [trackScoreMatrix sum(trackScoreMatrix,2) outerActualTime*ones(size(trackScoreMatrix,1),1) ...
                indh*ones(size(trackScoreMatrix,1),1)]];
        end
        
        if (strcmp(associationType,'GNN')) && outerTimeStep<scenarioLength-rolloutHorizon
            dummyTrackScore = [dummyTrackScore ; [trackScoreMatrix sum(trackScoreMatrix,2) outerActualTime*ones(size(trackScoreMatrix,1),1) ...
                indh*ones(size(trackScoreMatrix,1),1)]];
        end
    end
    
    if not(isempty(scoreIndexArray))
        [~,indbh] = max(scoreIndexArray);
        indbh = indbh(1);
        if ifNewTrack(indbh) == 1
            newTrackTimes = [newTrackTimes outerActualTime];
        end
    end
    
    if (strcmp(associationType,'JPDA')) && outerTimeStep<scenarioLength-rolloutHorizon
        trackScoreAllJPDA = [trackScoreAllJPDA ; [dummyTrackScore indbh*ones(size(dummyTrackScore,1),1)]];
    end
    
    if (strcmp(associationType,'GNN')) && outerTimeStep<scenarioLength-rolloutHorizon
        trackScoreAllGNN = [trackScoreAllGNN ; [dummyTrackScore indbh*ones(size(dummyTrackScore,1),1)]];
    end 
end

%now we have decided our hypothesis
trackArray = trackArrayCell{indbh}; 
initiatorArray = initiatorArrayCell{indbh};
deletedTrackIndexes = deletedTrackIndexesCell{indbh};
trackDataToPlotArray = trackDataToPlotArrayCell{indbh} ;
Nconfirmations = NconfirmationsArray(indbh);

disp(['a total of ' num2str(Nconfirmations) ' track(s) were formed!'])

