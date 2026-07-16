%Manuevering target tracking with different data association algorithms
global A G C H Q R T kappa minInf vmax Pg Pd betaFA

initiatorArray = []; %this array is to hold all the tentative tracks
trackArray = []; %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexes = []; %this shows the index of the deleted tracks
trackDataToPlotArray = []; %this array is to hold the tracker output(with history)
Nconfirmations = 0;
horizon = 5;
decisionsCell = cell(1,scenarioLength);
Pkk_1Cell = cell(1,1); %holding the prediction updates in memory

for timeStep = 1:scenarioLength       
    actualTime = (timeStep-1)*T;
    tracksNotToDelete = 1:length(trackArray);
    tracksNotToDelete(deletedTrackIndexes) = [];%tracks that are not deleted
    Ntracks = length(tracksNotToDelete); %indexes for tracks in the algorithm and tracks from the initiator
    measurementArray = measurementData{timeStep}; %holds the current measurement array
    currentNmeasurements= size(measurementArray,2); %number of measurements
 
    %kalman prediction for tracks. arrive at xkk_1 and Pkk_1
    for i = tracksNotToDelete
        trackArray(i).state = A * trackArray(i).state;
        %disp(['Track ' num2str(i) ' state:' num2str(trackArray(i).state')])
        trackArray(i).covariance = A * trackArray(i).covariance * A' + G * Q * G';
        Pkk_1Cell{i} = [Pkk_1Cell{i} trackArray(i).covariance];
    end
    [gatingDecisions,SforGating,yhatforGating]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,Pg);
    decisionsCell{timeStep} = gatingDecisions;
    decisionsCell{timeStep} = [decisionsCell{timeStep} tracksNotToDelete'];
    likelihoodM=zeros(Ntracks,currentNmeasurements+1);%measurement likelihood matrix
    
    for i=1:Ntracks,
        likelihoodM(i,currentNmeasurements+1)=betaFA;%No measurement association factor
        MeasurementIndices=find(gatingDecisions(i,:)>0);%indices of measurements in the gate of the track
        S = C * trackArray(tracksNotToDelete(i)).covariance * C' + H * R * H';
        for j = MeasurementIndices
            likelihoodM(i,j) = (Pd/(1-Pd*Pg))*exp(-0.5*gatingDecisions(i,j))/sqrt(det(2*pi*S));%likelihood factor
        end
    end
    
    if (strcmp(associationType,'NN')) %nearest neighbor association
        associationDecisions = associateTracks(trackArray,tracksNotToDelete,gatingDecisions);
        decisionsCell{timeStep} = [decisionsCell{timeStep} associationDecisions'];
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksNN(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,actualTime,gatingDecisions,R);
        
        %if the innovations are constantly increasing
        innerTimeStepArray = timeStep - horizon : timeStep;
        innerTimeStepArray(innerTimeStepArray<1) = [];
        i %tracktochange
        for innerTimeStep = innerTimeStepArray
            Pkk_1 = Pkk_1Cel{i};
            K
            mmeasurementArray = measurementData{innerTimeStep};
            gatingDecisions = decisionsCell{innerTimeStep}(:,1:end-2);
            associationDecisions = decisionsCell{innerTimeStep}(:,end);
            tracksNotToDelete = decisionsCell{innerTimeStep}(:,end-1);
            y1 = measurementArray(:,associationDecisions(i));
            y2 = measurementArray(:,gatingDecisions(i,:)>0); %all possible measurements
            Ktot = A*(I-K*C)*A*K;
            ydiff = Ktot*(y2-y1);
            y = y1 - ykk;
            diffCost = ydiff'*inv(S)*ydiff - 2 * y * inv(S) * (y2-y1);
            
        end
        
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
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,associationDecisions,actualTime,gatingDecisions,R);
        
    elseif  (strcmp(associationType,'PDA')) %probabilistic density association
        PDAprobs=zeros(Ntracks,currentNmeasurements+1);%PDA probability matrix
        for i=1:Ntracks,
            PDAprobs(i,:) = likelihoodM(i,:)/sum(likelihoodM(i,:));
        end
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,likelihoodM,PDAprobs,actualTime,R);
        
    elseif  (strcmp(associationType,'JPDA')) %joint probabilistic density association
        JPDAprobs = calculateJPDAProbs(Ntracks,currentNmeasurements,gatingDecisions,trackArray,tracksNotToDelete);
        [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]= updateTracksPDA(trackArray,...
            deletedTrackIndexes,trackDataToPlotArray,measurementArray,likelihoodM,JPDAprobs,actualTime,R);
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
    gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray);
    associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions);
    %disp(['at time ' num2str(actualTime) ' association for tentative tracks are ' num2str(associationDecisions)])
    [initiatorArray,measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions);
    flagsConfirm = checkConfirmTentativeTrack(initiatorArray);
    
    if(sum(flagsConfirm)~=0)
         disp([num2str(sum(flagsConfirm)) ' track was formed at time ' num2str(actualTime) '!'])
    end
    
    flagsDelete = checkDeleteTentativeTrack(initiatorArray);
    outofSystem = flagsConfirm + flagsDelete;
    
    if any(outofSystem>1)
        error('both confirmed and deleted')
    end
    
    confirmedFlagIndices = find(flagsConfirm==1);
    
    for i = confirmedFlagIndices
        Nconfirmations = Nconfirmations+1;
        track = confirmTrack (initiatorArray(i),actualTime);
        trackArray = [trackArray track];
    end
    
    for i = confirmedFlagIndices
        trackDataToPlot = plotter(initiatorArray(i),actualTime,xdata,Pg);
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
    
    % to observe the track covariances when they are first built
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

figure
hold on
stats = zeros(Nconfirmations,scenarioLength);
for i = 1:Nconfirmations
    for timeStep = 1:scenarioLength
        col = decisionsCell{timeStep}(:,end-1) == i;
        if not(isempty(col))
            measIndex = decisionsCell{timeStep}(col,end);
            if not(measIndex == 0)
                stat = decisionsCell{timeStep}(col,measIndex);
                stats(i,timeStep) = stat;
            end
        end
    end
    plot(stats(i,:))
end
