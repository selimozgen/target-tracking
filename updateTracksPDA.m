%this function is necessary for measurement update for tracks
function [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]=...
    updateTracksPDA(trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray,...
    likelihoodM,PDAprobs,actualTime,R)

global C H Pg xdata

tracksNotToDelete = 1:length(trackArray);
tracksNotToDelete(deletedTrackIndexes) = [];
Ntracks = length(tracksNotToDelete);
Nmeasurements= size(measurementArray,2);

targetNum = length(xdata);

for k = 1:Ntracks
    kprime = tracksNotToDelete(k);
    trackArray(kprime).age = trackArray(kprime).age + 1;
    if (PDAprobs(k,Nmeasurements+1) ~= 0) %there is a possibility of no measurement update
        trackArray(kprime).measurement = C * trackArray(kprime).state;
    end
    
    if (PDAprobs(k,Nmeasurements+1) == 1) %no measurement is associated to the track
        trackArray(kprime).missedMeasurements =  trackArray(kprime).missedMeasurements + 1;
        trackArray(kprime).trackState = trackArray(kprime).trackState - 1;
        if trackArray(kprime).trackState == 0
            trackArray(kprime).secondPhaseIndicator = 2; %2 measurements are necessary to reconfirm the track
        end
        trackDataToPlotArray(kprime).ifHasMeasurement = [trackDataToPlotArray(kprime).ifHasMeasurement 0];
        %instantScore = log(betaFA);
        %trackArray(kprime).score = trackArray(kprime).score + instantScore;
    else %there are measurements
        trackArray(kprime).collectedMeasurements =  trackArray(kprime).collectedMeasurements + 1;
        if trackArray(kprime).trackState ~= 2
            if trackArray(kprime).secondPhaseIndicator == 0; %we are at phase 1
                trackArray(kprime).trackState = 2; %we had a measurement therefore track is healthy
            else % we are at phase 2
                trackArray(kprime).secondPhaseIndicator = trackArray(kprime).secondPhaseIndicator - 1;
                if trackArray(kprime).secondPhaseIndicator == 0 %has taken two measurements
                    trackArray(kprime).trackState = 2; %therefore it is healthy
                end
            end
        end
        
        trackDataToPlotArray(kprime).ifHasMeasurement = [trackDataToPlotArray(kprime).ifHasMeasurement 1];
        
        %this is the super measurement created by PDA 
        trackArray(kprime).measurement = measurementArray*PDAprobs(k,1:Nmeasurements)' +...
            (trackArray(kprime).measurement) * PDAprobs(k,Nmeasurements+1);
        
        S = C * trackArray(kprime).covariance * C' + H * R * H';
        K = trackArray(kprime).covariance * C' * inv(S);
        yhat = C * trackArray(kprime).state;
        yk = trackArray(kprime).measurement;
        ytilda = yk - yhat;
        %instantScore = -(0.5*ytilda'*inv(S)*ytilda) - log(sqrt(det(2*pi*S))) + log(Pd/(1-Pd*Pg));
        %trackArray(kprime).score = trackArray(kprime).score - instantScore;
        
        %this is xkk
        xkk = trackArray(kprime).state + K*ytilda;
        xkki = trackArray(kprime).state;
        %covariance calculation should also include spread of the means terms
        Pkk = PDAprobs(k,Nmeasurements+1) * (trackArray(kprime).covariance + (xkki - xkk)*(xkki - xkk)') ;
        Pkki =  trackArray(kprime).covariance - K * S * K'; %this is same for all terms
        for i = find(PDAprobs(k,1:Nmeasurements) ~= 0)
            xkki = trackArray(kprime).state + K * (measurementArray(:,i)- yhat);
            Pkk = Pkk + PDAprobs(k,i) * (Pkki + (xkki - xkk)*(xkki - xkk)');
        end
        trackArray(kprime).state = xkk;
        trackArray(kprime).covariance = Pkk;
        
    end
    %trackArray(kprime).measurement = C * trackArray(kprime).state;
    trackDataToPlotArray(kprime).state = [trackDataToPlotArray(kprime).state trackArray(kprime).state];
    %trackDataToPlotArray(kprime).covariance = [trackDataToPlotArray(kprime).covariance trackArray(kprime).covariance];
    trackDataToPlotArray(kprime).timeStamp = [trackDataToPlotArray(kprime).timeStamp actualTime];
    
    trackLikelihoods = likelihoodM(k,likelihoodM(k,:)>0);
    instantScore = PDAprobs(k,likelihoodM(k,:)>0) * log(trackLikelihoods)';
    trackArray(kprime).score = trackArray(kprime).score + instantScore;
    trackDataToPlotArray(kprime).score = [trackDataToPlotArray(kprime).score instantScore];
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %track coverage
    gammaGTrack = chi2inv(Pg,2);
    ifCoversTarget = 0;
    for i = 1:targetNum
        targetState = xdata{i}(2:3,xdata{i}(1,:)==actualTime);
        xkk = trackArray(kprime).state;
        Pkk = trackArray(kprime).covariance;
        Skk = Pkk(1:2,1:2);
        ytilde = xkk(1:2) - targetState;
        if ytilde' * inv(Skk) * ytilde < gammaGTrack
            ifCoversTarget = 1;
        end
    end
    
    trackDataToPlotArray(kprime).ifCoversTarget = [trackDataToPlotArray(kprime).ifCoversTarget ifCoversTarget];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %track has failed 2/3 logic
    if trackArray(kprime).trackState==-2
        deletedTrackIndexes = [deletedTrackIndexes kprime];
    end
end

%erase gated measurements
measurementToErase = [];
for i = 1 : Nmeasurements
    if(sum(PDAprobs(:,i))~=0)
        measurementToErase = [measurementToErase i];
    end
end

measurementArray(:,measurementToErase) = [];
end







