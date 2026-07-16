%this is the same as updateTracksNN. only with more inputs
function [trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray]=...
    updateTracksNNR(trackArray,deletedTrackIndexes,trackDataToPlotArray,measurementArray,...
    associationDecisionsMatrix,indh,actualTime,gatingDecisions,R)
%when the track-measurement association hypothesis at a time instant is given, tis function
%updates the tracks
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%outputs
%score: returns the value of measurement likelihood values for associated
%tracks. the rest of the hypothesis score will be calculated at the main function

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%inputs
%associationDecisions: shows if tracks are associated to a measurement

global C H Pd Pg betaFA xdata
tracksNotToDelete = 1:length(trackArray);
tracksNotToDelete(deletedTrackIndexes) = [];

targetNum = length(xdata);

Ntracks = length(tracksNotToDelete);
Nmeasurements= size(measurementArray,2);
associationDecisions = associationDecisionsMatrix(indh,1:Ntracks);

for k = 1:Ntracks
    kprime = tracksNotToDelete(k);
    trackArray(kprime).age = trackArray(kprime).age + 1;
    
    if all(associationDecisionsMatrix(:,k)==0) %no measurement update
        trackArray(kprime).missedMeasurements =  trackArray(kprime).missedMeasurements + 1;
        trackArray(kprime).trackState = trackArray(kprime).trackState - 1;
        if trackArray(kprime).trackState == 0
            trackArray(kprime).secondPhaseIndicator = 2; %2 measurements are necessary to reconfirm the track
        end
        trackDataToPlotArray(kprime).ifHasMeasurement = [trackDataToPlotArray(kprime).ifHasMeasurement 0];
    else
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
    end
    
    if (associationDecisions(k)==0)
        instantScore = log(betaFA);
        if any(associationDecisionsMatrix(:,k)>0)
            S = C * trackArray(kprime).covariance * C' + H * R * H';
            K = trackArray(kprime).covariance * C' * inv(S);
            trackArray(kprime).covariance = trackArray(kprime).covariance - K * S * K';
        end
    else
        %this is the measurement used by the filter
        trackArray(kprime).measurement = measurementArray(:,associationDecisions(k));        
        S = C * trackArray(kprime).covariance * C' + H * R * H';
        instantScore = (-0.5*gatingDecisions(k,associationDecisions(k))) - log(sqrt(det(2*pi*S))) + log(Pd/(1-Pd*Pg));
        
        K = trackArray(kprime).covariance * C' * inv(S);
        yhat = C * trackArray(kprime).state;
        yk = trackArray(kprime).measurement;
        ytilda = yk - yhat;
        %sqrtS=cholcov(S);
        %this is xkk
        trackArray(kprime).state = trackArray(kprime).state + K*ytilda;       
        %this is Pkk
        trackArray(kprime).covariance = trackArray(kprime).covariance - K * S * K';
        %trackArray(kprime).measurement = C * trackArray(kprime).state;
    end
    
    trackDataToPlotArray(kprime).state = [trackDataToPlotArray(kprime).state (trackArray(kprime).state)];
    %trackDataToPlotArray(kprime).covariance = [trackDataToPlotArray(kprime).covariance trackArray(kprime).covariance];
    trackDataToPlotArray(kprime).timeStamp = [trackDataToPlotArray(kprime).timeStamp actualTime];
    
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

%erase associated measurements
%measurementArray(:,associationDecisions~=0) = [];

%erase gated measurements
measurementToErase = [];
for i = 1 : Nmeasurements
    if(sum(gatingDecisions(:,i))~=0)
        measurementToErase = [measurementToErase i];
    end
end

measurementArray(:,measurementToErase) = [];
end








