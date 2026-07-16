function [initiatorArray,measurementArray]=updateTentativeTracks(initiatorArray,measurementArray,associationDecisions)
%this function is necessary for measurement update for tentative tracks
global C H R
tentativeTrackNumber = length(initiatorArray);
for i = 1 : tentativeTrackNumber
    initiatorArray(i).age = initiatorArray(i).age + 1;
    if (associationDecisions(i)~=0)
        initiatorArray(i).collectedMeasurements = initiatorArray(i).collectedMeasurements + 1;
        initiatorArray(i).measurement = measurementArray(:,associationDecisions(i));
        S = C * initiatorArray(i).covariance * C' + H*R*H';
        K = initiatorArray(i).covariance * C' * inv(S);        
        initiatorArray(i).covariance = initiatorArray(i).covariance - K * S * K';
        initiatorArray(i).state = initiatorArray(i).state + ...
            K * (initiatorArray(i).measurement - C*initiatorArray(i).state);
        %disp(['for associated initiator ' num2str(i) ' the state is ' num2str(initiatorArray(i).state')])
    else %no measurement update
        initiatorArray(i).missedMeasurements = initiatorArray(i).missedMeasurements + 1;
    end
end
%as associated measurements are now stored in initiator array, delete them
%from the measurement set.
measurementArray(:,associationDecisions(associationDecisions~=0)) = [];
end

