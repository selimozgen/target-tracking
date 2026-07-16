function [gatingDecisions,S,yhat]= gatingTracks(trackArray,measurementArray,tracksNotToDelete,Pg)

global C H R kappa gatingChoice

Ntracks = length(tracksNotToDelete);
S = zeros(2,2,Ntracks);
yhat = zeros(2,Ntracks);
Nmeasurements = size(measurementArray,2);
gatingDecisions = zeros(Ntracks,Nmeasurements);
%isInsideOneGate = zeros(1,Nmeasurements);

index = 0;
for i = tracksNotToDelete
    index = index + 1;
    yhat(:,index) = C * trackArray(i).state;
    S(:,:,index) = C * trackArray(i).covariance * C' + H * R * H';   
    if (strcmp(gatingChoice,'rectangular'))
        sigmax = sqrt(S(1,1,index));
        sigmay = sqrt(S(2,2,index));
        for j = 1 : Nmeasurements
            if (abs(yhat(1,index)- measurementArray(1,j)) <= kappa*sigmax ...
                    && abs(yhat(2,index)- measurementArray(2,j)) <= kappa*sigmay)
                gatingDecisions(index,j) = (yhat(:,index) - measurementArray(:,j))'*inv(S(:,:,index))*(yhat(:,index) -  measurementArray(:,j));
            end
        end
        
    %ellipsoidal gating
    elseif (strcmp(gatingChoice,'ellipsoidal'))
        gammaG = chi2inv(Pg,2);
        for j = 1 : Nmeasurements
            currentStatistic = (yhat(:,index) - measurementArray(:,j))'*inv(S(:,:,index))*(yhat(:,index) -  measurementArray(:,j));
            if  currentStatistic<gammaG
                gatingDecisions(index,j) = currentStatistic;
                %isInsideOneGate(j) = 1;
            end
        end       
    else
        error('define a valid gating choice!')
    end
end

%measurementArray(:,isInsideOneGate==0) = [];
%gatingDecisions(:,isInsideOneGate==0) = [];

end