function gatingDecisions = gatingTentativeTracks(initiatorArray,measurementArray)
global C H R kappa Pg gatingChoice
tentativeTrackNumber = size(initiatorArray,2);
measurementNumber = size(measurementArray,2);
gatingDecisions = zeros(tentativeTrackNumber,measurementNumber);

%rectangular gating(low computation)
for i = 1 : tentativeTrackNumber
    yhat = C * initiatorArray(i).state;
    S = C * initiatorArray(i).covariance * C' + H * R * H';
    if (strcmp(gatingChoice,'rectangular'))
        sigmax = sqrt(S(1,1));
        sigmay = sqrt(S(2,2));
        for j = 1 : measurementNumber
            if (abs(yhat(1)- measurementArray(1,j)) <= kappa*sigmax ...
                    && abs(yhat(2)- measurementArray(2,j)) <= kappa*sigmay)
                gatingDecisions(i,j) = (yhat - measurementArray(:,j))'*inv(S)*(yhat -  measurementArray(:,j));
            end
        end
    elseif (strcmp(gatingChoice,'ellipsoidal')) %ellipsoidal gating
        gammaG = chi2inv(Pg,2);
        for j = 1 : measurementNumber
            currentStatistic = (yhat - measurementArray(:,j))'*inv(S)*(yhat -  measurementArray(:,j));
            if  currentStatistic<gammaG
                gatingDecisions(i,j) = currentStatistic;
            end
        end
    else
        error('define a valid gating choice!')
    end
end