function trackDataToPlot = plotter(initiator,actualTime,xdata,Pg)
trackDataToPlot = struct('state',initiator.state,...
    'timeStamp',actualTime,...
    'ifCoversTarget',[],...
    'score',0,...
    'ifHasMeasurement',1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
targetNum = length(xdata);

%track coverage
gammaGTrack = chi2inv(Pg,2);
ifCoversTarget = 0;
for i = 1:targetNum
    targetState = xdata{i}(2:3,xdata{i}(1,:)==actualTime);
    xkk = initiator.state;
    Pkk = initiator.covariance;
    Skk = Pkk(1:2,1:2);
    ytilde = xkk(1:2) - targetState;
    if ytilde' * inv(Skk) * ytilde < gammaGTrack
        ifCoversTarget = 1;
    end
end

trackDataToPlot.ifCoversTarget = [trackDataToPlot.ifCoversTarget ifCoversTarget];

end