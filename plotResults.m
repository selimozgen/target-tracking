
cstring = 'bmkcy';

%% plotting results in xy domain with MSE

%MSE is calculated for the duration of the existence of the track
%h3 = figure;
figure('units','normalized','outerposition',[0 0 1 1])
%axis([0 10000 0 10000])
%axis([0 3000 0 3000])
axis([800 2800 0 2500])
hold on

for i = 1:numofTargets
    %c = [cstring(mod(i,4)+1) 'o'];
    c = 'r.-'; 
    xtarget = xdata{i}(2:3,:);
    plot(xtarget(1,:),xtarget(2,:),c)
end

if ~isempty(trackDataToPlotArray)
    for k = 1:length(trackDataToPlotArray)
        c = [cstring(mod(k-1,4)+1) '+-'];
        xtrack = trackDataToPlotArray(k).state(1:2,:);
        noMeasurmentInd = trackDataToPlotArray(k).ifHasMeasurement == 0;
        plot(xtrack(1,:),xtrack(2,:),c);
        plot(xtrack(1,noMeasurmentInd),xtrack(2,noMeasurmentInd),'o');
    end
end

measurementsToPlot = cell2mat(measurementData);
plot(measurementsToPlot(1,:),measurementsToPlot(2,:),'k.')
plot(targetMeasurementDataArray(1,:),targetMeasurementDataArray(2,:),'.-')
plot(measurementsInS0(1,:),measurementsInS0(2,:),'md')

title(['target vs track trajectories ' associationTypeCell{iAlgrthm}...
    ' RMSE=' num2str(dRMSE(iTrials,iAlgrthm)) ...
    ' TCnt=' num2str(dTCnt(iTrials,iAlgrthm))])
xlabel('x axis (m)')
ylabel('y axis (m)')
