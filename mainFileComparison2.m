%comparing performances of different data association algorithms

close all
clear

useBackupMeasurements = 'N';
%useBackupMeasurements = 'Y';

%useBackupTarget = 'N';
useBackupTarget = 'Y';

setInitialSystemParameters;

Ntrials = 1;
NAlgrthm = 3;

set(0,'DefaultFigureVisible','on')

strArray = cell(1,NAlgrthm);
associationTypeCell = cell(1,NAlgrthm);
strArray{1} = 'rx-';
strArray{2} = 'bp-';
strArray{3} = 'mv-';
strArray{4} = 'g+-';
strArray{5} = 'k-d';
strArray{6} = 'c-v';
strArray{7} = 'bx-';
strArray{8} = 'k-v';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%for demonstration purposes
dtrackArrayCell = cell(Ntrials,NAlgrthm); 
dinitiatorArrayCell = cell(Ntrials,NAlgrthm);
ddeletedTrackIndexesCell = cell(Ntrials,NAlgrthm);
dtrackDataToPlotArrayCell = cell(Ntrials,NAlgrthm);
dNconfirmationsArray = zeros(Ntrials,NAlgrthm);

dmeasurementDataCell = cell(Ntrials,1);
dtargetMeasurementDataCell = cell(Ntrials,1);
dmeasurementsInS0Cell = cell(Ntrials,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Performance Measures for Multiple Target Tracking Problems
%A. A. Gorji, R. Tharmarasa, and T. Kirubarajan

%cardinality measures
dNVT = zeros(Ntrials,NAlgrthm);%number of valid tracks: it the track is assigned to only one target
dNFT = zeros(Ntrials,NAlgrthm);%number of false tracks: the track is not assigned to any of the targets
dNST = zeros(Ntrials,NAlgrthm); %number of spurious tracks: there are more than one tracks assigned to a target
dTCnt = zeros(Ntrials,NAlgrthm);%track continuity: if there is always a track assigned to the truth this value is 1/NVT
dTCvr = zeros(Ntrials,NAlgrthm); 
dRFA = zeros(Ntrials,NAlgrthm); %rate of false alarm is de?ned as the number of false tracks per time step 
%time metrics
dTET = zeros(Ntrials,NAlgrthm); %computational cost should be taken in performance evaluation of tracking algorithms
%accuracy metrics
derrorArrayCell = cell(Ntrials,NAlgrthm);
dRMSE = zeros(Ntrials,NAlgrthm);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for iTrials = 1:Ntrials
    if strcmp(useBackupMeasurements,'N')
        generateMeasurements
        dmeasurementDataCell{iTrials} = measurementData;
        dtargetMeasurementDataCell{iTrials} = targetMeasurementData;
        dmeasurementsInS0Cell{iTrials} = measurementsInS0;
    else
        measurementData = dmeasurementDataCell{iTrials};
        targetMeasurementData = dtargetMeasurementDataCell{iTrials};
        measurementsInS0 = dmeasurementsInS0Cell{iTrials};
    end

  
    %%%%%%%%%%%%%%%%%%%%%%%%
    associationType = 'NN';
    tic
    mainFileRevisedManeuver2
    dTET(iTrials,1) = toc;
    dtrackArrayCell{iTrials,1} = trackArray;
    dinitiatorArrayCell{iTrials,1} = initiatorArray;
    ddeletedTrackIndexesCell{iTrials,1} = deletedTrackIndexes;
    dtrackDataToPlotArrayCell{iTrials,1} = trackDataToPlotArray;
    dNconfirmationsArray(iTrials,1) = Nconfirmations;
    associationTypeCell{1} = associationType;

    
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     associationType = 'JPDA';
%     tic
%     mainFileRevisedManeuver
%     dTET(iTrials,2) = toc;
%     dtrackArrayCell{iTrials,2} = trackArray;
%     dinitiatorArrayCell{iTrials,2} = initiatorArray;
%     ddeletedTrackIndexesCell{iTrials,2} = deletedTrackIndexes;
%     dtrackDataToPlotArrayCell{iTrials,2} = trackDataToPlotArray;
%     dNconfirmationsArray(iTrials,2) = Nconfirmations;
%     associationTypeCell{2} = associationType;
    
    %%%%%%%%%%%%%%%%%%%%%%%%
    %these two runs calculate the best possible association scenario
    %for the GNN and GNN_R
    measurementData = targetMeasurementData;
    measurementsInS0 = [];
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    associationType = 'NN';
    tic
    mainFileRevisedManeuver2
    dTET(iTrials,3) = toc;
    dtrackArrayCell{iTrials,3} = trackArray;
    dinitiatorArrayCell{iTrials,3} = initiatorArray;
    ddeletedTrackIndexesCell{iTrials,3} = deletedTrackIndexes;
    dtrackDataToPlotArrayCell{iTrials,3} = trackDataToPlotArray;
    dNconfirmationsArray(iTrials,3) = Nconfirmations;
    associationTypeCell{3} = ['rollout ' associationType];
    
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     associationType = 'JPDA';
%     tic
%     mainFileRevisedManeuver2
%     dTET(iTrials,4) = toc;
%     dtrackArrayCell{iTrials,4} = trackArray; %all the hypothesis might have different track histories
%     dinitiatorArrayCell{iTrials,4} = initiatorArray;
%     ddeletedTrackIndexesCell{iTrials,4} = deletedTrackIndexes;
%     dtrackDataToPlotArrayCell{iTrials,4} = trackDataToPlotArray; %for the moment we will keep all the track histories
%     dNconfirmationsArray(iTrials,4) = Nconfirmations;
%     associationTypeCell{4} = ['rollout ' associationType];
 
end

for iTrials = 1:Ntrials
    for iAlgrthm = 1:NAlgrthm
        trackDataToPlotArray = dtrackDataToPlotArrayCell{iTrials,iAlgrthm};
        calculatePerformanceStats
        
        %cardinality metrics
        dNVT(iTrials,iAlgrthm) = NVT;%number of valid tracks: it the track is assigned to only one target
        dNFT(iTrials,iAlgrthm) = NFT;%number of false tracks: the track is not assigned to any of the targets
        dNST(iTrials,iAlgrthm) = NST; %number of spurious tracks: there are more than one tracks assigned to a target
        dTCnt(iTrials,iAlgrthm) = TCnt;%track continuity: if there is always a track assigned to the truth this value is 1/NVT
        dTCvr(iTrials,iAlgrthm) = TCvr;%track coverage: if there is always a track assigned to the truth this value is 1
        dRFA(iTrials,iAlgrthm) = RFA; %Rate of false alarm is de?ned as the number of false tracks per time step
        %accuracy metrics
        derrorArrayCell{iTrials,iAlgrthm} = errorArray;
        dRMSE(iTrials,iAlgrthm) = RMSE;
    end
end

datetime=datestr(now);
datetime=strrep(datetime,':','_'); %Replace colon with underscore
datetime=strrep(datetime,'-','_');%Replace minus sign with underscore
datetime=strrep(datetime,' ','_');%Replace space with underscore
filename = ['rT_bFA' num2str(betaFA) '_sig' num2str(sqrt(R(1,1))) '_N' num2str(rolloutHorizon) '_Nt' num2str(Ntrials) '_' datetime];
save (filename)


%% plotting the results
% 
% close all
% 
% iTrials = 1;
% measurementData = dmeasurementDataCell{iTrials};
% targetMeasurementData = dtargetMeasurementDataCell{iTrials};
% targetMeasurementDataArray = cell2mat(targetMeasurementData);
% measurementsInS0 = dmeasurementsInS0Cell{iTrials};
% 
% for iAlgrthm = 1:NAlgrthm
%     trackArray = dtrackArrayCell{iTrials,iAlgrthm};
%     initiatorArray = dinitiatorArrayCell{iTrials,iAlgrthm};
%     deletedTrackIndexes = ddeletedTrackIndexesCell{iTrials,iAlgrthm};
%     trackDataToPlotArray = dtrackDataToPlotArrayCell{iTrials,iAlgrthm};
%     Nconfirmations = dNconfirmationsArray(iTrials,iAlgrthm);
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     plotResults
% end
% 
% 
% figure
% %figure('units','normalized','outerposition',[0 0 1 1])
% hold on
% idummy = 0;
% for iAlgrthm = [1 2 6 3 4 5]
%     idummy = idummy +1;
%     trackDataToPlotArray = dtrackDataToPlotArrayCell{iTrials,iAlgrthm};
%     if ~isempty(trackDataToPlotArray)
%         timeStamps = [];
%         scores = [];
%         for k = 1:length(trackDataToPlotArray)
%             if any(trackDataToPlotArray(k).ifCoversTarget == 1)
%                 timeStamps = [timeStamps trackDataToPlotArray(k).timeStamp];
%                 scores = [scores trackDataToPlotArray(k).score];
%                 %plot(trackDataToPlotArray(k).timeStamp, trackDataToPlotArray(k).score,'mv-')
%             end
%         end
%         subplot(3,1,mod(idummy-1,3)+1)
%         hold on
%         plot(timeStamps,not(scores == log(betaFA)),strArray{iAlgrthm})
%         legend(associationTypeCell{iAlgrthm})
%     end
% end
% %legend('GNN','JPDA','MHT','GNN_R','JPDA_R','MHT_R')
% %legend('GNN','JPDA','GNN_R','JPDA_R','MHT_R','MHT','NC JPDA','NC GNN_R')
% %legend('GNN','JPDA','GNN_R','JPDA_R')
% xlabel('time')
% ylabel('log likelihood ratios')
% title('incremental score for the associated tracks')
% 
% 
% figure('units','normalized','outerposition',[0 0 1 1])
% hold on
% %for iAlgrthm = 1:NAlgrthm
% for iAlgrthm = [1 2 6 3 4 5]
%     plot(derrorArrayCell{iTrials,iAlgrthm}(1,:),derrorArrayCell{iTrials,iAlgrthm}(2,:),strArray{iAlgrthm})
% end
% legend('GNN','JPDA','MHT','GNN_R','JPDA_R','MHT_R')
% %legend('GNN','JPDA','GNN_R','JPDA_R','MHT_R','MHT','NC GNN','NC GNN_R')
% %legend('GNN','JPDA','GNN_R','JPDA_R')
% title('instantaneous distance error')
% xlabel('time (sec)')
% ylabel('distance (m)')

