%% MHT algorithm tracking
NHMAX = 10; %maximum number of hypothesis to remember
dynNh = 1; %at the beginning there is only one hypothesis

initiatorArrayCell = cell(1,dynNh); %this array is to hold all the tentative tracks
trackArrayCell = cell(1,dynNh); %this array is to hold all confirmed tracks (even if deleted)
deletedTrackIndexesCell = cell(1,dynNh); %this shows the index of the deleted tracks
trackDataToPlotArrayCell = cell(1,dynNh); %this array is to hold the tracker output(with history)
NconfirmationsArray = zeros(1,dynNh); %every hypothesis has a different number of confirmations

totalRewards = 0;
%we assume that the scenario starts from time 0

[dummyRewards,trackArrayCell,initiatorArrayCell,deletedTrackIndexesCell,trackDataToPlotArrayCell,NconfirmationsArray] =...
    updateMHT(NHMAX,1,scenarioLength,dynNh,measurementData,trackArrayCell,initiatorArrayCell,...
    deletedTrackIndexesCell,trackDataToPlotArrayCell,NconfirmationsArray,totalRewards);

%now we have decided our hypothesis
trackArray = trackArrayCell{1}; %all the hypothesis might have different track histories
initiatorArray = initiatorArrayCell{1};
deletedTrackIndexes = deletedTrackIndexesCell{1};
trackDataToPlotArray = trackDataToPlotArrayCell{1} ; %for the moment we will keep all the track histories
Nconfirmations = NconfirmationsArray(1);

disp(['a total of ' num2str(Nconfirmations) ' track(s) were formed!'])
