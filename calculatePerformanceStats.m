%% calculating statistics

NVT = 0; %number of valid tracks
NST = 0; %number of spurious tracks
RFA = 0; %rate of false alarm

NallTracks=length(trackDataToPlotArray);
actualTimeArray = 1:scenarioLength;
actualTimeArray = (actualTimeArray-1)*T; %this is the formula that converts

%there is only one target
trackTruthMatrix = zeros(NallTracks,scenarioLength);

for i = 1:NallTracks
    timeMatches = ismember(actualTimeArray,trackDataToPlotArray(i).timeStamp(trackDataToPlotArray(i).ifCoversTarget==1));
    trackTruthMatrix(i,timeMatches) = 1;
end

NFT = sum(sum(trackTruthMatrix,2)==0); %these tracks are not associated to the truth
[Y,I] = sort(sum(trackTruthMatrix,2),'descend'); %this sorts the tracks according to their target coverage

NofAssociatedTracks = sum(trackTruthMatrix,1);
for i = 1:NallTracks-NFT
    iprime = I(i);
    if all(NofAssociatedTracks(trackTruthMatrix(iprime,:)==1)>1)
        NST = NST + 1; %if for all the time steps there is another track, than it is spurious
    else
        NVT = NVT +1; %if for some time steps it is the only track then it is valid
    end
end

for i = 1:NallTracks
    RFA = RFA + sum(trackDataToPlotArray(i).ifCoversTarget==0);
end
RFA = RFA/(scenarioLength-10);

TCvr = sum(NofAssociatedTracks>0);%if there is a track associatoted to the target it is covered
TCvr = TCvr/(scenarioLength-10); %the track initiation is not included to the track continuity
TCnt = TCvr/NVT;

errorArray = [];
timeStampArray = [];

%this should be modified for multiple target case
if ~isempty(trackDataToPlotArray)
    for k = 1:length(trackDataToPlotArray)
        xtrack = trackDataToPlotArray(k).state(1:2,trackDataToPlotArray(k).ifCoversTarget==1);
        for i = 1:numofTargets
            xtarget = xdata{i};
            targetTimeInd = ismember(xtarget(1,:),trackDataToPlotArray(k).timeStamp(trackDataToPlotArray(k).ifCoversTarget==1));
            error = xtarget(2:3,targetTimeInd)-xtrack;
            error = sqrt(error(1,:).^2 + error(2,:).^2);
            timeStamp = xtarget(1,targetTimeInd);
            timeStampArray = [timeStampArray timeStamp];
            errorArray = [errorArray error];
        end
    end
end
RMSE = mean(errorArray);
errorArray = [timeStampArray; errorArray];
