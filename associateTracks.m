function associationDecisions = associateTracks(trackArray,tracksNotToDelete,gateDecisions)
%shows if a measurement is associated to a track
%returns the number of the measurement associated to each track

Ntracks = size(gateDecisions,1);
if length(tracksNotToDelete) ~= Ntracks
    error('problem with the number of tracks');
end
associationDecisions = zeros(1,Ntracks);
trackAges = zeros(1,Ntracks);

%sort tracks according to age
for i = 1:Ntracks
    trackAges(i) = trackArray(tracksNotToDelete(i)).age;
end

[~,indexOldesttoNewest] = sort(trackAges,2,'descend');

%start from the oldest track and allocate its closest measurement
for i = indexOldesttoNewest
    if max(gateDecisions(i,:))~=0
        nonZeroIndices = find(gateDecisions(i,:)>0);
        associationDecisions(i) = find(gateDecisions(i,:)==min(gateDecisions(i,nonZeroIndices)));
        gateDecisions(:,associationDecisions(i))= zeros(Ntracks,1);
    end
end
