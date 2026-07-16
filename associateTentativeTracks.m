function associationDecisions = associateTentativeTracks(initiatorArray,gatingDecisions)
%shows if a measurement is associated to a tentative track

tentativeTrackNumber = size(gatingDecisions,1);
associationDecisions = zeros(1,tentativeTrackNumber);
initiatorAges = zeros(1,tentativeTrackNumber);

%sort tracks according to age
for i = 1:tentativeTrackNumber
    initiatorAges(i) = initiatorArray(i).age;
end

[~,indexOldesttoNewest] = sort(initiatorAges,2,'descend');

%start from the oldest initiator and allocate its closest measurement
for i = indexOldesttoNewest
    if max(gatingDecisions(i,:))~=0
        if sum(gatingDecisions(i,:)<0)
            error('there are negative gate decisions!')
        end
        associationDecisions(i) = find(gatingDecisions(i,:)==min(gatingDecisions(i,gatingDecisions(i,:)>0)));
        gatingDecisions(:,associationDecisions(i))= zeros(tentativeTrackNumber,1);
    end
end
