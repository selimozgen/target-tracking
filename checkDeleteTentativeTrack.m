%returns an 1 by tentativeTracknumber array
%flag is 1 if should be deleted
%4/9 logic
function flags = checkDeleteTentativeTrack(initiatorArray)
tentativeTrackNumber = size(initiatorArray,2);
flags = zeros(1,tentativeTrackNumber);
for i = 1:tentativeTrackNumber
    if (initiatorArray(i).age <= 4)
        if(initiatorArray(i).missedMeasurements >0)
            flags(i) = 1;
        end
    else
        if(initiatorArray(i).missedMeasurements > 1)
            flags(i) = 1;
        end
    end  
end
end