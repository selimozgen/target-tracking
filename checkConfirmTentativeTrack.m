function flags = checkConfirmTentativeTrack(initiatorArray)
%returns an 1 by tentativeTracknumber array
%4/9 logic

tentativeTrackNumber = size(initiatorArray,2);
flags = zeros(1,tentativeTrackNumber);
for i = 1:tentativeTrackNumber
    if ((initiatorArray(i).age <= 13) && (initiatorArray(i).collectedMeasurements >= 12))
        flags(i) = 1;
    end
end
end