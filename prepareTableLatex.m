a = [];
a(1,1:8) = mean(dNVT);
a(2,1:8) = mean(dNFT);
a(3,1:8) = mean(dRMSE);
a(4,1:8) = mean(dTCnt);
a(5,1:8) = a(3,1:8)./a(4,1:8);
a(6,1:8) = mean(dTET);
a(7,1:8) = mean(dRFA);

a(:,3:6) = a(:,[6 3 4 5]); 