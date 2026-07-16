close all

x = 1*randn(1,1000);
hist(x,100)

for i = 1:1000
w(i) = mvnpdf(1,x(i)^3,1);
end

figure
w = w/sum(w);
plot(x,w,'.')



meanx = sum(w.*x);
varx = sum(w.*((x-meanx).^2));
title ([ 'mean = ' num2str(meanx) ' var = ' num2str(varx)])


