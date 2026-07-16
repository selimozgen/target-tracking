function [clutterPos,m]=clutter(bfa,V)

m=poissrnd(bfa*V);
clutterPos = zeros(2,m);

for k=1:m
xc(k)=random('Uniform',0,3000);
yc(k)=random('Uniform',0,3000);
clutterPos(:,k)=[xc(k) yc(k)]';
end

