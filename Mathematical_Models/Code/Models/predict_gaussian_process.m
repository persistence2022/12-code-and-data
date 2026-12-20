function [Y,sd] = predict_gaussian_process(model,X)
Z=(X-model.muX)./model.sdX;
Y=zeros(size(X,1),numel(model.models));sd=Y;
for j=1:numel(model.models)
 m=model.models{j};p=m.parameters;
 xx=Z./exp(p(1:3));zz=model.Z./exp(p(1:3));
 r=sqrt(max(sum(xx.^2,2)+sum(zz.^2,2)'-2*(xx*zz'),0));
 K=exp(2*p(4))*(1+sqrt(5)*r+5*r.^2/3).*exp(-sqrt(5)*r);
 Y(:,j)=model.muY(j)+model.sdY(j)*(K*m.alpha);
 v=m.L\K';variance=max(exp(2*p(4))-sum(v.^2,1)',0);
 sd(:,j)=model.sdY(j)*sqrt(variance);
end
end
