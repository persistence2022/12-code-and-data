function [Y,sd]=predict_gaussian_process_prepared(model,X)
assert(isfield(model,'prediction_cache'),'Call prepare_gaussian_process before querying.');
Z=(X-model.muX)./model.sdX;Y=zeros(size(X,1),numel(model.models));
if nargout>1,sd=Y;end
for j=1:numel(model.models)
    m=model.models{j};p=m.parameters;c=model.prediction_cache{j};
    xx=Z./exp(p(1:3));zz=c.scaled_training;
    r=sqrt(max(sum(xx.^2,2)+c.training_squared_norm-2*(xx*zz'),0));
    K=c.signal_variance*(1+sqrt(5)*r+5*r.^2/3).*exp(-sqrt(5)*r);
    Y(:,j)=model.muY(j)+model.sdY(j)*(K*m.alpha);
    if nargout>1
        v=m.L\K';variance=max(c.signal_variance-sum(v.^2,1)',0);
        sd(:,j)=model.sdY(j)*sqrt(variance);
    end
end
end
