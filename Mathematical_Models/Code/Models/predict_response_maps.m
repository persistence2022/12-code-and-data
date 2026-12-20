function predictions=predict_response_maps(maps,Q)
assert(isnumeric(Q)&&isreal(Q)&&size(Q,2)==3&&all(isfinite(Q),'all'));
t=tic;Z=(Q-maps.center)./maps.scale;V=[ones(size(Q,1),1),Z];
predictions.affine=V*maps.affine;predictions.affine_seconds=toc(t);
t=tic;Z=(Q-maps.center)./maps.scale;V=[ones(size(Q,1),1),Z];
predictions.quadratic=[V,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)]*maps.quadratic;
predictions.quadratic_seconds=toc(t);
t=tic;predictions.trilinear=nan(size(Q,1),size(maps.Y,2));
for j=1:size(maps.Y,2),predictions.trilinear(:,j)=maps.trilinear{j}(Q);end
predictions.trilinear_seconds=toc(t);
predictions.trilinear_supported=all(isfinite(predictions.trilinear),2);
if maps.includes_GP
    t=tic;model=maps.gp;Z=(Q-model.muX)./model.sdX;
    predictions.gp=zeros(size(Q,1),numel(model.models));
    for j=1:numel(model.models)
        m=model.models{j};p=m.parameters;
        x=Z./exp(p(1:3));z=model.Z./exp(p(1:3));
        r=sqrt(max(sum(x.^2,2)+sum(z.^2,2)'-2*x*z',0));
        C=exp(2*p(4))*(1+sqrt(5)*r+5*r.^2/3).*exp(-sqrt(5)*r);
        predictions.gp(:,j)=model.muY(j)+model.sdY(j)*(C*m.alpha);
    end
    predictions.gp_seconds=toc(t);
end
end
