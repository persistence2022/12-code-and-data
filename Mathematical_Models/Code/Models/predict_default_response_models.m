function output = predict_default_response_models(maps,Q)
Z=(Q-maps.center)./maps.scale;
timer=tic;output.affine=([ones(size(Z,1),1),Z]*maps.affine)';output.affine_seconds=toc(timer);
timer=tic;
V=[ones(size(Z,1),1),Z,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)];
output.quadratic=(V*maps.quadratic)';output.quadratic_seconds=toc(timer);
timer=tic;F=zeros(size(Q,1),size(maps.F,2));
for j=1:size(F,2),F(:,j)=maps.trilinear{j}(Q);end
output.trilinear=F';output.trilinear_seconds=toc(timer);
timer=tic;[F,sd]=predict_gaussian_process(maps.gp,Q);output.gp=F';output.gp_sd=sd';output.gp_seconds=toc(timer);
end
