function maps = fit_default_response_models(Q,F)
assert(size(Q,2)==3&&size(Q,1)==size(F,1));
maps=struct;maps.Q=Q;maps.F=F;
maps.center=mean(Q);maps.scale=std(Q);Z=(Q-maps.center)./maps.scale;
timer=tic;maps.affine=[ones(size(Z,1),1),Z]\F;maps.affine_fit_seconds=toc(timer);
timer=tic;maps.quadratic=design(Z)\F;maps.quadratic_fit_seconds=toc(timer);
grid={unique(Q(:,1)),unique(Q(:,2)),unique(Q(:,3))};
maps.grid=grid;maps.trilinear=cell(1,size(F,2));timer=tic;
for j=1:size(F,2)
 values=nan(numel(grid{1}),numel(grid{2}),numel(grid{3}));
 for k=1:size(Q,1)
  a=find(grid{1}==Q(k,1));b=find(grid{2}==Q(k,2));c=find(grid{3}==Q(k,3));
  assert(isnan(values(a,b,c)),'Duplicate training coordinate');values(a,b,c)=F(k,j);
 end
 assert(all(isfinite(values),'all'),'Incomplete tensor grid');
 maps.trilinear{j}=griddedInterpolant(grid,values,'linear','none');
end
maps.trilinear_fit_seconds=toc(timer);
maps.gp=fit_gaussian_process_initial_budget(Q,F);
end
function V=design(Z)
V=[ones(size(Z,1),1),Z,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)];
end
