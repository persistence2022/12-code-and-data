function maps=fit_response_maps(Q,Y,includeGP)
if nargin<3,includeGP=true;end
assert(isnumeric(Q)&&isreal(Q)&&isequal(size(Q),[27 3])&&all(isfinite(Q),'all'));
assert(isnumeric(Y)&&isreal(Y)&&size(Y,1)==27&&all(isfinite(Y),'all'));
assert(size(unique(Q,'rows'),1)==27,'Duplicate calibration coordinates.');
maps=struct('Q',Q,'Y',Y,'center',mean(Q,1),'scale',std(Q,0,1));
assert(all(maps.scale>0));
Z=(Q-maps.center)./maps.scale;
V1=[ones(27,1),Z];V2=[V1,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)];
assert(rank(V1)==4&&rank(V2)==10);
t=tic;maps.affine=V1\Y;maps.affine_fit_seconds=toc(t);
t=tic;maps.quadratic=V2\Y;maps.quadratic_fit_seconds=toc(t);
maps.grid={unique(Q(:,1)),unique(Q(:,2)),unique(Q(:,3))};
assert(all(cellfun(@numel,maps.grid)==3),'Expected a complete 3x3x3 grid.');
t=tic;maps.trilinear=cell(1,size(Y,2));
for j=1:size(Y,2)
    values=nan(3,3,3);
    for k=1:27
        ix=find(maps.grid{1}==Q(k,1));iy=find(maps.grid{2}==Q(k,2));iz=find(maps.grid{3}==Q(k,3));
        assert(isnan(values(ix,iy,iz)));values(ix,iy,iz)=Y(k,j);
    end
    assert(all(isfinite(values),'all'));
    maps.trilinear{j}=griddedInterpolant(maps.grid,values,'linear','none');
end
maps.trilinear_fit_seconds=toc(t);
maps.includes_GP=logical(includeGP);
if includeGP,maps.gp=fit_normalized_gaussian_process(Q,Y);end
end
