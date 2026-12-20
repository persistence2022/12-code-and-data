function [F,info]=interpolate_response_samples(Qtrain,Ytrain,Qquery,F0)
assert(size(Qtrain,1)==3 && size(Qquery,1)==3 && size(Qtrain,2)==size(Ytrain,2));
assert(size(Ytrain,1)==numel(F0));
assert(rank(Qtrain-mean(Qtrain,2))==3,'Interpolation requires a 3-D probe cloud.');
[uq,~,group]=unique(Qtrain','rows','stable');
uy=zeros(size(uq,1),size(Ytrain,1));
for j=1:size(uy,2),uy(:,j)=accumarray(group,Ytrain(j,:)',[],@mean);end
F=zeros(size(Ytrain,1),size(Qquery,2));
for j=1:size(F,1)
    fit=scatteredInterpolant(uq,uy(:,j),'linear','none');
    F(j,:)=fit(Qquery')'+F0(j);
end
info=struct('unique_probe_sites',size(uq,1),'query_count',size(Qtrain,2),...
    'inside_convex_hull',all(isfinite(F),1),'rejected_time_count',sum(any(~isfinite(F),1)),...
    'extrapolation','Rejected; an out-of-hull trajectory is a model coverage failure.');
end
