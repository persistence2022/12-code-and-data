function d = range_power_demand(F,m,scale)
if nargin<3,scale=1;end
assert(isnumeric(F)&&all(isfinite(F),'all')&&isscalar(m)&&m>0&&scale>0);
d=zeros(size(F,1),1);
for i=1:size(F,1)
    if range(F(i,:))==0,continue,end
    rf=rainflow(double(F(i,:)));
    d(i)=sum(rf(:,1).*(rf(:,2)/scale).^m);
end
end
