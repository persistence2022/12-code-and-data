function d=count_range_power(F,exponents,scale)
if nargin<2,exponents=[3 5];end
if nargin<3,scale=1;end
assert(isnumeric(F)&&isreal(F)&&ismatrix(F)&&all(isfinite(F),'all'));
assert(isvector(exponents)&&all(isfinite(exponents))&&all(exponents>0));
assert(isscalar(scale)&&isfinite(scale)&&scale>0);
exponents=reshape(exponents,1,[]);d=zeros(size(F,1),numel(exponents));
for b=1:size(F,1)
    if max(F(b,:))==min(F(b,:)),continue,end
    rf=rainflow(double(F(b,:)));
    d(b,:)=sum(rf(:,1).*(rf(:,2)/scale).^exponents,1);
end
end
