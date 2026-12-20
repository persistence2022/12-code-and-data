function value=mechanical_demand(history,exponent,reference)
assert(all(isfinite(history)));assert(reference>0);
if range(history)==0,value=0;return,end
cycles=rainflow(double(history(:)));value=sum(cycles(:,1).*(cycles(:,2)/reference).^exponent);
end
