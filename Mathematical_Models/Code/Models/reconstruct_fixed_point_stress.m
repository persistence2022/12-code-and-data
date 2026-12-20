function [stress,identity]=reconstruct_fixed_point_stress(Y)
assert(isnumeric(Y)&&isreal(Y)&&size(Y,2)==296&&all(isfinite(Y),'all'));
theta=2*pi*(0:127)'/128;
a=Y(:,9:104)';b=Y(:,105:200)';c=Y(:,201:296)';
stress=repelem(a,128,1)+repelem(b,128,1).*repmat(sin(theta),96,1)...
    -repelem(c,128,1).*repmat(cos(theta),96,1);
identity=table(repelem((1:8)',12*128),repmat(repelem((1:12)',128),8,1),...
    repmat((1:128)',96,1),repmat(theta,96,1),...
    'VariableNames',{'bolt','section','angle_index','theta_rad'});
end
