function verify_theoretical_relations(out)
started = tic;
if ~isfolder(out), mkdir(out); end
Q=[0;1]; H=[1 1 1;0 1 0]; J=eye(3)-[1;0;0]*ones(1,3);
A=Q'; Bfull=H'; Bcenter=(H*J)';
center_residual=norm(Bcenter-Bcenter*pinv(A)*A,'fro');
full_residual=norm(Bfull-Bfull*pinv(A)*A,'fro');
offsets=[0 1 9]; offset_demands=zeros(1,3);
for n=1:3, offset_demands(n)=rf_demand([offsets(n) 2]*H,5); end
assert(center_residual<1e-12 && full_residual>1);
assert(max(abs(offset_demands-32))<1e-12);
H2=[0 1 0 0 0;0 0 0 1 0]; T1=[1 0]; T2=[0 1];
assert(T1*ones(2,1)==T2*ones(2,1));
assert(any(T1*H2~=T2*H2));
for m=[3 5]
 assert(rf_demand(10+T1*H2,m)==1 && rf_demand(10+T2*H2,m)==1);
end
theta=[-.1 -.01 0 .01 .1];
assert(numel(unique(theta.^3))==numel(theta));
assert((-.1)^2==(.1)^2 && (-.1)^3~=(.1)^3);
K=[2 1;1 2]; L=[1;0]; Rb=[0 1];
C=L'*(K\L); Tb=Rb*(K\L);
assert(C>0 && Tb<0);
rng(20261020,'twister');
max_homogeneity=0;
for n=1:100
 F=cumsum(randn(1,30)); a=.2+2.8*rand; b=randn;
 for m=[3 5]
  ref=a^m*rf_demand(F,m);
  err=abs(rf_demand(a*F+b,m)-ref)/max(ref,1e-30);
  max_homogeneity=max(max_homogeneity,err);
 end
end
assert(max_homogeneity<1e-12);
for m=[3 5]
 F=[0 2 0;2 0 2]; G=[0 2 0 0 0;0 0 0 2 0];
 assert(rf_demand(max(F,[],1),m)==0);
 assert(max([rf_demand(F(1,:),m),rf_demand(F(2,:),m)])==2^m);
 assert(rf_demand(max(G,[],1),m)==2*max([rf_demand(G(1,:),m),rf_demand(G(2,:),m)]));
end
bits=dec2bin(0:31,5)-'0'; corner_cases=0; tau=.02;
for n=1:100
 low=.01+1.99*rand(1,5); high=low+rand(1,5);
 lmax=max(low); umax=max(high); [~,selected]=max(low);
 for j=1:32
  D=low+(high-low).*bits(j,:); dm=max(D);
  assert(dm>=lmax-1e-12 && dm<=umax+1e-12);
  sure=low>=(1-tau)*umax; excluded=high<(1-tau)*lmax;
  assert(all(D(sure)>=(1-tau)*dm-1e-12));
  assert(all(D(excluded)<(1-tau)*dm+1e-12));
  regret=1-D(selected)/dm;
  assert(regret>=max(0,1-high(selected)/lmax)-1e-12);
  assert(regret<=1-low(selected)/umax+1e-12);
  corner_cases=corner_cases+1;
 end
end
results=struct('status','PASS','runtime',version,'rainflow_implementation','MATLAB rainflow',...
 'centered_inclusion_residual',center_residual,'full_inclusion_residual',full_residual,...
 'offset_demands',offset_demands,'positive_compliance',C,'negative_cross_transfer',Tb,...
 'homogeneity_cases',200,'max_homogeneity_relative_error',max_homogeneity,...
 'interval_corner_cases',corner_cases,'checked_groups',7,'analysis_seconds',toc(started),...
 'source_function','Code/Analysis/verify_theoretical_relations.m',...
 'utc',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')));
save(fullfile(out,'theory_checks_native.mat'),'results','Q','H','J','H2','T1','T2','K','L','Rb');
fid=fopen(fullfile(out,'theory_matlab_audit.json'),'w','n','UTF-8');
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(results,PrettyPrint=true));
disp(jsonencode(results));
end

function d=rf_demand(values,m)
cycles=rainflow(values(:));
if isempty(cycles), d=0; else, d=sum(cycles(:,1).*cycles(:,2).^m); end
end
