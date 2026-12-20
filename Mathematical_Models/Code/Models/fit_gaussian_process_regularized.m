function model = fit_gaussian_process_regularized(X,Y,noiseSD)
assert(isscalar(noiseSD)&&isfinite(noiseSD)&&noiseSD>0);
timer=tic;muX=mean(X,1);sdX=std(X,0,1);assert(all(sdX>0));
Z=(X-muX)./sdX;muY=mean(Y,1);sdY=max(std(Y,0,1),1);
W=(Y-muY)./sdY;n=size(X,1);models=cell(1,size(Y,2));
options=optimset('Display','off','MaxIter',2000,'MaxFunEvals',5000,...
    'TolX',1e-6,'TolFun',1e-6);
for j=1:size(Y,2)
 noise=noiseSD/sdY(j);best=Inf;chosen=[];runs=[];
 for start=[.3 1 3]
  initial=[log(start)*ones(1,3) 0];
  [par,val,flag,output]=fminsearch(@(p)nll(p,Z,W(:,j),noise),initial,options);
  runs=[runs;start val flag output.funcCount];
  if isfinite(val)&&val<best,best=val;chosen=par;end
 end
 assert(~isempty(chosen),'All training-only GP fits failed');
 C=kernel(Z,Z,chosen)+(noise^2+1e-12)*eye(n);L=chol(C,'lower');
 alpha=L'\(L\W(:,j));
 models{j}=struct('parameters',chosen,'L',L,'alpha',alpha,'noise',noise,...
     'negative_log_likelihood',best,'optimizer_runs',runs);
end
model=struct('training_X',X,'Z',Z,'muX',muX,'sdX',sdX,...
    'muY',muY,'sdY',sdY,'models',{models},'fit_seconds',toc(timer),...
    'method','Matern 5/2 ARD; three fixed starts; exact training marginal likelihood',...
    'noise_standard_deviation_N',noiseSD,'training_count',n);
end
function val=nll(p,X,y,noise)
if any(p< -5)||any(p>5),val=1e6+sum(max(abs(p)-5,0).^2);return,end
K=kernel(X,X,p)+(noise^2+1e-12)*eye(size(X,1));
[L,flag]=chol(K,'lower');if flag,val=1e12;return,end
a=L\y;val=.5*(a'*a)+sum(log(diag(L)))+.5*numel(y)*log(2*pi);
end
function K=kernel(X,Z,p)
xx=X./exp(p(1:3));zz=Z./exp(p(1:3));
r=sqrt(max(sum(xx.^2,2)+sum(zz.^2,2)'-2*(xx*zz'),0));
K=exp(2*p(4))*(1+sqrt(5)*r+5*r.^2/3).*exp(-sqrt(5)*r);
end
