function model=fit_normalized_gaussian_process(X,Y)
assert(isnumeric(X)&&isreal(X)&&size(X,2)==3&&all(isfinite(X),'all'));
assert(isnumeric(Y)&&isreal(Y)&&size(X,1)==size(Y,1)&&all(isfinite(Y),'all'));
timer=tic;muX=mean(X,1);sdX=std(X,0,1);assert(all(sdX>0));
Z=(X-muX)./sdX;muY=mean(Y,1);sdY=max(std(Y,0,1),1);
W=(Y-muY)./sdY;noise=1e-6;jitter=1e-12;n=size(X,1);
models=cell(1,size(Y,2));options=optimset('Display','off',...
    'MaxIter',2000,'MaxFunEvals',5000,'TolX',1e-6,'TolFun',1e-6);
for j=1:size(Y,2)
    channelTimer=tic;best=Inf;chosen=[];runs=zeros(3,10);selected=0;
    starts=[.3 1 3];
    for k=1:3
        initial=[log(starts(k))*ones(1,3),0];
        [par,val,flag,out]=fminsearch(@(p)nll(p,Z,W(:,j),noise,jitter),initial,options);
        runs(k,:)=[starts(k),val,flag,out.funcCount,out.iterations,par,0];
        if isfinite(val)&&all(par>=-5)&&all(par<=5)&&val<best
            best=val;chosen=par;selected=k;
        end
    end
    assert(~isempty(chosen),'No finite in-bound GP optimum for channel %d.',j);
    runs(selected,10)=1;
    C=kernel(Z,Z,chosen)+(noise^2+jitter)*eye(n);
    L=chol(C,'lower');alpha=L'\(L\W(:,j));
    models{j}=struct('parameters',chosen,'L',L,'alpha',alpha,...
        'negative_log_likelihood',best,'optimizer_runs',runs,...
        'selected_start',selected,'selected_flag',runs(selected,3),...
        'channel_fit_seconds',toc(channelTimer));
end
model=struct('training_X',X,'Z',Z,'muX',muX,'sdX',sdX,...
    'muY',muY,'sdY',sdY,'models',{models},'fit_seconds',toc(timer),...
    'normalized_noise_sd',noise,'normalized_jitter_variance',jitter,...
    'physical_diagonal_sd',sqrt(noise^2+jitter)*sdY,...
    'optimizer_columns',{{'start','NLL','flag','function_count','iterations',...
    'log_l1','log_l2','log_l3','log_signal_sd','selected'}});
end
function val=nll(p,X,y,noise,jitter)
if any(p< -5)||any(p>5),val=1e6+sum(max(abs(p)-5,0).^2);return,end
C=kernel(X,X,p)+(noise^2+jitter)*eye(size(X,1));
[L,flag]=chol(C,'lower');if flag,val=1e12;return,end
a=L\y;val=.5*(a'*a)+sum(log(diag(L)))+.5*numel(y)*log(2*pi);
end
function C=kernel(X,Z,p)
x=X./exp(p(1:3));z=Z./exp(p(1:3));
r=sqrt(max(sum(x.^2,2)+sum(z.^2,2)'-2*x*z',0));
C=exp(2*p(4))*(1+sqrt(5)*r+5*r.^2/3).*exp(-sqrt(5)*r);
end
