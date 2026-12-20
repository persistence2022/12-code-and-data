function model=fit_transfer_operator(Q,Y,opts)
arguments
    Q double
    Y double
    opts.method char = 'full'
    opts.theta double = []
    opts.rankTolerance double = 1e-12
end
assert(size(Q,1)==3 && size(Y,2)==size(Q,2));
assert(all(isfinite([Q(:);Y(:)])));
n=size(Y,1); s=svd(Q); numericalRank=sum(s>opts.rankTolerance*max(s(1),eps));
condition=Inf;if numericalRank==3,condition=s(1)/s(3);end
model=struct('method',opts.method,'rank',numericalRank,'condition',condition,...
    'query_count',size(Q,2),'T',NaN(n,3),'identified',false,'residual_relative',NaN);
switch opts.method
    case 'full'
        if numericalRank<3
            model.reason='All three output-map columns are not identified by this probe matrix.';return
        end
        model.T=Y/Q;
    case {'axial_isotropic','matched_isotropic'}
        assert(numel(opts.theta)==n,'Physical bolt angles required for isotropic extrapolation.');
        theta=opts.theta(:);G=[ones(n,1) 2*sin(theta) -2*cos(theta)]/n;
        if strcmp(opts.method,'axial_isotropic')
            selected=abs(Q(2,:))+abs(Q(3,:))<=opts.rankTolerance*max(1,max(abs(Q),[],'all'));
            assert(any(selected) && any(Q(1,selected)~=0),'Need an axial probe.');
            x=Q(1,selected); axial=Y(:,selected)/x;
            chi=sum(axial);
        else
            Z=G*Q;assert(sum(Z.^2,'all')>0);
            chi=sum(Z.*Y,'all')/sum(Z.^2,'all');
        end
        model.T=chi*G;model.chi=chi;
        model.extrapolation_assumption='Uniform circular isotropic load sharing: T=chi/nb*[1,2sin(theta),-2cos(theta)].';
    otherwise
        error('Unknown model method.');
end
model.identified=true;
model.residual_relative=norm(Y-model.T*Q,'fro')/max(norm(Y,'fro'),eps);
end
