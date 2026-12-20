function out=evaluate_force_histories(Fref,Fpred,opts)
arguments
    Fref double
    Fpred double
    opts.damageFcn (1,1) function_handle
    opts.exponents double = [3 5]
    opts.rangeFloor double = 1e-6
    opts.rangeTolerance double = .05
    opts.demandBand double = [.90 1.10]
    opts.regretTolerance double = .05
    opts.nearCriticalFraction double = .98
    opts.demandFloor double = 1e-24
    opts.referenceDemand double = []
    opts.predictedDemand double = []
end
assert(isequal(size(Fref),size(Fpred)) && size(Fref,2)>=3,'Histories must have matching bolt/time dimensions.');
assert(all(isfinite(Fref),'all') && all(isfinite(Fpred),'all'),'Nonfinite prediction is an evaluation failure, not an omitted bolt.');
assert(opts.rangeFloor>0 && opts.demandFloor>=0);
Rref=max(Fref,[],2)-min(Fref,[],2); Rpred=max(Fpred,[],2)-min(Fpred,[],2);
eR=abs(Rpred-Rref)./max(Rref,opts.rangeFloor);
out=struct('reference_range',Rref,'predicted_range',Rpred,...
    'reference_peak',max(Fref,[],2),'predicted_peak',max(Fpred,[],2),...
    'absolute_peak_error',abs(max(Fpred,[],2)-max(Fref,[],2)),...
    'range_relative_error',eR,'maximum_range_relative_error',max(eR),...
    'range_informative',Rref>=opts.rangeFloor,'range_pass',all(eR<=opts.rangeTolerance));
for k=1:numel(opts.exponents)
    m=opts.exponents(k);
    if isempty(opts.referenceDemand),Dr=opts.damageFcn(Fref,m);else,Dr=opts.referenceDemand(:,k);end
    if isempty(opts.predictedDemand),Dp=opts.damageFcn(Fpred,m);else,Dp=opts.predictedDemand(:,k);end
    Dr=Dr(:);Dp=Dp(:);
    assert(numel(Dr)==size(Fref,1) && numel(Dp)==numel(Dr));
    assert(all(isfinite([Dr;Dp])) && all([Dr;Dp]>=0),'Demand callback returned invalid values.');
    [dref,jref]=max(Dr);[dpred,jpred]=max(Dp);
    informative=dref>opts.demandFloor;
    ratio=NaN;regret=NaN;nearRecall=NaN;nearPrecision=NaN;
    refset=[];predset=[];demandPass=false;regretPass=false;
    if informative
        ratio=dpred/dref;regret=1-Dr(jpred)/dref;
        refset=find(Dr>=opts.nearCriticalFraction*dref);
        if dpred>opts.demandFloor
            predset=find(Dp>=opts.nearCriticalFraction*dpred);
            nearRecall=numel(intersect(refset,predset))/numel(refset);
            nearPrecision=numel(intersect(refset,predset))/numel(predset);
        end
        demandPass=ratio>=opts.demandBand(1) && ratio<=opts.demandBand(2);
        regretPass=regret<=opts.regretTolerance;
    end
    d(k)=struct('m',m,'reference_demand',Dr,'predicted_demand',Dp,...
        'reference_maximum',dref,'predicted_maximum',dpred,'maximum_ratio',ratio,...
        'reference_maximizer',jref,'selected_bolt',jpred,'hotspot_regret',regret,...
        'reference_near_critical_set',refset','predicted_near_critical_set',predset',...
        'near_critical_recall',nearRecall,'near_critical_precision',nearPrecision,...
        'informative',informative,'demand_pass',demandPass,'regret_pass',regretPass,...
        'joint_pass',informative && out.range_pass && demandPass && regretPass);
end
out.damage=d;out.all_exponents_joint_pass=all([d.joint_pass]);
out.tie_rule='First bolt index for selected maximizer; 2%-near-critical sets reported separately.';
end
