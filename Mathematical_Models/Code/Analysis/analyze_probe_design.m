function result=analyze_probe_design(root,output)
S=load(fullfile(root,'Data','Derived','Probe_Design','input_arrays.mat'));H=[S.paths{S.manifest.goal_path_indices}];
W=H*H'/size(H,2);W=(W+W')/2;[V,E]=eig(W);lambda=diag(E);assert(all(lambda>0));
sqrtW=V*diag(sqrt(lambda))*V';budget=6;optimum=budget*sqrtW/trace(sqrtW);lower=trace(sqrtW)^2/budget;
C=nchoosek(1:size(S.pool,2),budget);rows=zeros(size(C,1),7);
for k=1:size(C,1)
    Q=S.pool(:,C(k,:));G=Q*Q';counts=diag(G);
    if rank(G)==3,risk=trace(W/G);rows(k,:)=[counts' risk cond(Q) lower/risk 1];
    else,rows(k,:)=[counts' Inf Inf 0 0];end
end
allCases=array2table(rows,'VariableNames',{'N_energy','Mx_energy','My_energy','force_variance_factor','condition_Q','spectral_efficiency','full_rank'});
valid=rows(rows(:,7)==1,:);[~,ii]=unique(valid(:,1:3),'rows');distinct=allCases(ii,:);
distinct=array2table(valid(ii,:),'VariableNames',allCases.Properties.VariableNames);
balanced=S.pool(:,S.designs{2});weighted=S.pool(:,S.designs{5});balancedRisk=trace(W/(balanced*balanced'));weightedRisk=trace(W/(weighted*weighted'));
w=diag(W);diagQuota=budget*sqrt(w)/sum(sqrt(w));diagonalRisk=sum(w./diagQuota);
f=@(x)sum(max(1,min(4,sqrt(w/x))))-budget;multiplier=fzero(f,[min(w)*1e-6,max(w)*1e6]);quota=max(1,min(4,sqrt(w/multiplier)));quotaRisk=sum(w./quota);
integerRisk=min(distinct.force_variance_factor);gap=integerRisk-lower;
result=struct('status','PASS','budget_N2',budget,'W',W,'optimal_information',optimum,'spectral_bound',lower,...
    'balanced_risk',balancedRisk,'weighted_risk',weightedRisk,'weighted_reduction_percent',100*(1-weightedRisk/balancedRisk),...
    'candidate_subsets',size(C,1),'full_rank_subsets',sum(rows(:,7)),'information_classes',height(distinct),...
    'diagonal_continuous_risk',diagonalRisk,'quota_risk',quotaRisk,'integer_risk',integerRisk,'quota_allocation',quota,...
    'coordinate_gap',diagonalRisk-lower,'quota_gap',quotaRisk-diagonalRisk,'integer_gap',integerRisk-quotaRisk,...
    'quota_gap_fraction',(quotaRisk-diagonalRisk)/gap,'integer_gap_fraction',(integerRisk-quotaRisk)/gap);
assert(abs(trace(W/optimum)-lower)<1e-12&&abs(weightedRisk-integerRisk)<1e-12);
writetable(allCases,fullfile(output,'candidate_subsets.csv'));writetable(distinct,fullfile(output,'information_matrices.csv'));
save(fullfile(output,'design_arrays.mat'),'H','W','optimum','C','allCases','distinct','result');
end
