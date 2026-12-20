function result=recompute_probe_noise(root,out,amplitudeMode,small)
if nargin<3,amplitudeMode="equal";end
if nargin<4,small=false;end
S=load(fullfile(root,'Data','Derived','Ring_Family','family_arrays.mat'),'T','Qhistory','model_table');
cfg=jsondecode(fileread(fullfile(root,'Resources','probe_parameters.json')));
manifest=struct('preload_N',10,'goal_path_indices',[1 5 9]);
if amplitudeMode=="equal",cfg.seed=20261021;else,assert(amplitudeMode=="mixed");cfg.seed=2026102007;end
selected=zeros(3,1);cases=[0 0;.6 0;.95 45];
for j=1:3
    selected(j)=find(abs(S.model_table.contrast-cases(j,1))<1e-12&abs(S.model_table.orientation_deg-cases(j,2))<1e-12);
end
paths=S.Qhistory;pathIds=1:12;sigmas=cfg.noise_sd_N;reps=cfg.noise_repetitions;theta=(0:7)'*pi/4;
if amplitudeMode=="equal",pool=[eye(3),-eye(3),eye(3),-eye(3)];else,pool=[eye(3),-eye(3),2*eye(3),-2*eye(3)];end
goal=[paths{manifest.goal_path_indices}];
[g3,~]=select_target_weighted_probes(pool,3,goal);[g6,~]=select_target_weighted_probes(pool,6,goal);
designs={1:3,1:6,1:12,g3,g6};names={'positive_axes_3','balanced_axes_6','balanced_axes_12','target_weighted_3','target_weighted_6'};
if small,selected=selected(1);pathIds=1;sigmas=[0 .01];reps=2;end
save(fullfile(out,'input_arrays.mat'),'selected','paths','pathIds','designs','pool','cfg','manifest');
rng(cfg.seed,'twister');methods={'restricted','full'};rows=zeros(numel(selected)*numel(sigmas)*reps*5*2*numel(pathIds)*2,18);nr=0;
intervalRows=[];timer=tic;
for ci=1:numel(selected)
    mid=selected(ci);T=S.T(:,:,mid);F0=manifest.preload_N*ones(size(T,1),1);trueProbe=T*pool;
    reference=cell(1,numel(pathIds));referenceD=cell(size(reference));
    for p=1:numel(pathIds)
        reference{p}=predict_transfer_history(T,paths{pathIds(p)},F0);
        referenceD{p}=[range_power_demand(reference{p},3),range_power_demand(reference{p},5)];
    end
    for ni=1:numel(sigmas)
        sigma=sigmas(ni);
        demandDraws=NaN(size(T,1),reps,5,2,numel(pathIds),2);
        for rep=1:reps
            noisy=trueProbe+sigma*randn(size(trueProbe));
            for di=1:5
                idx=designs{di};Q=pool(:,idx);Y=noisy(:,idx);
                for mi=1:2
                    fitStart=tic;
                    if mi==1 && amplitudeMode=="equal",fitted=fit_two_gain_operator(Q,Y,theta);
                    elseif mi==1,fitted=fit_transfer_operator(Q,Y,method='matched_isotropic',theta=theta);
                    else,fitted=fit_transfer_operator(Q,Y);end
                    fitSeconds=toc(fitStart);
                    for pathLoop=1:numel(pathIds)
                        q=paths{pathIds(pathLoop)};start=tic;
                        fp=predict_transfer_history(fitted.T,q,F0);
                        predictedD=[range_power_demand(fp,3),range_power_demand(fp,5)];
                        querySeconds=toc(start);
                        metric=evaluate_force_histories(reference{pathLoop},fp,damageFcn=@range_power_demand,...
                            referenceDemand=referenceD{pathLoop},predictedDemand=predictedD);
                        for ei=1:2
                            a=metric.damage(ei);demandDraws(:,rep,di,mi,pathLoop,ei)=a.predicted_demand;
                            nr=nr+1;rows(nr,:)=[mid pathIds(pathLoop) sigma rep di mi a.m ...
                                numel(idx) fitted.condition metric.maximum_range_relative_error ...
                                a.maximum_ratio a.hotspot_regret a.near_critical_recall ...
                                numel(a.predicted_near_critical_set) a.joint_pass querySeconds ...
                                ismember(pathIds(pathLoop),manifest.goal_path_indices) fitSeconds];
                        end
                    end
                end
            end
        end
        for di=1:5
            for mi=1:2
                for pathLoop=1:numel(pathIds)
                    for ei=1:2
                        m=[3 5];truth=referenceD{pathLoop}(:,ei);
                        draws=demandDraws(:,:,di,mi,pathLoop,ei);lo=quant(draws,.025);hi=quant(draws,.975);
                        decision=compute_decision_bounds(lo,hi);
                        maxima=max(draws,[],1);Dlo=quant(maxima,.025);Dhi=quant(maxima,.975);
                        tol=0;
                        if sigma==0
                            tol=1024*eps(max([truth(:);lo(:);hi(:);Dlo;Dhi]));
                        end
                        inside=truth>=lo-tol & truth<=hi+tol;
                        intervalRows=[intervalRows;mid pathIds(pathLoop) sigma di mi m(ei)...
                            mean(inside) all(inside)...
                            Dlo Dhi double(max(truth)>=Dlo-tol && max(truth)<=Dhi+tol)...
                            decision.set_size decision.regret_upper_bound];
                    end
                end
            end
        end
        fprintf('NOISE %s: case %d/%d sigma %.4g done, %.1fs elapsed\n',amplitudeMode,ci,numel(selected),sigma,toc(timer));
    end
end
tab=array2table(rows(1:nr,:),'VariableNames',{'model_id','path_index','noise_sd_N','noise_replicate',...
    'design_id','method_id','m','probe_count','probe_condition','maximum_range_error',...
    'Dmax_ratio','hotspot_regret','nearcritical_recall','predicted_set_size','joint_pass',...
    'complete_prediction_and_counting_seconds','goal_path_used','one_time_operator_fit_seconds'});
writetable(tab,fullfile(out,'noise_results.csv'));
it=array2table(intervalRows,'VariableNames',{'model_id','path_index','noise_sd_N','design_id','method_id','m',...
    'marginal_bolt_coverage_fraction','simultaneous_all_bolt_coverage','Dmax_lower','Dmax_upper',...
    'Dmax_covered','possible_nearcritical_set_size','conditional_regret_bound'});
it.joint_reference_inclusion_and_bound=logical(it.simultaneous_all_bolt_coverage)&it.conditional_regret_bound<=.05;
writetable(it,fullfile(out,'noise_intervals.csv'));
save(fullfile(out,'noise_arrays.mat'),'tab','it','names','methods','-v7.3');
summary=struct('status','complete','amplitude_design',char(amplitudeMode),'result_rows',height(tab),'interval_rows',height(it),...
    'case_count',numel(selected),'path_count',numel(pathIds),'noise_repetitions',reps,...
    'elapsed_seconds',toc(timer),'physical_replicates',0,'design_names',{names},'method_names',{methods},...
    'interval_interpretation','Marginal demand quantiles conditional on the prescribed observation errors.');
result=summary;
end
function q=quant(x,p)
x=sort(x,2);n=size(x,2);pos=1+(n-1)*p;lo=floor(pos);hi=ceil(pos);
q=x(:,lo)+(pos-lo)*(x(:,hi)-x(:,lo));
end
