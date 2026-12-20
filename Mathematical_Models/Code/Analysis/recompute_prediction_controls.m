function result=recompute_prediction_controls(root,out)
S=load(fullfile(root,'Data','Derived','Default_Connection','prediction_arrays.mat'),'models','histories');
rows=cell(0,14);fits=cell(0,9);allModels=struct;predictions=struct;
locations=fieldnames(S.models);jobs=fieldnames(S.histories);
for l=1:numel(locations)
 loc=locations{l};maps=S.models.(loc);maps.gp_initial=prepare_gaussian_process(maps.gp);
 expanded=fit_gaussian_process_expanded_budget(maps.Q,maps.F);maps.gp_converged=prepare_gaussian_process(expanded);allModels.(loc).expanded=expanded;
 for method=["affine","quadratic","trilinear","gp_initial","gp_converged"]
  for p=1:numel(jobs)
   h=S.histories.(jobs{p});if ~strcmp(h.location,loc),continue,end
   path=regexp(jobs{p},'P[12]','match','once');
   for averaged=[false,true]
    if averaged,F=predict_rotational_average(maps,h.Q,method);else,F=predict_global_response(maps,h.Q,method);end
    ev=evaluate_force_histories(h.reference,F,damageFcn=@(x,m)range_power_demand(x,m,34000),rangeFloor=100);
    for e=1:2
     d=ev.damage(e);rows(end+1,:)={loc,path,char(method),.01,averaged,d.m,ev.maximum_range_relative_error,d.maximum_ratio,d.hotspot_regret,d.joint_pass,sqrt(mean((F-h.reference).^2,'all'))/34000,max(abs(F-h.reference),[],'all'),d.near_critical_recall,d.near_critical_precision};
    end
    predictions.(loc).(path).(method+"_"+string(averaged))=F;
   end
  end
 end
 for noise=[.01,.1,1]
  if noise==.01,g=expanded;else,g=fit_gaussian_process_regularized(maps.Q,maps.F,noise);end
  label=matlab.lang.makeValidName(sprintf('noise_%g',noise));allModels.(loc).(label)=g;fast=prepare_gaussian_process(g);
  for b=1:8
   v=g.models{b};[~,selected]=min(v.optimizer_runs(:,2));
   for j=1:3,fits(end+1,:)={loc,noise,b,v.optimizer_runs(j,1),v.optimizer_runs(j,2),v.optimizer_runs(j,3),v.optimizer_runs(j,4),j==selected,sqrt(noise^2+(g.sdY(b)*1e-6)^2)};end
  end
  for p=1:numel(jobs)
   h=S.histories.(jobs{p});if ~strcmp(h.location,loc),continue,end
   path=regexp(jobs{p},'P[12]','match','once');
   for averaged=[false,true]
    if averaged
     F=zeros(size(h.reference));for k=0:3,F=F+circshift(predict_gaussian_process_prepared(fast,rotate_moment_inputs(h.Q,k))',-2*k,1)/4;end
    else,F=predict_gaussian_process_prepared(fast,h.Q)';end
    ev=evaluate_force_histories(h.reference,F,damageFcn=@(x,m)range_power_demand(x,m,34000),rangeFloor=100);
    for e=1:2,d=ev.damage(e);rows(end+1,:)={loc,path,'gp_regularized',noise,averaged,d.m,ev.maximum_range_relative_error,d.maximum_ratio,d.hotspot_regret,d.joint_pass,sqrt(mean((F-h.reference).^2,'all'))/34000,max(abs(F-h.reference),[],'all'),d.near_critical_recall,d.near_critical_precision};end
    predictions.(loc).(path).(label+"_"+string(averaged))=F;
   end
  end
 end
end
metrics=cell2table(rows,'VariableNames',{'location','path','method','noise_sd_N','rotation_average','m','worst_range_error','Dmax_ratio','regret','joint_pass','force_NRMSE','maximum_force_error_N','near_recall','near_precision'});
optimizer=cell2table(fits,'VariableNames',{'location','noise_sd_N','bolt','start','normalized_NLL','flag','function_count','selected','effective_diagonal_sd_N'});
writetable(metrics,fullfile(out,'prediction_controls.csv'));writetable(optimizer,fullfile(out,'optimizer_starts.csv'));save(fullfile(out,'control_arrays.mat'),'metrics','optimizer','allModels','predictions','-v7.3');
result=struct('status','COMPLETE','metric_rows',height(metrics),'optimizer_records',height(optimizer),'selected_converged',sum(optimizer.selected&optimizer.flag==1),'selected_fits',sum(optimizer.selected),'joint_passes',sum(metrics.joint_pass));
end
