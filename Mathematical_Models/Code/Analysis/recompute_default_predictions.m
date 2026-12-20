function result=recompute_default_predictions(root,output)
S=load(fullfile(root,'Data','Derived','Default_Connection','prediction_arrays.mat'),'models','histories','tab');
T=load(fullfile(root,'Data','Derived','Default_Connection','local_transfer.mat'));
base=readtable(fullfile(root,'Data','Raw','Default_Connection','baseline_endpoints.csv'),'TextType','string');
base=base(base.step=="Lock",:);assert(height(base)>=1);F0=base{end,"bolt_"+(1:8)+"_N"}';
locations={'inner','outer'};newMaps=struct;rows=cell(0,10);worst=0;
for l=1:2
    loc=locations{l};train=readtable(fullfile(root,'Data','Raw','Default_Connection',['training_' loc '_endpoints.csv']),'TextType','string');
    chosen=zeros(27,1);for j=1:27,chosen(j)=find(train.step==sprintf('Load_%03d',j),1,'last');end
    train=train(chosen,:);Q=[train.N_N,train.Mx_Nmm/350,train.My_Nmm/350];F=train{: ,"bolt_"+(1:8)+"_N"};
    assert(max(abs(Q-S.models.(loc).Q),[],'all')<1e-8&&max(abs(F-S.models.(loc).F),[],'all')<1e-8);
    maps=fit_default_response_models(Q,F);newMaps.(loc)=maps;theta=(0:7)'*pi/4;
    full=T.Tstruct.(['c_' loc])(:,:,2);a=mean(full(:,1));b=(sin(theta)'*full(:,2)-cos(theta)'*full(:,3))/8;two=[a*ones(8,1),b*sin(theta),-b*cos(theta)];
    keys=fieldnames(S.histories);
    for p=1:numel(keys)
        h=S.histories.(keys{p});if ~strcmp(char(h.location),loc),continue,end
        pname=regexp(keys{p},'P[12]','match','once');assert(~isempty(pname));
        pred=predict_default_response_models(maps,h.Q);pred.local_full_T=F0+full*h.Q';pred.local_two_parameter=F0+two*h.Q';
        methods={'local_two_parameter','local_full_T','affine','quadratic','trilinear','gp'};
        for j=1:numel(methods)
            method=methods{j};estimated=pred.(method);r=evaluate_force_histories(h.reference,estimated,damageFcn=@(x,m)range_power_demand(x,m,34000),rangeFloor=100);
            for e=1:2
                d=r.damage(e);rmse=sqrt(mean((h.reference-estimated).^2,'all'))/34000;
                rows(end+1,:)={loc,pname,method,d.m,r.maximum_range_relative_error,d.maximum_ratio,d.hotspot_regret,d.joint_pass,rmse,d.selected_bolt};
                old=S.tab(strcmp(string(S.tab.location),loc)&strcmp(string(S.tab.job),string(h.source_job))&strcmp(string(S.tab.method),method)&S.tab.m==d.m,:);assert(height(old)==1);
                delta=abs([r.maximum_range_relative_error,d.maximum_ratio,d.hotspot_regret,rmse]-[old.range_error,old.Dmax_ratio,old.regret,old.force_NRMSE]);worst=max(worst,max(delta));
            end
            writematrix(estimated',fullfile(output,[pname '_' loc '_' method '_force.csv']));
        end
    end
end
metrics=cell2table(rows,'VariableNames',{'location','path','method','m','worst_range_error','Dmax_ratio','regret','joint_pass','force_NRMSE','selected_bolt'});
writetable(metrics,fullfile(output,'prediction_metrics.csv'));save(fullfile(output,'prediction_models.mat'),'newMaps','metrics');
result=struct('status','COMPLETE','metric_rows',height(metrics),'joint_passes',sum(metrics.joint_pass),'largest_absolute_difference_from_retained_metrics',worst,...
    'comparison','Same default calibration and four prescribed paths, reconstructed from original acquisition arrays. Timing values are not an equality target.');
assert(height(metrics)==48&&worst<1e-6);
end
