function result=recompute_fixed_stress(root,out)
rows=cell(0,12);arrays=struct;A=100*pi;Z=250*pi;scale=34000/A;
for loc=["inner","outer"]
 for path=["P1","P2"]
  input=readtable(fullfile(root,'Data','Raw','Default_Connection','sections_'+path+'_'+loc+'.csv'),'TextType','string');
  steps=unique(input.step(startsWith(input.step,"Load_")),'stable');assert(numel(steps)==129);
  Y=zeros(numel(steps),296);elementIdentity=zeros(8,12);
  for t=1:numel(steps)
   frame=input(input.step==steps(t),:);assert(height(frame)==96);
   for b=1:8
    v=sortrows(frame(frame.bolt==b,:),'element');assert(height(v)==12&&numel(unique(v.element))==12);
    if t==1,elementIdentity(b,:)=v.element';else,assert(isequal(elementIdentity(b,:),v.element'));end
    j=(b-1)*12+(1:12);Y(t,b)=mean(v.SF1_N);Y(t,8+j)=v.SF1_N'/A;Y(t,104+j)=v.SM1_Nmm'/Z;Y(t,200+j)=v.SM2_Nmm'/Z;
   end
  end
  assert(all(isfinite(Y),'all'));[stress,identity]=reconstruct_fixed_point_stress(Y);
  a=Y(:,9:104)';force=Y(:,1:8)';D=count_range_power(stress,[3 5],scale);Dax=count_range_power(a,[3 5],scale);Df=count_range_power(force,[3 5],34000);
  for b=1:8
   i=identity.bolt==b;j=(b-1)*12+(1:12);
   for e=1:2
    ex=[3 5];combined=max(D(i,e));axial=max(Dax(j,e));
    rows(end+1,:)={char(loc),char(path),b,ex(e),max(max(stress(i,:),[],2)-min(stress(i,:),[],2)),combined,axial,Df(b,e),combined/axial,combined/Df(b,e),numel(steps),128};
   end
  end
  arrays.(loc+'_'+path)=struct('coefficients',Y,'element_identity',elementIdentity,'fixed_point_demand',D,'axial_section_demand',Dax,'mean_force_demand',Df);
 end
end
metrics=cell2table(rows,'VariableNames',{'location','path','bolt','m','maximum_fixed_point_range_MPa','combined_demand','axial_section_demand','mean_force_demand','combined_axial_ratio','combined_mean_force_ratio','endpoints','material_angles'});
writetable(metrics,fullfile(out,'fixed_stress_metrics.csv'));save(fullfile(out,'fixed_stress_arrays.mat'),'arrays','metrics','-v7.3');
result=struct('status','COMPLETE','histories',4,'metric_rows',height(metrics),'fixed_material_points_per_history',12288,'stress_scale_MPa',scale,'maximum_combined_mean_force_ratio',max(metrics.combined_mean_force_ratio));
end
