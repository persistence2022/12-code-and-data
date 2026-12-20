function result=analyze_noise_results(root,out)
allRows=cell(0,11);intervalRows=cell(0,10);
for experiment=["equal_energy","mixed_amplitude"]
 T=readtable(fullfile(root,'Data','Derived','Probe_Design',experiment+'_results.csv'));
 I=readtable(fullfile(root,'Data','Derived','Probe_Design',experiment+'_intervals.csv'));
 assert(height(T)==360000&&height(I)==3600);
 for sigma=unique(T.noise_sd_N)'
  for method=1:2
   for design=1:5
    for m=[3 5]
     use=T.noise_sd_N==sigma&T.method_id==method&T.design_id==design&T.m==m&T.goal_path_used==0;
     v=T(use,:);assert(height(v)==2700);
     q=sort(v.hotspot_regret);pos=1+(numel(q)-1)*.95;lo=floor(pos);hi=ceil(pos);percentile=q(lo)+(pos-lo)*(q(hi)-q(lo));
     allRows(end+1,:)={char(experiment),sigma,method,design,m,height(v),mean(v.joint_pass),mean(v.maximum_range_error<=.05),mean(v.Dmax_ratio>=.9&v.Dmax_ratio<=1.1),mean(v.hotspot_regret<=.05),percentile};
     useI=I.noise_sd_N==sigma&I.method_id==method&I.design_id==design&I.m==m&~ismember(I.path_index,[1 5 9]);
     w=I(useI,:);assert(height(w)==27);included=logical(w.simultaneous_all_bolt_coverage);bound=w.conditional_regret_bound<=.05;
     intervalRows(end+1,:)={char(experiment),sigma,method,design,m,height(w),mean(included),mean(bound),mean(included&bound),mean(w.possible_nearcritical_set_size)};
    end
   end
  end
 end
end
acceptance=cell2table(allRows,'VariableNames',{'experiment','noise_sd_N','method_id','design_id','m','nested_evaluation_rows','joint_acceptance','range_acceptance','Dmax_acceptance','regret_acceptance','point_regret_95_percentile'});
intervals=cell2table(intervalRows,'VariableNames',{'experiment','noise_sd_N','method_id','design_id','m','operator_path_combinations','joint_reference_inclusion','formula_bound_frequency','joint_inclusion_and_bound','mean_possible_set_size'});
writetable(acceptance,fullfile(out,'acceptance_summary.csv'));writetable(intervals,fullfile(out,'conditional_interval_summary.csv'));
result=struct('status','PASS','acceptance_summary_rows',height(acceptance),'interval_summary_rows',height(intervals),'physical_replicates',0,...
 'evaluation_units','Each acceptance summary contains three fixed operators, 100 paired noise draws and nine shared paths. Each interval summary contains 27 operator-path combinations.');
end
