function result=mechanical_native_stress(root,out,cfg)
O=fullfile(out,'Native_Stress');mkdir(O);
raw=jsondecode(fileread(fullfile(root,'Raw','Native_Stress','section_stress.json')));f=raw.steps.Load_001.fields;
assert(strcmp(f.S.component_labels{1},'S11'));rows={};alternatives=zeros(384,5);
for k=1:numel(f.S.rows)
 r=f.S.rows(k);sf=f.SF.rows([f.SF.rows.element]==r.element);sm=f.SM.rows([f.SM.rows.element]==r.element);
 assert(isscalar(sf)&&isscalar(sm)&&r.integration_point==sf.integration_point&&r.integration_point==sm.integration_point);
 token=regexp(r.section_point_description,'Rel\. radius = ([0-9.]+), Angle = ([-0-9.]+)','tokens','once');assert(numel(token)==2);
 radius=str2double(token{1});angle=str2double(token{2})*pi/180;assert(radius==1);
 a=sf.data(1)/cfg.bolt_area_mm2;b=sm.data(1)/cfg.bolt_section_modulus_mm3;c=sm.data(2)/cfg.bolt_section_modulus_mm3;
 value=a+b*sin(angle)-c*cos(angle);native=r.data(1);err=value-native;tol=1e-5+1e-6*abs(native);assert(abs(err)<=tol);
 rows(end+1,:)={r.element,r.integration_point,r.section_point_number,angle,cfg.bolt_radius_mm*cos(angle),cfg.bolt_radius_mm*sin(angle),native,value,err};
 alternatives(k,:)=[a-native,a-b*sin(angle)+c*cos(angle)-native,a+c*sin(angle)-b*cos(angle)-native,a-b*sin(angle)-c*cos(angle)-native,a+b*sin(angle)+c*cos(angle)-native];
end
T=cell2table(rows,'VariableNames',{'element','integration_point','section_point','angle_rad','material_x1_mm','material_x2_mm','native_S11_MPa','reconstructed_S11_MPa','difference_MPa'});assert(height(T)==384);
writetable(T,fullfile(O,'material_point_comparison.csv'));
writetable(table(["axial_only";"both_bending_signs_reversed";"moment_axes_swapped";"first_moment_sign_reversed";"second_moment_sign_reversed"],max(abs(alternatives),[],1)','VariableNames',{'mapping','maximum_error_MPa'}),fullfile(O,'alternative_mapping_errors.csv'));
pilot=jsondecode(fileread(fullfile(root,'Raw','Native_Stress','beam_endforces.json')));steps=fieldnames(pilot.steps);checks={};
for k=1:numel(steps)
 p=pilot.steps.(steps{k});sf=p.SF.values;sm=p.SM.values;
 for j=1:numel(sf)
  e=sf(j).elementLabel;moment=sm([sm.elementLabel]==e);target=[sf(j).data(:);moment.data(:)]';mid=zeros(1,6);
  for channel=1:6
   val=p.("NFORCSO"+channel).values;val=val([val.elementLabel]==e);assert(numel(val)==2);mid(channel)=mean([val.data]);
  end
  delta=mid-target;used=all(abs(delta([1 4 5]))<=[1e-5 1e-4 1e-4]);all_six=all(abs(delta)<=[1e-5 1e-5 1e-5 1e-4 1e-4 1e-4]);assert(used);
  checks(end+1,:)={string(steps{k}),e,delta(1),delta(2),delta(3),delta(4),delta(5),delta(6),used,all_six};
 end
end
Q=cell2table(checks,'VariableNames',{'load_case','element','SF1_difference_N','SF2_difference_N','SF3_difference_N','SM1_difference_Nmm','SM2_difference_Nmm','SM3_difference_Nmm','normal_stress_channels_pass','all_six_channels_pass'});
assert(height(Q)==24);writetable(Q,fullfile(O,'beam_end_midpoint_comparison.csv'));
result=struct('actual_native_points',384,'maximum_absolute_error_MPa',max(abs(T.difference_MPa)),'known_load_checks',24,'normal_stress_channels_pass',all(Q.normal_stress_channels_pass),'all_six_channel_failures',sum(~Q.all_six_channels_pass));
end
