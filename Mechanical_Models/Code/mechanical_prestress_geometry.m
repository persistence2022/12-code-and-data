function result=mechanical_prestress_geometry(root,out)
cfg=jsondecode(fileread(fullfile(root,'Protocol','prestress_geometry_inputs.json')));O=fullfile(out,'Prestress_Geometry');mkdir(O);metrics={};coeffs={};operators=cell(1,3);
for k=1:numel(cfg.cases)
 c=cfg.cases(k);T=zeros(8,3);axes=["N","Mx","My"];
 for j=1:3
  cs=c.probes(strcmp({c.probes.axis},axes(j)));a=cs([cs.sign]==1);b=cs([cs.sign]==-1);
  A=readtable(fullfile(root,a.endpoint));B=readtable(fullfile(root,b.endpoint));A=A(end,:);B=B(end,:);
  for bolt=1:8,T(bolt,j)=(A.("bolt_"+bolt+"_N")-B.("bolt_"+bolt+"_N"))/800;coeffs(end+1,:)={string(c.name),axes(j),bolt,T(bolt,j)};end
 end
 operators{k}=T;N=readtable(fullfile(root,c.path_sections),'TextType','string');N=N(startsWith(N.step,"Load_"),:);steps=unique(N.step);assert(numel(steps)==129);
 Q=readtable(fullfile(root,c.path_inputs),'TextType','string');[~,ix]=unique(Q.step,'last');Q=Q(sort(ix),:);assert(height(Q)==129&&isequal(Q.step,steps));
 forces=zeros(129,8);
 for bolt=1:8
  for it=1:129
   selected=N(N.step==steps(it)&N.bolt==bolt,:);assert(height(selected)==12);forces(it,bolt)=mean(selected.SF1_N);
  end
  assert(max(abs(forces(:,bolt)-Q.("bolt_"+bolt+"_N")))<1e-8);
  metrics(end+1,:)={string(c.name),bolt,range(forces(:,bolt)),mechanical_demand(forces(:,bolt),3,34000),mechanical_demand(forces(:,bolt),5,34000)};
 end
 if k==1,baseQ=Q{:,{'N_N','Mx_Nmm','My_Nmm'}};else,assert(max(abs(Q{:,{'N_N','Mx_Nmm','My_Nmm'}}-baseQ),[],'all')<1e-6);end
end
M=cell2table(metrics,'VariableNames',{'configuration','bolt','force_range_N','D3','D5'});comparisons={};tangent={};
for k=2:3
 for j=1:3,tangent(end+1,:)={string(cfg.cases(k).name),axes(j),norm(operators{k}(:,j)-operators{1}(:,j))/norm(operators{1}(:,j))};end
 for quantity=["force_range_N","D3","D5"]
  a=M.(quantity)(M.configuration==string(cfg.cases(1).name));b=M.(quantity)(M.configuration==string(cfg.cases(k).name));
  comparisons(end+1,:)={string(cfg.cases(k).name),quantity,max(a),max(b),max(b)/max(a)};
 end
end
writetable(M,fullfile(O,'per_bolt_metrics.csv'));
writetable(cell2table(coeffs,'VariableNames',{'configuration','axis','bolt','transfer_N_per_Nequiv'}),fullfile(O,'local_transfer.csv'));
writetable(cell2table(tangent,'VariableNames',{'configuration','axis','relative_change_over_uniform_norm'}),fullfile(O,'local_transfer_changes.csv'));
writetable(cell2table(comparisons,'VariableNames',{'configuration','quantity','uniform_maximum','control_maximum','control_to_uniform_ratio'}),fullfile(O,'physical_control_comparisons.csv'));
result=struct('configurations',3,'paths',3,'endpoints_per_path',129,'local_probes',18,'force_only_target',true);
end
