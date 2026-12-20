function result=mechanical_log_stretch(root,out,cfg)
O=fullfile(out,'Log_Stretch');mkdir(O);rows={};EA=cfg.bolt_E_MPa*cfg.bolt_area_mm2;h=400;
for name=["enhanced_ray40","enhanced_ray80"]
 g=cfg.configurations(strcmp({cfg.configurations.name},name));G=readtable(fullfile(root,g.beam_coordinates));
 G.pretension_element=strcmpi(string(G.pretension_element),'true')|strcmp(string(G.pretension_element),'1');
 for loc=["inner","outer"]
  pair=cfg.probes(strcmp({cfg.probes.configuration},name)&[cfg.probes.amplitude_N]==h&strcmp({cfg.probes.location},loc)&strcmp({cfg.probes.axis},'N'));
  p=pair([pair.sign]==1);m=pair([pair.sign]==-1);
  U=readtable(fullfile(root,p.nodes));V=readtable(fullfile(root,m.nodes));F=readtable(fullfile(root,p.sections));Q=readtable(fullfile(root,m.sections));
  for j=1:height(G)
   a=U(U.node==G.node_lower(j),:);b=U(U.node==G.node_upper(j),:);c=V(V.node==G.node_lower(j),:);d=V(V.node==G.node_upper(j),:);
   assert(all([height(a),height(b),height(c),height(d)]==1));
   x=b{:,{'x_mm','y_mm','z_mm'}}-a{:,{'x_mm','y_mm','z_mm'}};
   up=b{:,{'U1_mm','U2_mm','U3_mm'}}-a{:,{'U1_mm','U2_mm','U3_mm'}};
   um=d{:,{'U1_mm','U2_mm','U3_mm'}}-c{:,{'U1_mm','U2_mm','U3_mm'}};
   vp=x+up;vm=x+um;dv=up-um;vs=2*x+up+um;d2=dot(dv,vs);
   delta=d2/(norm(vp)+norm(vm));naive=EA/norm(x)*delta/(2*h);raw=EA*.5*log1p(d2/dot(vm,vm))/(2*h);
   control=0;
   if G.pretension_element(j)
    cp=U(U.node==G.control_node(j),:);cm=V(V.node==G.control_node(j),:);
    assert(height(cp)==1&&height(cm)==1&&cp.U1_mm==cm.U1_mm&&cp.dU1_mm==0&&cm.dU1_mm==0);
    control=cp.U1_mm;
   end
   vm(3)=vm(3)+control;vs(3)=vs(3)+2*control;
   adjusted=EA*.5*log1p(dot(dv,vs)/dot(vm,vm))/(2*h);
   fp=F.SF1_N(F.element==G.element(j));fm=Q.SF1_N(Q.element==G.element(j));assert(isscalar(fp)&&isscalar(fm));actual=(fp-fm)/(2*h);
   rows(end+1,:)={name,loc,G.bolt(j),G.section_index(j),G.element(j),G.pretension_element(j),norm(x),control,actual,naive,naive*exp(-cfg.reference_force_N/EA),raw,adjusted,abs(adjusted-actual)/abs(actual)};
  end
 end
end
T=cell2table(rows,'VariableNames',{'configuration','location','bolt','segment','element','pretension_element','initial_length_mm','locked_cut_adjustment_mm','actual_N_per_N','initial_length_N_per_N','uniform_exp_N_per_N','raw_log_N_per_N','adjusted_log_N_per_N','adjusted_log_relative_error'});
writetable(T,fullfile(O,'segment_response.csv'));domains={};
for name=["enhanced_ray40","enhanced_ray80"]
 for loc=["inner","outer"]
  for bolt=1:8
   for domain=["eleven_noncut","twelve_original_target"]
    part=T(T.configuration==name&T.location==loc&T.bolt==bolt,:);
    if domain=="eleven_noncut",part=part(~part.pretension_element,:);end
    actual=mean(part.actual_N_per_N);naive=mean(part.initial_length_N_per_N);expvalue=mean(part.uniform_exp_N_per_N);raw=mean(part.raw_log_N_per_N);adjusted=mean(part.adjusted_log_N_per_N);
    domains(end+1,:)={name,loc,bolt,domain,height(part),actual,naive,expvalue,raw,adjusted,abs(adjusted-actual)/abs(actual)};
   end
  end
 end
end
D=cell2table(domains,'VariableNames',{'configuration','location','bolt','domain','segments','actual_N_per_N','initial_length_N_per_N','uniform_exp_N_per_N','raw_log_N_per_N','adjusted_log_N_per_N','adjusted_log_relative_error'});
writetable(D,fullfile(O,'domain_response.csv'));
result=struct('segments',height(T),'weighted_domains',height(D),'maximum_original_twelve_relative_error',max(D.adjusted_log_relative_error(D.domain=="twelve_original_target")));
end
