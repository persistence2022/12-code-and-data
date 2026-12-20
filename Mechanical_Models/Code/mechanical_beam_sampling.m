function result=mechanical_beam_sampling(root,out,cfg)
O=fullfile(out,'Beam_Sampling');mkdir(O);rows={};continuity={};midpoint={};forceMeans={};
A=cfg.bolt_area_mm2;Z=cfg.bolt_section_modulus_mm3;sref=cfg.reference_force_N/A;
theta=(0:cfg.material_angles-1)*2*pi/cfg.material_angles;
assert(mechanical_demand([0 1 0 1 0],3,1)==2);
for ic=1:numel(cfg.beam_paths)
 c=cfg.beam_paths(ic);E=readtable(fullfile(root,c.endforces),'TextType','string','VariableNamingRule','preserve');N=readtable(fullfile(root,c.sections),'TextType','string');
 E=E(startsWith(E.step,"Load_"),:);N=N(startsWith(N.step,"Load_"),:);
 steps=unique(N.step);assert(numel(steps)==c.endpoints);
 for bolt=1:8
  en=E(E.bolt==bolt,:);nn=N(N.bolt==bolt,:);els=unique(nn.element);ns=numel(els);nt=numel(steps);
  assert(ns==c.beam_elements);low=zeros(nt,ns,3);high=low;native=low;zlo=zeros(1,ns);zhi=zlo;
  for j=1:ns
   ends=sortrows(en(en.element==els(j),:),{'step','end'});part=sortrows(nn(nn.element==els(j),:),'step');
   assert(height(ends)==2*nt&&height(part)==nt);
   lo=ends(1:2:end,:);hi=ends(2:2:end,:);assert(all(lo.("end")==1)&&all(hi.("end")==2));
   assert(isequal(lo.step,steps)&&isequal(hi.step,steps)&&isequal(part.step,steps));
   zlo(j)=lo.z0_mm(1);zhi(j)=hi.z0_mm(1);assert(all(lo.z0_mm==zlo(j))&&all(hi.z0_mm==zhi(j))&&zhi(j)>zlo(j));
   v1=lo{:,{'NFORCSO1','NFORCSO4','NFORCSO5'}};v2=hi{:,{'NFORCSO1','NFORCSO4','NFORCSO5'}};
   nv=part{:,{'SF1_N','SM1_Nmm','SM2_Nmm'}};err=abs((v1+v2)/2-nv);tol=[1e-5 1e-4 1e-4]+1e-6*abs(nv);
   assert(all(err<=tol,'all'),'Midpoint native-resultant reconstruction failed');
   midpoint(end+1,:)={string(c.name),bolt,els(j),max(err(:,1)),max(err(:,2)),max(err(:,3))};
   low(:,j,:)=reshape(v1,nt,1,3);high(:,j,:)=reshape(v2,nt,1,3);native(:,j,:)=reshape(nv,nt,1,3);
  end
  [zlo,ord]=sort(zlo);zhi=zhi(ord);low=low(:,ord,:);high=high(:,ord,:);native=native(:,ord,:);
  fixed=zeros(nt,12,3);upper=fixed;
  for j=1:12
   z=cfg.common_section_z_mm(j);incident=find(zlo-1e-8<=z&zhi+1e-8>=z);assert(numel(incident)>=1&&numel(incident)<=2);
   vals=cell(1,numel(incident));
   for k=1:numel(incident)
    e=incident(k);xi=(z-zlo(e))/(zhi(e)-zlo(e));vals{k}=(1-xi)*squeeze(low(:,e,:))+xi*squeeze(high(:,e,:));
   end
   fixed(:,j,:)=reshape(vals{1},nt,1,3);upper(:,j,:)=reshape(vals{end},nt,1,3);
   if numel(vals)==2
    a=vals{1}./[A Z Z];b=vals{2}./[A Z Z];delta=abs(a-b);tol=1e-4+.001*max(abs(a),abs(b));
    assert(all(delta<=tol,'all'),'The two physical traces fail the shared-coordinate continuity rule');
    continuity(end+1,:)={string(c.name),bolt,j,z,max(delta(:,1)),max(delta(:,2)),max(delta(:,3))};
   end
  end
  lengthweight=(zhi-zlo)/sum(zhi-zlo);
  for it=1:nt
   forceMeans(end+1,:)={string(c.name),steps(it),bolt,mean(fixed(it,:,1)),mean(native(it,:,1)),dot(squeeze(native(it,:,1)),lengthweight)};
  end
  domains={fixed,upper,native};names=["common_material_coords","common_upper_limit","native_IP_set"];
  for domain=1:3
   values=domains{domain};maxRange=0;maxD=[0 0];coarse=[0 0];critical=zeros(1,4);
   for section=1:size(values,2)
    F=values(:,section,1);M1=values(:,section,2);M2=values(:,section,3);
    stress=F/A+(M1*sin(theta)-M2*cos(theta))/Z;
    maxRange=max(maxRange,max(range(stress,1)));
    for angle=1:numel(theta)
     d=[mechanical_demand(stress(:,angle),3,sref),mechanical_demand(stress(:,angle),5,sref)];
     for power=1:2
      if d(power)>maxD(power),maxD(power)=d(power);critical(2*power-1:2*power)=[section theta(angle)];end
     end
     if mod(angle,2)==1,coarse=max(coarse,d);end
    end
   end
   rows(end+1,:)={string(c.name),string(c.location),c.beam_elements,names(domain),bolt,size(values,2),maxRange,maxD(1),maxD(2),critical(1),critical(2),critical(3),critical(4),max(abs(maxD-coarse)./max(abs(maxD),realmin))};
  end
 end
 fprintf('Fixed-coordinate and native sampling: %s.\n',c.name);
end
T=cell2table(rows,'VariableNames',{'configuration','location','beam_elements','sampling_domain','bolt','n_material_sections','fiber_range_MPa','fiber_D3','fiber_D5','D3_section_index','D3_theta_rad','D5_section_index','D5_theta_rad','angular64_128_relative'});
writetable(T,fullfile(O,'sampling_metrics.csv'));
writetable(cell2table(midpoint,'VariableNames',{'configuration','bolt','element','axial_difference_N','moment1_difference_Nmm','moment2_difference_Nmm'}),fullfile(O,'native_midpoint_comparison.csv'));
writetable(cell2table(continuity,'VariableNames',{'configuration','bolt','target_section','z_mm','maximum_axial_coefficient_difference_MPa','maximum_bend1_coefficient_difference_MPa','maximum_bend2_coefficient_difference_MPa'}),fullfile(O,'shared_coordinate_traces.csv'));
writetable(cell2table(forceMeans,'VariableNames',{'configuration','step','bolt','common12_equal_mean_N','native_arithmetic_mean_N','native_length_weighted_mean_N'}),fullfile(O,'mean_force_definitions.csv'));
joint={};perbolt={};
for loc=["inner","outer"]
 for domain=["common_material_coords","common_upper_limit","native_IP_set"]
  a=sortrows(T(T.location==loc&T.beam_elements==12&T.sampling_domain==domain,:),'bolt');b=sortrows(T(T.location==loc&T.beam_elements==24&T.sampling_domain==domain,:),'bolt');
  for target=["fiber_range_MPa","fiber_D3","fiber_D5"]
   x=a.(target);y=b.(target);joint(end+1,:)={loc,domain,target,max(x),max(y),abs(max(x)-max(y))/abs(max(y))*100};
   for k=1:8,perbolt(end+1,:)={loc,domain,target,k,x(k),y(k),abs(x(k)-y(k))/abs(y(k))*100};end
  end
 end
end
writetable(cell2table(joint,'VariableNames',{'location','sampling_domain','quantity','beam12','beam24','relative_change_percent'}),fullfile(O,'connection_sampling_comparison.csv'));
writetable(cell2table(perbolt,'VariableNames',{'location','sampling_domain','quantity','bolt','beam12','beam24','relative_change_percent'}),fullfile(O,'per_bolt_sampling_comparison.csv'));
result=struct('paths',4,'endpoint_states_per_path',129,'counted_fixed_point_domains',3,'metric_rows',height(T),'joint_comparisons',size(joint,1));
end
