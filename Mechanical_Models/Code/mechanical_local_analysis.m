function result=mechanical_local_analysis(root,out,cfg)
O=fullfile(out,'Local_Response');mkdir(O);
ports=["innerN","innerMx","innerMy","outerN","outerMx","outerMy"];
cases=["enhanced_ray40","enhanced_ray80","enhanced_cross_refinement","enhanced_ray40"];
amps=[400 400 400 200];modeRows={};forceRows={};complianceRows={};spectra={};projectionRows={};columnRows={};energyRows={};
theta=(0:7)'*pi/4;
for c=1:4
 name=cases(c);h=amps(c);g=cfg.configurations(strcmp({cfg.configurations.name},name));
 G=readtable(fullfile(root,g.interface_weights));P=readtable(fullfile(root,g.load_ports),'TextType','string');
 beam=readtable(fullfile(root,g.beam_coordinates));C=zeros(6);T=zeros(8,6);
 base=readtable(fullfile(root,'Raw','Geometry',name+'_energy_history.csv'),'TextType','string');base=base(end,:);
 for j=1:6
  loc="inner";if j>3,loc="outer";end
  axes=["N","Mx","My"];axis=axes(mod(j-1,3)+1);
  pair=cfg.probes(strcmp({cfg.probes.configuration},name)&[cfg.probes.amplitude_N]==h&strcmp({cfg.probes.location},loc)&strcmp({cfg.probes.axis},axis));
  assert(numel(pair)==2);plus=pair([pair.sign]==1);minus=pair([pair.sign]==-1);
  U=readtable(fullfile(root,plus.nodes));V=readtable(fullfile(root,minus.nodes));
  assert(isequal(U.node,V.node)&&isequal(U{:,2:4},V{:,2:4}));
  up=U(U.z_mm==35,:);low=U(U.z_mm==-35,:);
  [yes,iu]=ismember(G{:,{'x_mm','y_mm'}},up{:,{'x_mm','y_mm'}},'rows');assert(all(yes));
  [yes,il]=ismember(G{:,{'x_mm','y_mm'}},low{:,{'x_mm','y_mm'}},'rows');assert(all(yes));
  [yes,mu]=ismember(up.node(iu),V.node);assert(all(yes));[yes,ml]=ismember(low.node(il),V.node);assert(all(yes));
  f=((up.dU3_mm(iu)-low.dU3_mm(il))-(V.dU3_mm(mu)-V.dU3_mm(ml)))/(2*h);
  direct=((up.U3_mm(iu)-low.U3_mm(il))-(V.U3_mm(mu)-V.U3_mm(ml)))/(2*h);
  assert(max(abs(f-direct))<1e-15);w=G.weight_mm2;x=(hypot(G.x_mm,G.y_mm)-350)/70;th=atan2(G.y_mm,G.x_mm);
  denominator=norm(sqrt(w).*f);assert(denominator>0);
  for bi=1:6
   B=[];harmonics=cfg.field_basis.harmonics{bi};
   for order=reshape(harmonics,1,[])
    for power=0:cfg.field_basis.polynomial_degrees(bi)
     B=[B,x.^power.*cos(order*th)];
     if order>0,B=[B,x.^power.*sin(order*th)];end
    end
   end
   weighted=sqrt(w).*B;coefficient=weighted\(sqrt(w).*f);prediction=B*coefficient;
   residual=norm(sqrt(w).*(f-prediction))/denominator;
   modeRows(end+1,:)={name,h,loc,axis,string(cfg.field_basis.basis_names{bi}),size(B,2),rank(weighted),cond(weighted),residual,denominator/sqrt(sum(w)),sum(w),height(G)};
  end
  for i=1:6
   oloc="inner";if i>3,oloc="outer";end
   pp=P(P.location==oloc,:);labels=["w_N","w_Mx_equiv","w_My_equiv"];weights=pp.(labels(mod(i-1,3)+1));
   [yes,ix]=ismember(pp.node,U.node);assert(all(yes));[yes,iv]=ismember(pp.node,V.node);assert(all(yes));
   C(i,j)=(weights'*U.U3_mm(ix)-weights'*V.U3_mm(iv))/(2*h);
   complianceRows(end+1,:)={name,h,ports(i),ports(j),C(i,j)};
  end
  A=readtable(fullfile(root,plus.sections));B=readtable(fullfile(root,minus.sections));
  assert(height(A)==96&&height(B)==96);
  for b=1:8
   a=sortrows(A(A.bolt==b,:),'element');z=sortrows(B(B.bolt==b,:),'element');
   assert(height(a)==12&&isequal(a.element,z.element));assert(isequal(sort(a.element),sort(beam.element(beam.bolt==b))));
   T(b,j)=(mean(a.SF1_N)-mean(z.SF1_N))/(2*h);
   forceRows(end+1,:)={name,h,loc,axis,b,T(b,j)};
  end
  EP=readtable(fullfile(root,plus.energy));EM=readtable(fullfile(root,minus.energy));EP=EP(end,:);EM=EM(end,:);
  for energy=["ALLAE","ALLSE","ALLIE","ALLCCE","ALLCCSD","ALLCCDW"]
   curvature=(EP.(energy)+EM.(energy)-2*base.(energy))/h^2;
   rounding=(.5*double(eps(single(EP.(energy))))+.5*double(eps(single(EM.(energy))))+double(eps(single(base.(energy)))))/h^2;
   energyRows(end+1,:)={name,h,loc,axis,energy,curvature,rounding};
  end
 end
 ev=eig((C+C')/2);sv=svd(C);spectra(end+1,:)={name,h,norm(C-C','fro')/norm(C,'fro'),min(ev),max(ev),min(sv),max(sv)};
 for locindex=1:2
  locs=["inner","outer"];loc=locs(locindex);part=T(:,(locindex-1)*3+(1:3));
  a=mean(part(:,1));b=(sin(theta)'*part(:,2)-cos(theta)'*part(:,3))/8;
  fitted=[a*ones(8,1),b*sin(theta),-b*cos(theta)];
  projectionRows(end+1,:)={name,h,loc,a,b,norm(part-fitted,'fro')/norm(part,'fro')};
  for k=1:3,columnRows(end+1,:)={name,h,loc,axes(k),norm(part(:,k)-fitted(:,k))/norm(part(:,k)),norm(part(:,k))};end
 end
 fprintf('Local response: %s, amplitude %g N.\n',name,h);
end
writetable(cell2table(modeRows,'VariableNames',{'configuration','amplitude_N','location','axis','basis','columns','rank','condition_number','relative_L2_error','weighted_RMS_mm_per_Nequiv','total_area_mm2','nodes'}),fullfile(O,'opening_basis_residuals.csv'));
writetable(cell2table(forceRows,'VariableNames',{'configuration','amplitude_N','location','axis','bolt','transfer_N_per_Nequiv'}),fullfile(O,'bolt_transfer.csv'));
writetable(cell2table(complianceRows,'VariableNames',{'configuration','amplitude_N','output_port','input_port','compliance_mm_per_N'}),fullfile(O,'six_port_compliance.csv'));
writetable(cell2table(spectra,'VariableNames',{'configuration','amplitude_N','reciprocity_relative','minimum_symmetric_eigenvalue','maximum_symmetric_eigenvalue','minimum_singular_value','maximum_singular_value'}),fullfile(O,'six_port_spectrum.csv'));
writetable(cell2table(projectionRows,'VariableNames',{'configuration','amplitude_N','location','axial_gain','bending_gain','relative_Frobenius_residual'}),fullfile(O,'two_gain_projection.csv'));
writetable(cell2table(columnRows,'VariableNames',{'configuration','amplitude_N','location','axis','relative_column_residual','column_norm'}),fullfile(O,'two_gain_column_residuals.csv'));
writetable(cell2table(energyRows,'VariableNames',{'configuration','amplitude_N','location','axis','energy','central_curvature_mm_per_N','float32_rounding_bound_mm_per_N'}),fullfile(O,'energy_curvatures.csv'));
result=struct('raw_probes',48,'opening_fields',24,'basis_comparisons',144,'six_port_matrices',4,'bolt_transfer_coefficients',192);
end
