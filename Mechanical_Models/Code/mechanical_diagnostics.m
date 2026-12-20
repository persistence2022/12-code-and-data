function result=mechanical_diagnostics(root,out,cfg)
O=fullfile(out,'Diagnostics');mkdir(O);rows={};columns={};outer={};
for k=1:numel(cfg.probes)
 c=cfg.probes(k);F=readtable(fullfile(root,c.endpoint));E=readtable(fullfile(root,c.energy));
 F=F(end,:);balance=norm(F{:,{'balance_x_N','balance_y_N','balance_z_N'}});
 identity=E.ETOTAL-(E.ALLIE+E.ALLFD+E.ALLCCE+E.ALLCCSD-E.ALLWK-E.ALLCCDW);
 rows(end+1,:)={string(c.name),balance,max(abs(identity)),max(abs(identity)./max(abs(E.ALLIE),1)),max(abs(E.ALLAE)./abs(E.ALLSE)),F.max_solid_mises_MPa,F.max_beam_section_mises_MPa};
end
for name=["enhanced_ray40","enhanced_ray80","enhanced_cross_refinement"]
 for amp=[400 200]
  for loc=["inner","outer"]
   for axis=["N","Mx","My"]
    cases=cfg.probes(strcmp({cfg.probes.configuration},name)&[cfg.probes.amplitude_N]==amp&strcmp({cfg.probes.location},loc)&strcmp({cfg.probes.axis},axis));
    if isempty(cases),continue,end
    assert(numel(cases)==2);p=cases([cases.sign]==1);m=cases([cases.sign]==-1);
    A=readtable(fullfile(root,p.sections));B=readtable(fullfile(root,m.sections));
    pp=readtable(fullfile(root,p.endpoint));mm=readtable(fullfile(root,m.endpoint));
    total=0;
    for bolt=1:8
     slope=(mean(A.SF1_N(A.bolt==bolt))-mean(B.SF1_N(B.bolt==bolt)))/(2*amp);total=total+slope;
     columns(end+1,:)={name,amp,loc,axis,bolt,slope};
    end
    if loc=="outer"&&axis=="N"
     contact=(pp.upper_contact_force_z_N(end)-mm.upper_contact_force_z_N(end))/(2*amp);rho=total-(1+contact);
     outer(end+1,:)={name,amp,total,contact,rho,abs(contact/total),(1+abs(contact))/abs(total)};
    end
   end
  end
 end
end
T=cell2table(columns,'VariableNames',{'configuration','amplitude_N','location','axis','bolt','transfer_N_per_Nequiv'});changes={};
for name=["enhanced_ray80","enhanced_cross_refinement"]
 for loc=["inner","outer"]
  for axis=["N","Mx","My"]
   a=sortrows(T(T.configuration=="enhanced_ray40"&T.amplitude_N==400&T.location==loc&T.axis==axis,:),'bolt');b=sortrows(T(T.configuration==name&T.amplitude_N==400&T.location==loc&T.axis==axis,:),'bolt');
   changes(end+1,:)={"enhanced_ray40",name,loc,axis,norm(a.transfer_N_per_Nequiv-b.transfer_N_per_Nequiv)/norm(b.transfer_N_per_Nequiv),.02};
  end
 end
end
for loc=["inner","outer"]
 for axis=["N","Mx","My"]
  a=sortrows(T(T.configuration=="enhanced_ray40"&T.amplitude_N==400&T.location==loc&T.axis==axis,:),'bolt');b=sortrows(T(T.configuration=="enhanced_ray40"&T.amplitude_N==200&T.location==loc&T.axis==axis,:),'bolt');
  changes(end+1,:)={"amplitude400","amplitude200",loc,axis,norm(a.transfer_N_per_Nequiv-b.transfer_N_per_Nequiv)/norm(b.transfer_N_per_Nequiv),.01};
 end
end
writetable(cell2table(rows,'VariableNames',{'case_name','force_balance_norm_N','energy_identity_residual_Nmm','energy_identity_relative','artificial_to_strain_energy','maximum_solid_mises_MPa','maximum_beam_mises_MPa'}),fullfile(O,'probe_numerical_diagnostics.csv'));
writetable(cell2table(changes,'VariableNames',{'reference','comparison','location','axis','relative_column_change','declared_threshold'}),fullfile(O,'spatial_and_amplitude_changes.csv'));
writetable(cell2table(outer,'VariableNames',{'configuration','amplitude_N','bolt_sum_transfer_b','contact_transfer_c','remainder_rho','contact_relative_condition','paired_condition'}),fullfile(O,'outer_force_balance.csv'));
result=struct('raw_probe_cases',numel(cfg.probes),'output_columns',height(T),'grid_and_amplitude_comparisons',size(changes,1));
end
