function result = analyze_ring_family(c,out)
timer=tic; models=[]; rows=[]; control=[]; lastdata=[];
np=numel(c.load_phases_deg); nm=numel(c.contrasts)*numel(c.orientations_deg);
T=zeros(c.nbolt,3,nm); K=zeros(c.nbolt,c.nbolt,nm); weights=zeros(c.nbolt,nm);
Fhistory=cell(nm,np); Qhistory=cell(1,np); model_id=0;
for ci=1:numel(c.contrasts)
 for oi=1:numel(c.orientations_deg)
    model_id=model_id+1; m=ring_operator(c,c.contrasts(ci),c.orientations_deg(oi));
    T(:,:,model_id)=m.T;K(:,:,model_id)=m.K;weights(:,model_id)=m.weights;
    models=[models;model_id c.contrasts(ci) c.orientations_deg(oi) m.minimum_eigenvalue];
    for pi=1:np
      phase=c.load_phases_deg(pi);
      for ns=c.intervals_per_period
        [q,t]=ring_load_history(c,phase,ns); u=m.K\(m.B*q);
        F=c.preload+c.bolt_stiffness*u; compression=c.preload-c.contact_stiffness*u;
        residual=norm(m.K*u-m.B*q,'fro')/norm(m.B*q,'fro');
        control=[control;model_id phase ns residual min(F,[],'all') min(compression,[],'all')];
        for expo=c.exponents
          d=range_power_demand(F,expo,c.force_scale);dmax=max(d);near=d>=dmax*(1-c.nearcritical_fraction);
          for b=1:c.nbolt
            rows=[rows;model_id phase ns expo b d(b) max(F(b,:))-min(F(b,:)) max(F(b,:)) double(near(b))];
          end
        end
        if ns==max(c.intervals_per_period)
            Fhistory{model_id,pi}=F;Qhistory{pi}=q;
        end
      end
    end
 end
end
model_table=array2table(models,'VariableNames',{'model_id','contrast','orientation_deg','minimum_eigenvalue'});
bolt_table=array2table(rows,'VariableNames',{'model_id','phase_deg','intervals_per_period','m','bolt','demand','force_range','force_peak','nearcritical'});
controls=array2table(control,'VariableNames',{'model_id','phase_deg','intervals_per_period','equilibrium_residual','minimum_tension','minimum_compression'});
keys=unique(bolt_table(:,1:4),'rows','stable');summary=keys;
summary.maximum_demand=zeros(height(keys),1);summary.nearcritical_count=zeros(height(keys),1);summary.hotspot_mask=zeros(height(keys),1);
for k=1:height(keys)
 sel=bolt_table.model_id==keys.model_id(k)&bolt_table.phase_deg==keys.phase_deg(k)&...
     bolt_table.intervals_per_period==keys.intervals_per_period(k)&bolt_table.m==keys.m(k);
 v=bolt_table(sel,:); summary.maximum_demand(k)=max(v.demand);
 summary.nearcritical_count(k)=sum(v.nearcritical);
 summary.hotspot_mask(k)=sum(2.^(v.bolt(logical(v.nearcritical))-1));
end
fine=summary(summary.intervals_per_period==max(c.intervals_per_period),:);
prev=summary(summary.intervals_per_period==c.intervals_per_period(end-1),:);
assert(isequal(fine{:,1:2},prev{:,1:2})&&isequal(fine.m,prev.m));
refine=abs(fine.maximum_demand-prev.maximum_demand)./fine.maximum_demand;
fine.refinement_change=refine;
spread=[];
for phase=c.load_phases_deg
 for expo=c.exponents
  v=fine(fine.phase_deg==phase&fine.m==expo,:);
  [lo,il]=min(v.maximum_demand);[hi,ih]=max(v.maximum_demand);
  spread=[spread;phase expo lo hi hi/lo v.model_id(il) v.model_id(ih) numel(unique(v.hotspot_mask))];
 end
end
ambiguity=array2table(spread,'VariableNames',{'phase_deg','m','minimum_Dmax','maximum_Dmax','max_min_ratio','min_model','max_model','different_nearcritical_sets'});
result=struct('configuration_count',nm,'configuration_path_count',nm*np,'bolt_time_histories',nm*np*c.nbolt,...
 'independent_experimental_specimens',0,'elapsed_seconds',toc(timer),...
 'maximum_axial_column_difference',max(abs(T(:,1,:)-T(:,1,1)),[],'all'),...
 'minimum_eigenvalue',min(model_table.minimum_eigenvalue),...
 'maximum_equilibrium_residual',max(controls.equilibrium_residual),...
 'minimum_tension',min(controls.minimum_tension),'minimum_compression',min(controls.minimum_compression),...
 'maximum_refinement_change',max(refine),'maximum_Dmax_ratio_m3',max(ambiguity.max_min_ratio(ambiguity.m==3)),...
 'maximum_Dmax_ratio_m5',max(ambiguity.max_min_ratio(ambiguity.m==5)),...
 'distinct_stiffness_matrices',1+(numel(c.contrasts)-1)*numel(c.orientations_deg),...
 'duplicate_uniform_controls',numel(c.orientations_deg),...
 'interpretation','An enumerated positive-energy family quantifies output ambiguity under the same axial column.');
result.all_checks_passed=result.maximum_equilibrium_residual<=c.tolerances.equilibrium &&...
 result.maximum_axial_column_difference<=c.tolerances.axial_identity &&...
 result.minimum_tension>0&&result.minimum_compression>0&&result.maximum_refinement_change<=c.tolerances.refinement_demand;
writetable(model_table,fullfile(out,'models.csv'));writetable(bolt_table,fullfile(out,'bolt_demand.csv'));
writetable(controls,fullfile(out,'equilibrium_contact.csv'));writetable(fine,fullfile(out,'configuration_results.csv'));
writetable(ambiguity,fullfile(out,'axial_equivalence_ambiguity.csv'));
save(fullfile(out,'family_native.mat'),'c','T','K','weights','Fhistory','Qhistory','model_table','bolt_table','controls','fine','ambiguity','result','-v7.3');
write_scientific_json(fullfile(out,'summary.json'),result);
assert(result.all_checks_passed,'Formal family verification criterion failed; outputs retained.');
end
