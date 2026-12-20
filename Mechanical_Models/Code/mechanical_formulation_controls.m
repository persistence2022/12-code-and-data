function result=mechanical_formulation_controls(root,out)
cfg=jsondecode(fileread(fullfile(root,'Protocol','diagnostic_inputs.json')));
O=fullfile(out,'Formulation_Controls');mkdir(O);cols={};energies={};outer={};fields={};allT=struct;
for grid=string({cfg.baselines.configuration})
 for loc=["inner","outer"]
  for axis=["N","Mx"]
   cs=cfg.probes(strcmp({cfg.probes.configuration},grid)&strcmp({cfg.probes.location},loc)&strcmp({cfg.probes.axis},axis));
   if isempty(cs),continue,end
   [T,cp,cm,ep,em]=pair(root,cs);key=grid+"_"+loc+"_"+axis;allT.(key)=T;
   for b=1:8,cols(end+1,:)={grid,loc,axis,b,T(b)};end
   if loc=="inner"
    base=cfg.baselines(strcmp({cfg.baselines.configuration},grid));ee=readtable(fullfile(root,base.energy));ee=ee(end,:);
    for label=["ALLAE","ALLSE","ALLIE","ALLCCE","ALLCCSD","ALLCCDW"]
     curvature=(ep.(label)+em.(label)-2*ee.(label))/400^2;
     bound=(.5*double(eps(single(ep.(label))))+.5*double(eps(single(em.(label))))+double(eps(single(ee.(label)))))/400^2;
     energies(end+1,:)={grid,axis,label,curvature,bound};
    end
   else
    b=sum(T);c=(cp.upper_contact_force_z_N-cm.upper_contact_force_z_N)/800;
    outer(end+1,:)={grid,b,c,b-(1+c),abs(c/b),(1+abs(c))/abs(b)};
   end
  end
 end
end
grid="enhanced_ray40_strict";cs=cfg.probes(strcmp({cfg.probes.configuration},grid));
[T,cp,cm]=pair(root,cs);allT.(grid+"_outer_N")=T;b=sum(T);c=(cp.upper_contact_force_z_N-cm.upper_contact_force_z_N)/800;
outer(end+1,:)={grid,b,c,b-(1+c),abs(c/b),(1+abs(c))/abs(b)};
for b=1:8,cols(end+1,:)={grid,"outer","N",b,T(b)};end
pairs={"reduced_ray10","incompatible_ray10";"reduced_ray10","reduced_ray10_direct_contact";"incompatible_ray10","incompatible_ray20";"reduced_ray10","enhanced_ray10";"incompatible_ray10","enhanced_ray10";"incompatible_ray20","enhanced_ray10";"incompatible_ray20","incompatible_ray40";"enhanced_ray10","enhanced_ray20";"incompatible_ray20","enhanced_ray20"};changes={};
for k=1:size(pairs,1)
 for axis=["N","Mx"]
  a=allT.(pairs{k,1}+"_inner_"+axis);b=allT.(pairs{k,2}+"_inner_"+axis);
  changes(end+1,:)={pairs{k,1},pairs{k,2},"inner",axis,norm(a-b)/norm(b)};
 end
end
for p={"enhanced_ray20","enhanced_ray40";"incompatible_ray40","enhanced_ray40";"enhanced_ray40","enhanced_ray80";"enhanced_ray40","enhanced_ray40_strict"}'
 a=allT.(p{1}+"_outer_N");b=allT.(p{2}+"_outer_N");changes(end+1,:)={p{1},p{2},"outer","N",norm(a-b)/norm(b)};
end
contactNames=["reduced_ray10","incompatible_ray10","enhanced_ray10"];contactTables=cell(1,3);
for k=1:3
 base=cfg.baselines(strcmp({cfg.baselines.configuration},contactNames(k)));C=readtable(fullfile(root,base.contact),'TextType','string');C=C(C.step=="Lock",:);C=sortrows(C,'node');contactTables{k}=C;
end
for k=1:2
 A=contactTables{k};B=contactTables{3};assert(isequal(A.node,B.node)&&isequal(A.weight_mm2,B.weight_mm2));
 w=A.weight_mm2;ap=A.CPRESS_MPa;bp=B.CPRESS_MPa;aa=ap>0;bb=bp>0;
 fields(end+1,:)={contactNames(k),contactNames(3),sqrt(sum(w.*(ap-bp).^2)/sum(w.*bp.^2)),sum(w(aa&bb))/sum(w(aa|bb)),max(abs(ap-bp))};
end
writetable(cell2table(cols,'VariableNames',{'configuration','location','axis','bolt','transfer_N_per_Nequiv'}),fullfile(O,'bolt_transfer.csv'));
writetable(cell2table(energies,'VariableNames',{'configuration','axis','energy','central_curvature_mm_per_N','float32_rounding_bound_mm_per_N'}),fullfile(O,'energy_curvatures.csv'));
writetable(cell2table(outer,'VariableNames',{'configuration','b','c','rho','contact_condition','paired_condition'}),fullfile(O,'outer_force_conditioning.csv'));
writetable(cell2table(changes,'VariableNames',{'reference','comparison','location','axis','relative_column_change'}),fullfile(O,'column_comparisons.csv'));
writetable(cell2table(fields,'VariableNames',{'reference','comparison','weighted_pressure_L2_relative','positive_pressure_support_Jaccard','maximum_pressure_difference_MPa'}),fullfile(O,'same_grid_contact_comparison.csv'));
result=struct('paired_probe_columns',numel(fieldnames(allT)),'comparisons',size(changes,1),'energy_curvatures',size(energies,1));
end
function [T,p,m,ep,em]=pair(root,cs)
assert(numel(cs)==2);a=cs([cs.sign]==1);b=cs([cs.sign]==-1);
A=readtable(fullfile(root,a.sections));B=readtable(fullfile(root,b.sections));
if height(A)>96,A=A(end-95:end,:);end
if height(B)>96,B=B(end-95:end,:);end
assert(height(A)==96&&height(B)==96);T=zeros(8,1);
for i=1:8,T(i)=(mean(A.SF1_N(A.bolt==i))-mean(B.SF1_N(B.bolt==i)))/800;end
p=readtable(fullfile(root,a.endpoint));p=p(end,:);m=readtable(fullfile(root,b.endpoint));m=m(end,:);
ep=readtable(fullfile(root,a.energy));ep=ep(end,:);em=readtable(fullfile(root,b.energy));em=em(end,:);
end
