function result=mechanical_enhanced_reference(root,output_directory)
out=fullfile(output_directory,'Enhanced_Reference');mkdir(out);
entry.cases=struct('name',{'enhanced_ray40','enhanced_ray80'},'ray_layers',{40,80},'path',{fullfile(root,'Raw/Enhanced_Reference/ray40_sections.csv'),fullfile(root,'Raw/Enhanced_Reference/ray80_sections.csv')});
A=pi*100;Z=pi*1000/4;sref=34000/A;theta=(0:127)*2*pi/128;
assert(abs(demand([0 1 0 1 0],3,1)-2)<1e-12);
rows={};
for ic=1:numel(entry.cases)
 cc=entry.cases(ic);
 T=readtable(cc.path,'TextType','string');assert(height(T)==65*96);
 for stride=[1,2]
  ids=1:stride:65;
  for b=1:8
   force=zeros(numel(ids),1);frange=0;fd=[0 0];coarse=[0 0];critical=zeros(1,4);
   for j=1:12
    B=sortrows(T(T.bolt==b&T.section_index==j,:),'step_index');assert(height(B)==65);
    F=B.SF1_N(ids);M1=B.SM1_Nmm(ids);M2=B.SM2_Nmm(ids);
    force=force+F/12;
    S=F/A+(M1*sin(theta)-M2*cos(theta))/Z;
    frange=max(frange,max(range(S,1)));
    for k=1:128
     dd=[demand(S(:,k),3,sref),demand(S(:,k),5,sref)];
     for q=1:2
      if dd(q)>fd(q),fd(q)=dd(q);critical(2*q-1:2*q)=[j theta(k)];end
     end
     if mod(k,2)==1,coarse=max(coarse,dd);end
    end
   end
   rows(end+1,:)={string(cc.name),cc.ray_layers,stride,b,range(force),demand(force,3,34000),demand(force,5,34000),frange,fd(1),fd(2),critical(1),critical(2),critical(3),critical(4),max(abs(fd-coarse)./max(abs(fd),realmin))};
  end
 end
end
M=cell2table(rows,'VariableNames',{'case_name','ray_layers','stride','bolt','axial_range_N','axial_D3','axial_D5','fiber_range_MPa','fiber_D3','fiber_D5','fiber_D3_section','fiber_D3_angle_rad','fiber_D5_section','fiber_D5_angle_rad','angular_change'});
writetable(M,fullfile(out,'fixed_coordinate_metrics.csv'));
ref=M(M.ray_layers==80&M.stride==1,:);old=M(M.ray_layers==40&M.stride==1,:);
ref=sortrows(ref,'bolt');old=sortrows(old,'bolt');checks={};
for name=["axial_range_N","fiber_range_MPa","axial_D3","axial_D5","fiber_D3","fiber_D5"]
 a=old.(name);b=ref.(name);
 if contains(name,"range")
  if name=="axial_range_N",den=max(b,100);else,den=b;end
  delta=relative(a,b,den);value=max(delta);aggregation="maximum per-bolt relative range difference";
 else
  value=relative(max(a),max(b),max(b));aggregation="relative difference of connection maxima";
 end
 checks(end+1,:)={name,aggregation,value,0.05,value<=0.05};
end
C=cell2table(checks,'VariableNames',{'quantity','aggregation','relative_change','threshold','pass'});writetable(C,fullfile(out,'mesh_comparison.csv'));
result=struct('complete_cycles',1,'endpoints_per_cycle',65,'fixed_material_sections',96,'all_output_checks_pass',all(C.pass));
end
function d=demand(h,m,ref)
if range(h)==0,d=0;return,end
rf=rainflow(double(h(:)));d=sum(rf(:,1).*(rf(:,2)/ref).^m);
end
function r=relative(a,b,den)
assert(all(isfinite(a(:)))&&all(isfinite(b(:)))&&all(isfinite(den(:))));
r=zeros(size(a));nz=den~=0;r(nz)=abs(a(nz)-b(nz))./abs(den(nz));r(~nz & a~=b)=Inf;
end
