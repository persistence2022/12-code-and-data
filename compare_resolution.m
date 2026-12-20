function [stability,forces] = compare_resolution(out)
if nargin==0, out=tempname; end
assert(~isfolder(out)&&~isfile(out),'Choose a fresh output directory.');
base=fileparts(mfilename('fullpath'));
oldpath=path;
oldthreads=maxNumCompThreads;
cleanupPath=onCleanup(@()path(oldpath));
cleanupThreads=onCleanup(@()maxNumCompThreads(oldthreads));
maxNumCompThreads(1);
addpath(fullfile(base,'Enhanced_Example','Code'));
run_research('enhanced','status');
cfg=jsondecode(fileread(fullfile(base,'Enhanced_Example','Data','Derived','model_inputs.json')));
cfg.local.Y0=reshape(cfg.local.Y0,1,[]);
assert(isequal(size(cfg.path.Y),[257 296])&&isequal(size(cfg.sampling_reference.Y),[129 296]));
assert(max(abs(cfg.sampling_reference.Q-cfg.path.Q(1:2:end,:)),[],'all')<1e-7);
mkdir(out);
run_prediction_analysis(cfg,fullfile(out,'fine'));
coarse=cfg;
coarse.path=cfg.sampling_reference;
run_prediction_analysis(coarse,fullfile(out,'coarse'));
A=readtable(fullfile(out,'coarse','prediction_metrics.csv'),'TextType','string');
B=readtable(fullfile(out,'fine','prediction_metrics.csv'),'TextType','string');
stability=A(:,{'method','functional','m'});
assert(isequal(stability,B(:,{'method','functional','m'}))&&height(A)==22)
for n=["worst_range_error" "Dmax_ratio" "fixed_location_regret" "selected_bolt_regret" ...
        "normalized_RMSE" "reference_Dmax" "predicted_Dmax" "nearcritical_Jaccard"]
    stability.(n+"_129")=A.(n);
    stability.(n+"_257")=B.(n);
    stability.(n+"_change")=B.(n)-A.(n);
end
for n=["selected_bolt" "selected_section" "selected_angle_index" ...
        "reference_nearcritical_count" "predicted_nearcritical_count"]
    stability.(n+"_129")=A.(n);
    stability.(n+"_257")=B.(n);
    stability.(n+"_unchanged")=(A.(n)==B.(n))|(isnan(A.(n))&isnan(B.(n)));
end
stability.joint_pass_129=logical(A.joint_pass);
stability.joint_pass_257=logical(B.joint_pass);
stability.joint_flag_unchanged=A.joint_pass==B.joint_pass;
stability.demand_pass_129=A.Dmax_ratio>=0.9&A.Dmax_ratio<=1.1;
stability.demand_pass_257=B.Dmax_ratio>=0.9&B.Dmax_ratio<=1.1;
a=coarse.path.Y(:,1:8);
b=cfg.path.Y(:,1:8);
r1=(max(a,[],1)-min(a,[],1))';
r2=(max(b,[],1)-min(b,[],1))';
assert(all(r2>0));
d=abs(r1-r2);
forces=table((1:8)',r1,r2,d,d./max(r2,100),d./r2,r2<100, ...
    'VariableNames',{'bolt','range_129_N','range_257_N','absolute_change_N', ...
    'relative_change_with_100N_floor','relative_change_without_floor','floor_active'});
writetable(stability,fullfile(out,'resolution_stability.csv'));
writetable(forces,fullfile(out,'force_range_resolution_diagnostic.csv'));
end
