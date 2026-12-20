function check_prediction_algorithms(output)
here=fileparts(mfilename('fullpath'));addpath(here);maxNumCompThreads(1);
assert(~isfolder(output));mkdir(output);rng(20261022,'twister');
[x,y,z]=ndgrid([0 50000 100000],[-48000 0 48000],[-48000 0 48000]);Q=[x(:),y(:),z(:)];
coef=randn(4,296);coef(2:end,:)=coef(2:end,:)/10000;coef(1,1:8)=34000;coef(1,9:104)=34000/(pi*100);
Y=[ones(27,1),Q]*coef;t=linspace(0,2*pi,65)';
query=[1000*(50+25*sin(t+.61)+7*sin(3*t+.20)),1e6*(10*cos(t-.40)+3*sin(2*t+.70))/350,1e6*(8*sin(2*t+.90)+4*cos(3*t-.20))/350];
truth=[ones(65,1),query]*coef;maps=fit_response_maps(Q,Y,false);pred=predict_response_maps(maps,query);
errs=zeros(1,3);methods={'affine','quadratic','trilinear'};
for k=1:3,errs(k)=max(abs(pred.(methods{k})-truth),[],'all');end
assert(max(errs)<1e-9);
[metrics,detail]=evaluate_fixed_point_predictions(truth,truth);assert(height(metrics)==4&&all(metrics.joint_pass)&&all(metrics.Dmax_ratio==1));
[mf,df]=evaluate_force_predictions(truth(:,1:8),truth(:,1:8));assert(all(mf.joint_pass)&&isequal(df.force_prediction,detail.force_prediction));
S=reconstruct_fixed_point_stress(truth);assert(isequal(size(S),[12288 65]));
theta=2*pi*37/128;expected=truth(:,9)+truth(:,105)*sin(theta)-truth(:,201)*cos(theta);assert(max(abs(S(38,:)'-expected))<1e-12);
bad=0;
try,fit_response_maps(Q([1:26 26],:),Y,false);catch,bad=bad+1;end
try,q=Q;q(1,1)=NaN;fit_response_maps(q,Y,false);catch,bad=bad+1;end
try,y=truth;y(1,1)=NaN;evaluate_fixed_point_predictions(y,truth);catch,bad=bad+1;end
assert(bad==3);
gp=fit_normalized_gaussian_process(Q,Y(:,[1 9 200]));assert(all(gp.sdY>=1)&&gp.normalized_noise_sd==1e-6&&gp.normalized_jitter_variance==1e-12);
for j=1:3,assert(size(gp.models{j}.optimizer_runs,1)==3);end
flags=cellfun(@(m)m.selected_flag,gp.models);
sampling=evaluate_reference_sampling(truth);assert(height(sampling)==3&&all(isfinite(sampling.worst_bolt_range_change)));
write_result_json(fullfile(output,'test_receipt.json'),struct('status','PASS','MATLAB',version,...
    'scope','Analytical affine 296-output fixture and three-output GP normalization test. No new finite-element responses.',...
    'affine_quadratic_trilinear_max_abs',errs,'fixed_stress_points',size(S,1),'negative_cases_rejected',bad,...
    'GP_selected_flags',flags,'GP_fit_channels',3,'new_FE_data_used',false));
save(fullfile(output,'test_scientific_arrays.mat'),'Q','Y','query','truth','coef','metrics','mf','gp');
end
