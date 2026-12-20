function summary=run_prediction_analysis(cfg,out)
includeGP=true;
assert(~isfolder(out),'Choose a new output directory.');mkdir(out);
t=tic;maps=fit_response_maps(cfg.training.Q,cfg.training.Y,includeGP);fitSeconds=toc(t);
save(fullfile(out,'fitted_maps.mat'),'maps','-v7.3');
modelExport=struct('Q',maps.Q,'Y',maps.Y,'center',maps.center,'scale',maps.scale,'affine',maps.affine,'quadratic',maps.quadratic);
if includeGP,modelExport.gp=maps.gp;end
write_result_json(fullfile(out,'model_parameters.json'),modelExport);
pred=predict_response_maps(maps,cfg.path.Q);pred.local_full=cfg.local.Y0+cfg.path.Q*cfg.local.T';
theta=(0:7)'*pi/4;sv=sin(theta);cv=cos(theta);T=cfg.local.T(1:8,:);
aa=mean(T(:,1));bb=(sv'*T(:,2)-cv'*T(:,3))/(sv'*sv+cv'*cv);
Ttwo=[aa*ones(8,1),bb*sv,-bb*cv];pred.two_gain=cfg.local.Y0(1:8)+cfg.path.Q*Ttwo';
methods={'affine','quadratic','trilinear','local_full','two_gain'};if includeGP,methods{end+1}='gp';end
allMetrics=table;details=struct;trainingPred=predict_response_maps(maps,cfg.training.Q);
trainingRows=cell(0,6);optimizerRows=cell(0,12);
repeatRows=cell(0,5);
for r=1:size(cfg.excluded_repeats.Q,1)
    index=find(all(abs(cfg.training.Q-cfg.excluded_repeats.Q(r,:))<1e-7,2));assert(isscalar(index));
    difference=cfg.excluded_repeats.Y(r,:)-cfg.training.Y(index,:);
    repeatRows(end+1,:)={r,index,max(abs(difference(1:8))),max(abs(difference(9:end))),sqrt(mean(difference(1:8).^2))};
end
writetable(cell2table(repeatRows,'VariableNames',{'excluded_repeat','matched_training_row','maximum_force_difference_N','maximum_coefficient_difference_MPa','force_RMSE_N'}),fullfile(out,'excluded_repeat_diagnostics.csv'));
for k=1:numel(methods)
    method=methods{k};H=pred.(method);assert(all(isfinite(H),'all'),'Nonfinite prescribed model output.');
    if strcmp(method,'two_gain'),[m,d]=evaluate_force_predictions(H,cfg.path.Y(:,1:8));
    else,[m,d]=evaluate_fixed_point_predictions(H,cfg.path.Y);end
    m=addvars(m,repmat(string(method),height(m),1),'Before',1,'NewVariableNames','method');allMetrics=[allMetrics;m];details.(method)=d;
    writematrix(H,fullfile(out,[method '_predictions.csv']));
    writematrix(d.force_reference,fullfile(out,[method '_reference_force_demand.csv']));
    writematrix(d.force_prediction,fullfile(out,[method '_predicted_force_demand.csv']));
    if ~strcmp(method,'two_gain')
        writematrix(d.stress_reference,fullfile(out,[method '_reference_stress_demand.csv']));
        writematrix(d.stress_prediction,fullfile(out,[method '_predicted_stress_demand.csv']));
    end
    if isfield(trainingPred,method)
        residual=trainingPred.(method)-cfg.training.Y;
        for j=1:296
            unit='MPa';if j<=8,unit='N';end
            trainingRows(end+1,:)={method,j,unit,sqrt(mean(residual(:,j).^2)),max(abs(residual(:,j))),NaN};
        end
    end
end
if includeGP
    for j=1:296
        unit='MPa';if j<=8,unit='N';end
        gm=maps.gp.models{j};
        for k=1:3,optimizerRows(end+1,:)=[{j,unit},num2cell(gm.optimizer_runs(k,:))];end
    end
    writetable(cell2table(optimizerRows,'VariableNames',{'channel','unit','start','NLL','flag','function_count','iterations','log_l1','log_l2','log_l3','log_signal_SD','selected'}),fullfile(out,'GP_optimizer_starts.csv'));
    writematrix(maps.gp.physical_diagonal_sd',fullfile(out,'GP_physical_diagonal_SD.csv'));
end
writetable(cell2table(trainingRows,'VariableNames',{'method','channel','unit','training_RMSE','training_max_abs','reserved'}),fullfile(out,'training_residuals.csv'));
writetable(allMetrics,fullfile(out,'prediction_metrics.csv'));writematrix(cfg.path.Y,fullfile(out,'reference_outputs.csv'));writematrix(cfg.path.Q,fullfile(out,'path_inputs.csv'));
sampling=evaluate_reference_sampling(cfg.path.Y);writetable(sampling,fullfile(out,'reference_sampling.csv'));
save(fullfile(out,'prediction_native.mat'),'cfg','pred','allMetrics','details','sampling','-v7.3');
summary=struct('status','COMPLETE','MATLAB',version,'training_unique_states',27,...
    'excluded_repeat_states',3,'prescribed_paths',1,'metric_rows',height(allMetrics),...
    'joint_passes',sum(allMetrics.joint_pass),'fit_seconds',fitSeconds,...
    'temporal_sampling_trigger',any(~sampling.sampling_pass(1:2)),...
    'angular_sampling_pass',sampling.sampling_pass(3),'independent_physical_replicates',0);
write_result_json(fullfile(out,'summary.json'),summary);
end
