function prepared=prepare_gaussian_process(model)
prepared=model;prepared.prediction_cache=cell(size(model.models));
for j=1:numel(model.models)
    p=model.models{j}.parameters;z=model.Z./exp(p(1:3));
    prepared.prediction_cache{j}=struct('scaled_training',z,...
        'training_squared_norm',sum(z.^2,2)','signal_variance',exp(2*p(4)));
end
end
