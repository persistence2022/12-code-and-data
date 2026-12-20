function summary = paired_design_precision(source,destination)
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(source)
    source = fullfile(here,'..','Mathematical_Models','Data','Derived',...
        'Probe_Design','equal_energy_results.csv');
end
T = readtable(source);
assert(height(T)==360000)
assert(isequal(logical(T.goal_path_used),ismember(T.path_index,[1 5 9])))
T = T(T.goal_path_used==0 & T.method_id==2 & ismember(T.design_id,[2 5]),:);
assert(all(T.probe_count==6))
assert(all(T.probe_condition(T.design_id==2)==1))
assert(all(abs(T.probe_condition(T.design_id==5)-2)<1e-12))
pass = T.maximum_range_error<=.05 & T.Dmax_ratio>=.90 & ...
    T.Dmax_ratio<=1.10 & T.hotspot_regret<=.05;
assert(all(pass==T.joint_pass))
ids = unique(T.model_id);
assert(isequal(ids,[1;37;64]))
assert(isequal(unique(T.noise_sd_N),[0;.001;.005;.01;.02]))
rows = zeros(10,9);
n = 0;
for sigma = unique(T.noise_sd_N)'
    for m = [3 5]
        A = zeros(100,3,2);
        for r = 1:3
            for j = 1:2
                design = [2 5];
                q = T(T.model_id==ids(r) & T.design_id==design(j) & ...
                    T.m==m & T.noise_sd_N==sigma,:);
                q = sortrows(q,{'noise_replicate','path_index'});
                assert(isequal(q.noise_replicate,repelem((1:100)',9)))
                assert(isequal(q.path_index,repmat([2 3 4 6 7 8 10 11 12]',100,1)))
                A(:,r,j) = mean(reshape(q.joint_pass,9,100),1)';
            end
        end
        D = 100*(A(:,:,2)-A(:,:,1));
        se = sqrt(sum(var(D,0,1))/(3^2*100));
        n = n+1;
        rows(n,:) = [sigma,m,100*mean(A(:,:,1),'all'),100*mean(A(:,:,2),'all'),...
            mean(D,1),mean(D,'all'),se];
    end
end
summary = array2table(rows,'VariableNames',{'noise_sd_N','exponent',...
    'balanced_acceptance_pct','weighted_acceptance_pct','gain_model_1_pp',...
    'gain_model_37_pp','gain_model_64_pp','mean_gain_pp','paired_MCSE_pp'});
if nargin>1
    writetable(summary,destination)
end
end
