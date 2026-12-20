function out = decompose_peak_demand(source, destination)
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(source)
    source = fullfile(here,'..','Enhanced_Example','Data','Derived','Results');
end
Y = readmatrix(fullfile(source,'reference_outputs.csv'));
assert(isequal(size(Y),[257 296]) && all(isfinite(Y),'all'))
M = readtable(fullfile(source,'prediction_metrics.csv'),'TextType','string');
assert(height(M)==22)
out = table;
for kind = ["mean_force","fixed_point_stress"]
    if kind=="mean_force"
        scale = 34000;
        fileKind = "force";
    else
        scale = 34000/(100*pi);
        fileKind = "stress";
    end
    R = histories(Y,kind);
    [spanR,DR] = demand(R,scale);
    methods = unique(M.method(M.functional==kind),'stable');
    for j = 1:numel(methods)
        method = methods(j);
        H = histories(readmatrix(fullfile(source,method+"_predictions.csv")),kind);
        assert(isequal(size(H),size(R)) && all(isfinite(H),'all'))
        [spanH,DH] = demand(H,scale);
        [spanMatched,DM] = demand((H-H(1,:)).*(spanR./spanH),scale);
        closeEnough(spanMatched,spanR)
        closeEnough(DH.*(spanR./spanH)'.^[3 5],DM)
        closeEnough(readmatrix(fullfile(source,method+"_reference_"+fileKind+"_demand.csv")),DR)
        closeEnough(readmatrix(fullfile(source,method+"_predicted_"+fileKind+"_demand.csv")),DH)
        for m = [3 5]
            k = (m-1)/2;
            row = M(M.method==method & M.functional==kind & M.m==m,:);
            assert(height(row)==1)
            [ref,i] = max(DR(:,k));
            [pred,l] = max(DH(:,k));
            [matched,t] = max(DM(:,k));
            spanRatio = spanH(i)/spanR(i);
            rangeFactor = spanRatio^m;
            countFactor = DM(i,k)/ref;
            locationFactor = pred/DH(i,k);
            peakRatio = pred/ref;
            regret = 1-DR(l,k)/ref;
            matchedRatio = matched/ref;
            matchedRegret = 1-DR(t,k)/ref;
            closeEnough(rangeFactor*countFactor*locationFactor,peakRatio)
            assert(l==row.selected_index)
            closeEnough(peakRatio,row.Dmax_ratio)
            closeEnough(regret,row.fixed_location_regret)
            closeEnough(max(abs(spanH-spanR)./max(spanR,scale/340)),row.worst_range_error)
            closeEnough(sqrt(mean((H-R).^2,'all'))/scale,row.normalized_RMSE)
            out = [out; table(method,kind,m,i,l,spanR(i),spanH(i),spanRatio,...
                rangeFactor,countFactor,locationFactor,peakRatio,regret,t,matchedRatio,matchedRegret,...
                'VariableNames',{'method','functional','m','reference_index','predicted_index',...
                'reference_span','predicted_span_at_reference','span_ratio','span_power_factor',...
                'normalized_count_factor','spatial_max_factor','peak_ratio','regret',...
                'range_matched_index','range_matched_peak_ratio','range_matched_regret'})];
        end
    end
end
assert(height(out)==height(M))
if nargin>1
    writetable(out,destination)
end
end

function H = histories(Y,kind)
if kind=="mean_force"
    H = Y(:,1:8);
else
    a = (0:127)*(2*pi/128);
    H = zeros(size(Y,1),96*128);
    for s = 1:96
        H(:,128*(s-1)+(1:128)) = Y(:,8+s)+Y(:,104+s).*sin(a)-Y(:,200+s).*cos(a);
    end
end
end

function [span,D] = demand(H,scale)
span = max(H,[],1)-min(H,[],1);
assert(all(span>0 & isfinite(span)),'A normalized range needs positive span at every location.')
D = zeros(numel(span),2);
for c = 1:numel(span)
    cycles = rainflow(H(:,c));
    D(c,:) = cycles(:,1)'*((cycles(:,2)/scale).^[3 5]);
end
assert(all(D>0 & isfinite(D),'all'))
end

function closeEnough(a,b)
assert(isequal(size(a),size(b)))
assert(all(abs(a-b)<=1e-10*max(abs(b),1e-10),'all'),'Inconsistent decomposition or inputs.')
end
