function out=compute_decision_bounds(lower,upper,nearFraction,regretTolerance)
if nargin<3,nearFraction=.98;end
if nargin<4,regretTolerance=.05;end
lower=lower(:);upper=upper(:);
assert(all(isfinite([lower;upper])) && all(lower>=0) && all(upper>=lower));
[bestLower,j]=max(lower);maxUpper=max(upper);
set=find(upper>=nearFraction*bestLower);bound=NaN;
if maxUpper>0,bound=1-bestLower/maxUpper;end
out=struct('selected_bolt',j,'possible_near_critical_set',set',...
    'set_size',numel(set),'regret_upper_bound',bound,...
    'within_requested_regret_if_bounds_valid',isfinite(bound)&&bound<=regretTolerance,...
    'logical_condition','Requires simultaneous bounds for all true fixed-bolt demands; synthetic noise quantiles alone do not establish that condition.');
end
