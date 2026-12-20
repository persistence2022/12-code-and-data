function [selected,info]=select_target_weighted_probes(candidateQ,budget,goalQ,opts)
arguments
    candidateQ double
    budget (1,1) double
    goalQ double
    opts.ridge (1,1) double = 1e-10
end
assert(size(candidateQ,1)==3 && size(goalQ,1)==3);
assert(budget==floor(budget) && budget>=1 && budget<=size(candidateQ,2));
assert(all(isfinite([candidateQ(:);goalQ(:)])));
W=goalQ*goalQ'/size(goalQ,2);A=opts.ridge*eye(3);selected=zeros(1,budget);
objective=zeros(1,budget);
for k=1:budget
    candidates=setdiff(1:size(candidateQ,2),selected(1:k-1));
    scores=zeros(size(candidates));
    for j=1:numel(candidates)
        q=candidateQ(:,candidates(j));scores(j)=trace(W/(A+q*q'));
    end
    [objective(k),pick]=min(scores);selected(k)=candidates(pick);
    q=candidateQ(:,selected(k));A=A+q*q';
end
Q=candidateQ(:,selected);s=svd(Q);r=rank(Q);c=Inf;if r==3,c=s(1)/s(3);end
info=struct('rank',r,'condition',c,'objective',objective,...
    'goal_input_count',size(goalQ,2),'uses_response_labels',false,...
    'method','Greedy input-path-weighted A-optimal design with deterministic first-index tie break.');
end
