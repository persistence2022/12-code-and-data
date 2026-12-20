function F=predict_transfer_history(T,Q,F0)
assert(size(T,2)==3 && size(Q,1)==3 && size(T,1)==numel(F0));
assert(all(isfinite([T(:);Q(:);F0(:)])));
F=T*Q+F0(:);
end
