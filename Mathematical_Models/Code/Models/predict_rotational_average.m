function F=predict_rotational_average(maps,Q,method)
n=size(Q,1);batch=zeros(4*n,3);
for k=0:3,batch(k*n+(1:n),:)=rotate_moment_inputs(Q,k);end
raw=predict_global_response(maps,batch,method);
assert(size(raw,1)==8,'The prescribed group action is for the eight-bolt ring.');
F=zeros(8,n);
for k=0:3,F=F+circshift(raw(:,k*n+(1:n)),-2*k,1)/4;end
end
