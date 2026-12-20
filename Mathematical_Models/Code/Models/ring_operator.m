function model = ring_operator(c,contrast,orientation)
n=c.nbolt;theta=(0:n-1)'*2*pi/n;E=zeros(n);
for i=1:n,E(i,i)=1;E(i,mod(i,n)+1)=-1;end
edge_theta=theta+pi/n;
w=c.edge_mean*(1+contrast*cos(2*(edge_theta-deg2rad(orientation))));
assert(all(w>0),'The energy model requires positive edge stiffness.');
K=(c.bolt_stiffness+c.contact_stiffness)*eye(n)+E'*diag(w)*E;
B=[ones(n,1),2*sin(theta),-2*cos(theta)]/n;
T=c.bolt_stiffness*(K\B);
model=struct('K',K,'T',T,'B',B,'E',E,'weights',w,'theta',theta,...
    'minimum_eigenvalue',min(eig(K)));
end
