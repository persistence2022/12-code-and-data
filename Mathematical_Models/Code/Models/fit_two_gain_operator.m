function model=fit_two_gain_operator(Q,Y,theta)
theta=theta(:);n=numel(theta);
assert(size(Q,1)==3 && isequal(size(Y),[n size(Q,2)]));
A=ones(n,1)*Q(1,:);B=sin(theta)*Q(2,:)-cos(theta)*Q(3,:);
X=[A(:),B(:)];assert(rank(X)==2,'Two symmetry parameters are not identified.');
ab=X\Y(:);T=[ab(1)*ones(n,1),ab(2)*sin(theta),-ab(2)*cos(theta)];
model=struct('T',T,'parameters',ab,'method','symmetric2','identified',true,...
    'rank',rank(Q),'condition',cond(Q),'query_count',size(Q,2),...
    'residual_relative',norm(Y-T*Q,'fro')/max(norm(Y,'fro'),eps),...
    'assumption','Independent axial and bending gains with rotationally symmetric circular geometry.');
end
