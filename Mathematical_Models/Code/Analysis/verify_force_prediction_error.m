function result=verify_force_prediction_error(out)
started=tic;
n=8; theta=(0:n-1)'*2*pi/n; sigma=.01;
B1=[ones(n,1)/n,zeros(n,2)];
B2=[zeros(n,1),sin(theta),cos(theta)];
T=.6*B1+.3*B2+.1*[cos(2*theta),sin(3*theta),cos(3*theta)];
H=[1 0 0 1;0 1 0 1;0 0 3 1];
designs={eye(3),[eye(3) eye(3)],[eye(3) eye(3) eye(3) eye(3)],...
 [1 0 0 0 0 0;0 1 0 0 0 0;0 0 1 1 1 1]};
names={'3 orthogonal','6 balanced','12 balanced','6 target-weighted'};
rowCells=cell(1,numel(designs));
for d=1:numel(designs)
 Q=designs{d}; k=size(Q,2); QQ=Q*Q'; assert(rank(Q)==3);
 exactFull=n*sigma^2*trace(H'*(QQ\H));
 directFull=0;
 X=[reshape(B1*Q,[],1),reshape(B2*Q,[],1)];
 G=[reshape(B1*H,[],1),reshape(B2*H,[],1)];
 beta=X\reshape(T*Q,[],1);
 bias=G*beta-reshape(T*H,[],1);
 exactConstrained=norm(bias)^2+sigma^2*trace(G*((X'*X)\G'));
 directConstrainedVariance=0;
 for j=1:n*k
  e=zeros(n*k,1);e(j)=1;E=reshape(e,n,k);
  delta=E*Q'/QQ*H;
  directFull=directFull+sigma^2*norm(delta,'fro')^2;
  deltaConstrained=G*(X\e);
  directConstrainedVariance=directConstrainedVariance+sigma^2*norm(deltaConstrained)^2;
 end
 directConstrained=norm(bias)^2+directConstrainedVariance;
 assert(abs(exactFull-directFull)<1e-12);
 assert(abs(exactConstrained-directConstrained)<1e-12);
 rowCells{d}=struct('design',names{d},'queries',k,'sum_squared_input_norms',sum(Q.^2,'all'),...
  'full_expected_squared_error',exactFull,'full_basis_sum',directFull,...
  'constrained_squared_bias',norm(bias)^2,'constrained_variance',directConstrainedVariance,...
  'constrained_expected_squared_error',exactConstrained,'constrained_basis_sum',directConstrained);
end
rows=[rowCells{:}];
result=struct('status','PASS','runtime',version,'analysis_seconds',toc(started),'rows',rows,...
 'interpretation','Exact covariance checks for force predictions, not a theorem for rainflow demand error.',...
 'source_function','Code/Analysis/verify_force_prediction_error.m');
save(fullfile(out,'force_mse_native.mat'),'result','T','H','designs','B1','B2','sigma');
fid=fopen(fullfile(out,'force_mse_matlab_audit.json'),'w','n','UTF-8');
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(result,PrettyPrint=true));disp(jsonencode(result));
end
