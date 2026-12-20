function F=predict_global_response(maps,Q,method)
switch string(method)
    case "affine"
        Z=(Q-maps.center)./maps.scale;
        F=([ones(size(Q,1),1),Z]*maps.affine)';
    case "quadratic"
        Z=(Q-maps.center)./maps.scale;
        V=[ones(size(Z,1),1),Z,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)];
        F=(V*maps.quadratic)';
    case "trilinear"
        F=zeros(size(maps.F,2),size(Q,1));
        for b=1:size(F,1),F(b,:)=maps.trilinear{b}(Q)';end
    case "gp_initial"
        F=predict_gaussian_process_prepared(maps.gp_initial,Q)';
    case "gp_converged"
        F=predict_gaussian_process_prepared(maps.gp_converged,Q)';
    otherwise
        error('Unknown method %s',method);
end
assert(all(isfinite(F),'all'),'Nonfinite prediction must not be silently dropped.');
end
