function Qr=rotate_moment_inputs(Q,k)
R=cat(3,[1 0;0 1],[0 -1;1 0],[-1 0;0 -1],[0 1;-1 0]);
Qr=Q;Qr(:,2:3)=Q(:,2:3)*R(:,:,mod(k,4)+1)';
end
