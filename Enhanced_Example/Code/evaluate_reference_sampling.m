function checks=evaluate_reference_sampling(Y)
assert(size(Y,2)==296&&all(isfinite(Y),'all')&&mod(size(Y,1)-1,2)==0);
S=reconstruct_fixed_point_stress(Y);F=Y(:,1:8)';checks=table;
for kind=1:2
    if kind==1,H=F;name="mean_force";scale=34000;floorR=100;np=1;
    else,H=S;name="fixed_point_stress";scale=34000/(pi*100);floorR=0;np=12*128;end
    A=H(:,1:2:end);B=H;ra=max(A,[],2)-min(A,[],2);rb=max(B,[],2)-min(B,[],2);
    ra=max(reshape(ra,np,8),[],1);rb=max(reshape(rb,np,8),[],1);
    delta=abs(ra-rb);den=max(rb,floorR);er=zeros(size(delta));nz=den>0;
    er(nz)=delta(nz)./den(nz);er(~nz&delta>0)=Inf;
    da=max(count_range_power(A,[3 5],scale),[],1);db=max(count_range_power(B,[3 5],scale),[],1);
    ed=zeros(1,2);nz=db>0;ed(nz)=abs(da(nz)-db(nz))./db(nz);ed(~nz&da>0)=Inf;
    checks=[checks;table(name,"temporal_nested_subset",max(er),ed(1),ed(2),...
        all(isfinite([er ed]))&&max([er ed])<=.01,...
        'VariableNames',{'functional','comparison','worst_bolt_range_change','D3_change','D5_change','sampling_pass'})];
end
A=S(1:2:end,:);B=S;ra=max(A,[],2)-min(A,[],2);rb=max(B,[],2)-min(B,[],2);
ra=max(reshape(ra,12*64,8),[],1);rb=max(reshape(rb,12*128,8),[],1);
er=zeros(1,8);nz=rb>0;er(nz)=abs(ra(nz)-rb(nz))./rb(nz);er(~nz&ra>0)=Inf;
da=max(count_range_power(A,[3 5],34000/(pi*100)),[],1);db=max(count_range_power(B,[3 5],34000/(pi*100)),[],1);
ed=zeros(1,2);nz=db>0;ed(nz)=abs(da(nz)-db(nz))./db(nz);ed(~nz&da>0)=Inf;
checks=[checks;table("fixed_point_stress","angular_64_to_128",max(er),ed(1),ed(2),...
    all(isfinite([er ed]))&&max([er ed])<=.01,'VariableNames',checks.Properties.VariableNames)];
end
