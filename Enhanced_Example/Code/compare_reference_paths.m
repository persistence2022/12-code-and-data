function checks=compare_reference_paths(coarse,fine)
assert(size(coarse,2)==296&&size(fine,2)==296);
assert(ismember([size(coarse,1) size(fine,1)],[65 129;129 257],'rows'));
comparison=string(sprintf('independently_solved_%d_to_%d_intervals',size(coarse,1)-1,size(fine,1)-1));
assert(all(isfinite(coarse),'all')&&all(isfinite(fine),'all'));
checks=table;
for kind=1:2
    if kind==1
        A=coarse(:,1:8)';B=fine(:,1:8)';name="mean_force";scale=34000;floorR=100;np=1;
    else
        A=reconstruct_fixed_point_stress(coarse);B=reconstruct_fixed_point_stress(fine);
        name="fixed_point_stress";scale=34000/(pi*100);floorR=0;np=1536;
    end
    ra=max(A,[],2)-min(A,[],2);rb=max(B,[],2)-min(B,[],2);
    ra=max(reshape(ra,np,8),[],1);rb=max(reshape(rb,np,8),[],1);
    delta=abs(ra-rb);den=max(rb,floorR);er=zeros(size(delta));nz=den>0;
    er(nz)=delta(nz)./den(nz);er(~nz&delta>0)=Inf;
    da=max(count_range_power(A,[3 5],scale),[],1);db=max(count_range_power(B,[3 5],scale),[],1);
    ed=zeros(1,2);nz=db>0;ed(nz)=abs(da(nz)-db(nz))./db(nz);ed(~nz&da>0)=Inf;
    checks=[checks;table(name,comparison,max(er),ed(1),ed(2),...
        all(isfinite([er ed]))&&max([er ed])<=.01,...
        'VariableNames',{'functional','comparison','worst_bolt_range_change','D3_change','D5_change','sampling_pass'})];
end
end
