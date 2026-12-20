function [metrics,detail]=evaluate_force_predictions(Yhat,Yref)
assert(isequal(size(Yhat),size(Yref))&&size(Yref,2)==8&&size(Yref,1)>1);
assert(all(isfinite(Yhat),'all')&&all(isfinite(Yref),'all'));
H=Yhat';R=Yref';Dhat=count_range_power(H,[3 5],34000);Dref=count_range_power(R,[3 5],34000);
rh=max(H,[],2)-min(H,[],2);rr=max(R,[],2)-min(R,[],2);
rangeError=max(abs(rh-rr)./max(rr,100));normalizedRMSE=sqrt(mean((H-R).^2,'all'))/34000;
metrics=table;exponents=[3 5];
for j=1:2
    [dm,selected]=max(Dhat(:,j));truth=max(Dref(:,j));ratio=NaN;regret=NaN;jaccard=NaN;
    trueNear=false(8,1);predNear=trueNear;inNear=false;
    if truth>0
        ratio=dm/truth;regret=1-Dref(selected,j)/truth;
        trueNear=Dref(:,j)>=.98*truth;inNear=trueNear(selected);
        if dm>0,predNear=Dhat(:,j)>=.98*dm;end
        unionCount=sum(trueNear|predNear);if unionCount>0,jaccard=sum(trueNear&predNear)/unionCount;end
    end
    pass=truth>0&&rangeError<=.05&&ratio>=.90&&ratio<=1.10&&regret<=.05;
    row=table("mean_force",exponents(j),rangeError,normalizedRMSE,dm,truth,ratio,...
        selected,selected,NaN,NaN,NaN,regret,regret,sum(trueNear),sum(predNear),inNear,jaccard,pass,truth==0,...
        'VariableNames',{'functional','m','worst_range_error','normalized_RMSE',...
        'predicted_Dmax','reference_Dmax','Dmax_ratio','selected_index','selected_bolt',...
        'selected_section','selected_angle_index','selected_theta_rad','fixed_location_regret',...
        'selected_bolt_regret','reference_nearcritical_count','predicted_nearcritical_count',...
        'selected_in_reference_nearcritical','nearcritical_Jaccard','joint_pass','zero_reference_demand'});
    metrics=[metrics;row];
end
detail=struct('force_reference',Dref,'force_prediction',Dhat);
end
