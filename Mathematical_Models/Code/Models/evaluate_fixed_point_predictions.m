function [metrics,detail]=evaluate_fixed_point_predictions(Yhat,Yref)
assert(isequal(size(Yhat),size(Yref))&&size(Yref,2)==296&&size(Yref,1)>1);
assert(all(isfinite(Yhat),'all')&&all(isfinite(Yref),'all'));
[Shat,identity]=reconstruct_fixed_point_stress(Yhat);
Sref=reconstruct_fixed_point_stress(Yref);
forceHat=Yhat(:,1:8)';forceRef=Yref(:,1:8)';
area=pi*100;exponents=[3 5];
detail=struct('force_reference',count_range_power(forceRef,exponents,34000),...
    'force_prediction',count_range_power(forceHat,exponents,34000),...
    'stress_reference',count_range_power(Sref,exponents,34000/area),...
    'stress_prediction',count_range_power(Shat,exponents,34000/area),...
    'stress_identity',identity);
metrics=table;
for family=1:2
    if family==1
        kind="mean_force";H=forceHat;R=forceRef;floorR=100;reference=34000;
        Dhat=detail.force_prediction;Dref=detail.force_reference;bolt=(1:8)';
    else
        kind="fixed_point_stress";H=Shat;R=Sref;floorR=100/area;reference=34000/area;
        Dhat=detail.stress_prediction;Dref=detail.stress_reference;bolt=identity.bolt;
    end
    rh=max(H,[],2)-min(H,[],2);rr=max(R,[],2)-min(R,[],2);
    rangeError=max(abs(rh-rr)./max(rr,floorR));
    normalizedRMSE=sqrt(mean((H-R).^2,'all'))/reference;
    for j=1:2
        [dm,selected]=max(Dhat(:,j));truth=max(Dref(:,j));
        ratio=NaN;regret=NaN;boltRegret=NaN;jaccard=NaN;inNear=false;
        trueNear=false(size(bolt));predNear=trueNear;
        if truth>0
            ratio=dm/truth;regret=1-Dref(selected,j)/truth;
            boltRegret=1-max(Dref(bolt==bolt(selected),j))/truth;
            trueNear=Dref(:,j)>=.98*truth;inNear=trueNear(selected);
            if dm>0,predNear=Dhat(:,j)>=.98*dm;end
            unionCount=sum(trueNear|predNear);
            if unionCount>0,jaccard=sum(trueNear&predNear)/unionCount;end
        end
        pass=truth>0&&rangeError<=.05&&ratio>=.90&&ratio<=1.10&&regret<=.05;
        section=NaN;angle=NaN;theta=NaN;
        if family==2
            section=identity.section(selected);angle=identity.angle_index(selected);theta=identity.theta_rad(selected);
        end
        row=table(kind,exponents(j),rangeError,normalizedRMSE,dm,truth,ratio,...
            selected,bolt(selected),section,angle,theta,regret,boltRegret,...
            sum(trueNear),sum(predNear),inNear,jaccard,pass,truth==0,...
            'VariableNames',{'functional','m','worst_range_error','normalized_RMSE',...
            'predicted_Dmax','reference_Dmax','Dmax_ratio','selected_index',...
            'selected_bolt','selected_section','selected_angle_index','selected_theta_rad',...
            'fixed_location_regret','selected_bolt_regret','reference_nearcritical_count',...
            'predicted_nearcritical_count','selected_in_reference_nearcritical','nearcritical_Jaccard',...
            'joint_pass','zero_reference_demand'});
        metrics=[metrics;row];
    end
end
detail.coefficient_RMSE_MPa=sqrt(mean((Yhat(:,9:end)-Yref(:,9:end)).^2,1));
end
