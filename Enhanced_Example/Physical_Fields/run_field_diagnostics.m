function result = run_field_diagnostics(action, output_directory)
if nargin < 1 || isempty(action), action = 'all'; end
root = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(output_directory)
    output_directory = fullfile(tempdir, ['flange_fields_' char(java.util.UUID.randomUUID)]);
end
assert(any(strcmp(action, {'status','all'})), 'Unknown field-diagnostics action.');
manifest = jsondecode(fileread(fullfile(root,'input_manifest.json')));
for k = 1:numel(manifest.files)
    item = manifest.files(k);
    path = fullfile(root, strrep(item.path,'/',filesep));
    assert(isfile(path) && strcmp(file_hash(path),item.sha256), 'Input identity mismatch: %s', item.path);
end
definitions = jsondecode(fileread(fullfile(root,'field_definitions.json')));
if isfolder(output_directory)
    entries = dir(output_directory);
    assert(all(ismember({entries.name},{'.','..'})), 'Output directory must be empty.');
else
    mkdir(output_directory);
end
result = struct('action',action,'available_path_endpoint_counts',definitions.available_path_endpoint_counts,'primary_path_endpoints',definitions.primary_path_endpoints,'verified_input_files',numel(manifest.files));
if strcmp(action,'status')
    save_json(fullfile(output_directory,'field_coverage.json'),result);
    return
end
geometry = readtable(fullfile(root,'Raw','contact_geometry.csv'));
beam = readtable(fullfile(root,'Raw','beam_coordinates.csv'));
local = load(fullfile(root,'Raw','local_contact_fields.mat'));
w = geometry.weight_mm2;
assert(numel(w)==15640 && all(w>0));
assert(height(beam)==96 && isequal(beam.bolt,repelem((1:8)',12)));
assert(isequal(reshape(beam.z_mid_mm,12,8),repmat((-41.25:7.5:41.25)',1,8)));
local_metrics = contact_metrics(local, local.CPRESS_MPa(1,:), local.COPEN_mm(1,:), w, definitions.pressure_threshold_MPa);
writetable(local_metrics,fullfile(output_directory,'local_contact_metrics.csv'));
quality_rows = cell(0,8);
labels = [{'training'}, arrayfun(@(n)sprintf('path_%d',n), definitions.available_path_endpoint_counts(:)', 'UniformOutput',false)];
for k = 1:numel(labels)
    label = labels{k};
    f = readtable(fullfile(root,'Raw',[label '_endpoint_diagnostics.csv']));
    energy = readtable(fullfile(root,'Raw',[label '_energies.csv']));
    residual = energy.ETOTAL-(energy.ALLIE+energy.ALLFD+energy.ALLCCE+energy.ALLCCSD-energy.ALLWK-energy.ALLCCDW);
    ae = abs(energy.ALLAE)./abs(energy.ALLSE);
    ae = ae(isfinite(ae));
    balance = sqrt(f.balance_x_N.^2+f.balance_y_N.^2+f.balance_z_N.^2);
    quality_rows(end+1,:) = {string(label),height(f),max(f.max_solid_mises_MPa),max(f.max_interior_solid_mises_MPa),max(f.max_beam_section_mises_MPa),max(f.volume_above345_fraction),max(ae),max(abs(residual)./max(abs(energy.ALLIE),1))};
    if strcmp(label,'training'), continue; end
    x = load(fullfile(root,'Raw',[label '_fields.mat']));
    n = size(x.SF1_N,1);
    assert(n==height(f) && size(x.SF1_N,2)==96);
    average = squeeze(mean(reshape(x.SF1_N,n,12,8),2));
    assert(max(abs(average-x.mean_bolt_force_N),[],'all')<1e-8);
    assert(max(abs(x.q_N_Nmm_Nmm-[f.N_N f.Mx_Nmm f.My_Nmm]),[],'all')<1e-7);
    metrics = contact_metrics(x,local.CPRESS_MPa(1,:),local.COPEN_mm(1,:),w,definitions.pressure_threshold_MPa);
    writetable(metrics,fullfile(output_directory,[label '_contact_metrics.csv']));
    [closure, fibers] = cycle_metrics(x,definitions);
    writetable(closure,fullfile(output_directory,[label '_cycle_closure.csv']));
    writetable(fibers,fullfile(output_directory,[label '_fixed_point_closure.csv']));
    active_first = x.CPRESS_MPa(1,:)>definitions.pressure_threshold_MPa;
    active_last = x.CPRESS_MPa(end,:)>definitions.pressure_threshold_MPa;
    return_record = struct('input_return_difference_N_Nmm_Nmm',x.q_N_Nmm_Nmm(end,:)-x.q_N_Nmm_Nmm(1,:),'maximum_global_force_balance_N',max(balance),'changed_pressure_support_area_fraction',double(xor(active_first,active_last))*w/sum(w),'pressure_support_Jaccard',double(active_first & active_last)*w/(double(active_first | active_last)*w),'pressure_weighted_relative_L2',sqrt(((x.CPRESS_MPa(end,:)-x.CPRESS_MPa(1,:)).^2)*w/((x.CPRESS_MPa(1,:).^2)*w)),'maximum_pressure_return_difference_MPa',max(abs(x.CPRESS_MPa(end,:)-x.CPRESS_MPa(1,:))),'maximum_gap_return_difference_mm',max(abs(x.COPEN_mm(end,:)-x.COPEN_mm(1,:))),'assembled_vertical_contact_force_return_difference_N',f.upper_contact_force_z_N(end)-f.upper_contact_force_z_N(1));
    save_json(fullfile(output_directory,[label '_return_state.json']),return_record);
end
quality = cell2table(quality_rows,'VariableNames',{'dataset','endpoint_count','maximum_solid_stress_MPa','maximum_interior_solid_stress_MPa','maximum_native_beam_stress_MPa','maximum_volume_above_reference_fraction','maximum_artificial_to_strain_energy','maximum_energy_identity_relative'});
writetable(quality,fullfile(output_directory,'field_quality.csv'));
result.computed_datasets = labels;
result.pressure_threshold_MPa = definitions.pressure_threshold_MPa;
result.material_angle_count = definitions.material_angle_count;
save_json(fullfile(output_directory,'field_coverage.json'),result);
end

function t = contact_metrics(x,p0,g0,w,threshold)
assert(size(x.CPRESS_MPa,2)==numel(w) && isequal(size(x.CPRESS_MPa),size(x.COPEN_mm)));
assert(all(isfinite(x.CPRESS_MPa),'all') && all(isfinite(x.COPEN_mm),'all'));
active = x.CPRESS_MPa>threshold;
base = p0>threshold;
area = sum(w);
state_index = (1:size(active,1))';
positive_pressure_area_fraction = double(active)*w/area;
changed_pressure_support_area_fraction = double(xor(active,base))*w/area;
pressure_support_Jaccard_with_lock = (double(active & base)*w)./(double(active | base)*w);
pressure_weighted_relative_L2_from_lock = sqrt(((x.CPRESS_MPa-p0).^2)*w/((p0.^2)*w));
gap_weighted_RMS_difference_from_lock_mm = sqrt(((x.COPEN_mm-g0).^2)*w/area);
minimum_COPEN_mm = min(x.COPEN_mm,[],2);
maximum_COPEN_mm = max(x.COPEN_mm,[],2);
maximum_CPRESS_MPa = max(x.CPRESS_MPa,[],2);
t = table(state_index,positive_pressure_area_fraction,changed_pressure_support_area_fraction,pressure_support_Jaccard_with_lock,pressure_weighted_relative_L2_from_lock,gap_weighted_RMS_difference_from_lock_mm,minimum_COPEN_mm,maximum_COPEN_mm,maximum_CPRESS_MPa);
end

function [t,points] = cycle_metrics(x,d)
theta = 2*pi*(0:d.material_angle_count-1)/d.material_angle_count;
rows = zeros(8,10);
point_rows = zeros(96*numel(theta),8);
offset = 0;
for bolt=1:8
    cols=(bolt-1)*12+(1:12);
    maximum_range=0;
    maximum_return=0;
    for section=1:12
        column=cols(section);
        stress=x.SF1_N(:,column)/d.section_area_mm2+x.SM1_Nmm(:,column)*sin(theta)/d.section_modulus_mm3-x.SM2_Nmm(:,column)*cos(theta)/d.section_modulus_mm3;
        range=max(stress,[],1)-min(stress,[],1);
        return_difference=stress(end,:)-stress(1,:);
        maximum_range=max(maximum_range,max(range));
        maximum_return=max(maximum_return,max(abs(return_difference)));
        index=offset+(1:numel(theta));
        point_rows(index,:)=[repmat([bolt section],numel(theta),1),theta',stress(1,:)',stress(end,:)',return_difference',range',repmat(-41.25+7.5*(section-1),numel(theta),1)];
        offset=offset+numel(theta);
    end
    f=x.mean_bolt_force_N(:,bolt);
    range=max(f)-min(f);
    return_difference=f(end)-f(1);
    rows(bolt,:)=[bolt,f(1),f(end),return_difference,range,abs(return_difference)/range,maximum_range,maximum_return,maximum_return/maximum_range,d.material_angle_count];
end
t=array2table(rows,'VariableNames',{'bolt','first_mean_force_N','last_mean_force_N','signed_mean_force_closure_N','mean_force_range_N','absolute_force_closure_over_range','maximum_fixed_point_stress_range_MPa','maximum_absolute_stress_closure_MPa','maximum_closure_over_maximum_range','material_angle_count'});
points=array2table(point_rows,'VariableNames',{'bolt','section_order','angle_rad','first_MPa','last_MPa','signed_closure_MPa','range_MPa','z_initial_mm'});
end

function output = file_hash(path)
digest = java.security.MessageDigest.getInstance('SHA-256');
f = fopen(path,'rb');
assert(f>=0,'Cannot open input.');
cleanup = onCleanup(@() fclose(f));
while ~feof(f)
    b=fread(f,1048576,'*uint8');
    digest.update(b);
end
output=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end

function save_json(path,value)
f=fopen(path,'w','n','UTF-8');
assert(f>=0,'Cannot write output.');
cleanup=onCleanup(@() fclose(f));
fwrite(f,jsonencode(value,PrettyPrint=true),'char');
end
