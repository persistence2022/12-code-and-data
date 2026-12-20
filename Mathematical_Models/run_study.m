function result=run_study(action,output)
if nargin<1,action="status";end
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'Code','Models'),fullfile(root,'Code','Analysis'));
assert(~verLessThan('matlab','24.2'),'MATLAB R2024b or later is required.');maxNumCompThreads(1);
cfg=jsondecode(fileread(fullfile(root,'Resources','input_manifest.json')));
for k=1:numel(cfg.files)
    f=cfg.files(k);assert(strcmp(file_digest(fullfile(root,f.path)),f.sha256),'Input identity differs: %s',f.path);
end
implementation=jsondecode(fileread(fullfile(root,'Resources','algorithm_manifest.json')));
for k=1:numel(implementation.files)
    f=implementation.files(k);assert(strcmp(file_digest(fullfile(root,f.path)),f.sha256),'Algorithm identity differs: %s',f.path);
end
if string(action)=="status"
    result=struct('status','PASS','MATLAB',version,'scientific_inputs',numel(cfg.files),'algorithm_files',numel(implementation.files));disp(result);return
end
assert(license('test','Signal_Toolbox'),'Signal Processing Toolbox is required for rainflow counting.');
if nargin<2,output=fullfile(root,'Outputs',char(action));end
assert(~isfolder(output),'Use a new output directory.');mkdir(output);
switch string(action)
    case "core"
        verify_theoretical_relations(output);result=verify_force_prediction_error(output);
    case "family"
        c=ring_parameters;result=analyze_ring_family(c,output);
    case "design"
        result=analyze_probe_design(root,output);
    case "prediction"
        result=recompute_default_predictions(root,output);
    case "stress"
        result=recompute_fixed_stress(root,output);
    case "noise"
        result=recompute_probe_noise(root,output);
    case "noise_mixed"
        result=recompute_probe_noise(root,output,"mixed");
    case "noise_check"
        result=recompute_probe_noise(root,output,"equal",true);
    case "noise_summary"
        result=analyze_noise_results(root,output);
    case "prediction_controls"
        result=recompute_prediction_controls(root,output);
    otherwise
        error('Choose status, core, family, design, prediction, prediction_controls, stress, noise, noise_mixed, noise_check, or noise_summary.');
end
result.MATLAB=version;result.action=char(action);write_scientific_json(fullfile(output,'calculation_summary.json'),result);disp(result);
end
function h=file_digest(path)
fid=fopen(path,'rb');assert(fid>=0,'Missing scientific input: %s',path);guard=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break,end;md.update(b);end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
