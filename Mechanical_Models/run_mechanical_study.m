function result=run_mechanical_study(action,output_directory)
if nargin<1,action="status";end
root=fileparts(mfilename('fullpath'));previous_path=path;path_cleanup=onCleanup(@()path(previous_path));addpath(fullfile(root,'Code'));
if nargin<2,output_directory=fullfile(root,'Derived',char(datetime('now','Format','yyyyMMdd_HHmmss')));end
action=string(action);assert(any(action==["status","local","beam_sampling","stretch","diagnostics","native_stress","formulation","enhanced_reference","prestress_geometry","all"]));
assert(~verLessThan('matlab','24.2'),'MATLAB R2024b or later is required.');
assert(~isfolder(output_directory),'Select a new output directory.');
mechanical_verify_inputs(root);mkdir(output_directory);
cfg=jsondecode(fileread(fullfile(root,'Protocol','mechanical_inputs.json')));
result=struct('action',action,'MATLAB',version,'finite_element_solves',0);
if action=="status"
 result.input_files_verified=true;result.output_directory=string(output_directory);
 save(fullfile(output_directory,'calculation_parameters.mat'),'cfg','result');disp(result);return
end
if action=="local"||action=="all",result.local=mechanical_local_analysis(root,output_directory,cfg);end
if action=="beam_sampling"||action=="all"
 assert(license('test','Signal_Toolbox'),'Signal Processing Toolbox is required for rainflow.');
 result.beam_sampling=mechanical_beam_sampling(root,output_directory,cfg);
end
if action=="stretch"||action=="all",result.stretch=mechanical_log_stretch(root,output_directory,cfg);end
if action=="diagnostics"||action=="all",result.diagnostics=mechanical_diagnostics(root,output_directory,cfg);end
if action=="native_stress"||action=="all",result.native_stress=mechanical_native_stress(root,output_directory,cfg);end
if action=="formulation"||action=="all",result.formulation=mechanical_formulation_controls(root,output_directory);end
if action=="enhanced_reference"||action=="all",result.enhanced_reference=mechanical_enhanced_reference(root,output_directory);end
if action=="prestress_geometry"||action=="all",result.prestress_geometry=mechanical_prestress_geometry(root,output_directory);end
save(fullfile(output_directory,'calculation_parameters.mat'),'cfg','result');disp(result);
end
