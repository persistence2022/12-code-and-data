function result=run_enhanced_example(action,output_directory)
if nargin<1,action='status';end
root=fileparts(mfilename('fullpath'));
oldpath=path;cleanup=onCleanup(@()path(oldpath));addpath(fullfile(root,'Code'));
maxNumCompThreads(1);
assert(ismember(string(action),["status","core","prediction"]),'Unknown action.');
verify_files(root,fullfile(root,'Resources','implementation_manifest.json'));
dataManifest=fullfile(root,'Resources','input_manifest.json');
available=isfile(dataManifest);
if available
    verify_files(root,dataManifest);
    im=jsondecode(fileread(dataManifest));assert(any(strcmp({im.files.path},'Data/Derived/model_inputs.json')),'The numerical input file must be bound.');
    cfg=jsondecode(fileread(fullfile(root,'Data','Derived','model_inputs.json')));
    cfg.local.Y0=reshape(cfg.local.Y0,1,[]);
    validate_inputs(cfg);
end
if strcmp(action,'status')
    state='NOT_READY';if available,state='READY';end
    result=struct('status',state,'input_available',available,'MATLAB',version,...
        'actions',{{'status','core','prediction'}},'required_toolbox','Signal Processing Toolbox');
    if nargin>=2
        assert(~isfolder(output_directory),'Choose a new output directory.');mkdir(output_directory);
        write_result_json(fullfile(output_directory,'status.json'),result);
    end
    disp(jsonencode(result));return
end
assert(nargin>=2&&ischar(output_directory),'Supply a new output directory.');
assert(~isfolder(output_directory),'Choose a new output directory.');
if strcmp(action,'core')
    check_prediction_algorithms(output_directory);
    result=jsondecode(fileread(fullfile(output_directory,'test_receipt.json')));return
end
assert(available,'The complete scientific input set is not available.');
result=run_prediction_analysis(cfg,output_directory);
if isfield(cfg,'sampling_reference')
    comparison=compare_reference_paths(cfg.sampling_reference.Y,cfg.path.Y);
    writetable(comparison,fullfile(output_directory,'independent_path_sampling.csv'));
end
end
function verify_files(root,file)
assert(isfile(file),'Missing input or implementation manifest.');m=jsondecode(fileread(file));
assert(isfield(m,'files')&&~isempty(m.files),'Empty manifest.');
for k=1:numel(m.files)
    rel=m.files(k).path;assert(~contains(rel,'..')&&~startsWith(rel,'/')&&~contains(rel,':'),'Invalid relative input path.');
    p=fullfile(root,strrep(rel,'/',filesep));assert(isfile(p),'Missing required file.');
    assert(strcmp(file_sha256(p),m.files(k).sha256),'Required file identity changed.');
end
end
function validate_inputs(cfg)
assert(strcmp(cfg.dataset_role,'enhanced_connection_prescribed_path'));
assert(isequal(size(cfg.training.Q),[27 3])&&isequal(size(cfg.training.Y),[27 296]));
assert(size(unique(cfg.training.Q,'rows'),1)==27,'Duplicate calibration inputs.');
assert(isequal(unique(cfg.training.Q(:,1)),[0;50000;100000]));
assert(max(abs(unique(cfg.training.Q(:,2))-[-48000;0;48000]))<1e-7);
assert(max(abs(unique(cfg.training.Q(:,3))-[-48000;0;48000]))<1e-7);
assert(isequal(size(cfg.excluded_repeats.Q),[3 3])&&isequal(size(cfg.excluded_repeats.Y),[3 296]));
assert(isequal(size(cfg.local.T),[296 3]));cfg.local.Y0=reshape(cfg.local.Y0,1,[]);
assert(isequal(size(cfg.local.Y0),[1 296]));
assert(ismember(size(cfg.path.Q,1),[65 129 257])&&size(cfg.path.Q,2)==3);
assert(isequal(size(cfg.path.Y),[size(cfg.path.Q,1) 296]));
if isfield(cfg,'sampling_reference')
    n=size(cfg.path.Q,1);r=(n+1)/2;
    assert(ismember(n,[129 257])&&isequal(size(cfg.sampling_reference.Q),[r 3])&&isequal(size(cfg.sampling_reference.Y),[r 296]));
    assert(all(isfinite(cfg.sampling_reference.Y),'all')&&all(isfinite(cfg.sampling_reference.Q),'all'));
    assert(max(abs(cfg.sampling_reference.Q-cfg.path.Q(1:2:end,:)),[],'all')<1e-7);
end
if isfield(cfg,'earlier_reference')
    assert(size(cfg.path.Q,1)==257&&isequal(size(cfg.earlier_reference.Q),[65 3])&&isequal(size(cfg.earlier_reference.Y),[65 296]));
    assert(all(isfinite(cfg.earlier_reference.Q),'all')&&all(isfinite(cfg.earlier_reference.Y),'all'));
    assert(max(abs(cfg.earlier_reference.Q-cfg.path.Q(1:4:end,:)),[],'all')<1e-7);
end
t=linspace(0,2*pi,size(cfg.path.Q,1))';
expectedPath=[1000*(50+25*sin(t+.61)+7*sin(3*t+.20)),1e6*(10*cos(t-.40)+3*sin(2*t+.70))/350,1e6*(8*sin(2*t+.90)+4*cos(3*t-.20))/350];
assert(max(abs(cfg.path.Q-expectedPath),[],'all')<1e-7,'Unexpected prescribed path.');
assert(isequal(size(cfg.section_identity),[96 5]));
expected=zeros(96,5);for b=1:8,for j=1:12,k=(b-1)*12+j;
    expected(k,:)=[b,j,350*cos((b-1)*pi/4),350*sin((b-1)*pi/4),-45+(j-.5)*7.5];
end,end
assert(max(abs(cfg.section_identity-expected),[],'all')<1e-8,'Physical section identity changed.');
allValues=[cfg.training.Q(:);cfg.training.Y(:);cfg.excluded_repeats.Q(:);cfg.excluded_repeats.Y(:);cfg.local.T(:);cfg.local.Y0(:);cfg.path.Q(:);cfg.path.Y(:)];
assert(all(isfinite(allValues)),'Nonfinite scientific input.');
assert(cfg.reference_radius_mm==350&&cfg.bolt_radius_mm==10&&cfg.preload_N==34000&&cfg.material_angles==128);
end
