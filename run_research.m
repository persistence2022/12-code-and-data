function result = run_research(module, action, output_directory)
if nargin<1,module="mathematical";end
if nargin<2,action="status";end
root=fileparts(mfilename('fullpath'));
oldRng=rng;
oldThreads=maxNumCompThreads;
restoreRng=onCleanup(@()rng(oldRng));
restoreThreads=onCleanup(@()maxNumCompThreads(oldThreads));
maxNumCompThreads(1);
if nargin<3
    output_directory=tempname;
    if ~strcmp(string(action),"status") || strcmp(string(module),"mechanical")
        fprintf('Output directory %s\n',output_directory);
    end
elseif isstring(output_directory)&&isscalar(output_directory)
    output_directory=char(output_directory);
end
oldpath=path;
restore=onCleanup(@()path(oldpath));
switch string(module)
    case "mathematical"
        addpath(fullfile(root,'Mathematical_Models'));
        if strcmp(string(action),"paired")
            run_study('status');
            addpath(fullfile(root,'Paired_Design'));
            output=fresh_output(output_directory,'paired_precision.csv');
            result=paired_design_precision([],output);
        else
            result=run_study(action,output_directory);
        end
    case "mechanical"
        addpath(fullfile(root,'Mechanical_Models'));
        result=run_mechanical_study(action,output_directory);
    case "enhanced"
        if strcmp(string(action),"decomposition")
            addpath(fullfile(root,'Enhanced_Example'),fullfile(root,'Peak_Decomposition'));
            run_enhanced_example('status');
            output=fresh_output(output_directory,'peak_factors.csv');
            result=decompose_peak_demand([],output);
        elseif strcmp(string(action),"fields")
            addpath(fullfile(root,'Enhanced_Example','Physical_Fields'));
            result=run_field_diagnostics('all',output_directory);
        else
            addpath(fullfile(root,'Enhanced_Example'));
            if nargin<3 && strcmp(string(action),"status")
                result=run_enhanced_example(action);
            else
                result=run_enhanced_example(action,output_directory);
            end
        end
    otherwise
        error('Select the mathematical, mechanical or enhanced module.');
end
end

function file=fresh_output(folder,name)
assert(~isfolder(folder)&&~isfile(folder),'Select a new output directory.');
[ok,message]=mkdir(folder);
assert(ok,'%s',message);
file=fullfile(folder,name);
end
