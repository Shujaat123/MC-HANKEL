%% START HERE: model-consistent 3D structured-Hankel completion
clear; clc; close all;
root_dir=fileparts(mfilename('fullpath'));
addpath(root_dir);

validate_model_projection;
run_model_consistent_comparison;

% Render the four representative 50% full-volume checkpoints.
checkpoint_dir=fullfile(root_dir,'results_model_consistent','reconstruction_3D');
cases={ ...
    'J1_MC_comparison_clean_r50.mat', ...
    'J1_MC_comparison_snr10_r50.mat', ...
    'J2_MC_comparison_clean_r50.mat', ...
    'J2_MC_comparison_snr10_r50.mat'};
for k=1:numel(cases)
    input_file=fullfile(checkpoint_dir,cases{k});
    if exist(input_file,'file')
        [~,name]=fileparts(input_file);
        render_model_consistent_3D(input_file, ...
            fullfile(root_dir,'results_model_consistent',['Fig3D_' name]));
    end
end

fprintf('\nAll requested comparisons and manuscript outputs were generated.\n');
