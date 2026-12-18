
%% START_HERE
% Main entry point for the public MC-HANKEL repository.
% Validates the installation and runs the model-consistent experiment.
clear; clc; close all;
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir), root_dir = pwd; end
addpath(root_dir);

validate_installation;
run(fullfile(root_dir,'START_HERE_MODEL_CONSISTENT.m'));
