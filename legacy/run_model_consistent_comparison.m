%% Model-consistent 3D structured-Hankel completion for Maxwell sources
%
% Compared outputs:
%   1. Fully sampled band-limited reference ("Original" in figures)
%   2. Zero-filled subsampled reconstruction
%   3. Scale-normalized complex L1-CS
%   4. Standard joint 3D ALOHA
%   5. Proposed model-consistent 3D structured-Hankel completion
%
% The proposed method inserts an exact projection onto
%   J(l) = p f(l) + i (p x kappa_l) g(l)
% inside every structured-Hankel completion iteration. J1 additionally
% enforces f=0. All quantitative metrics are calculated on the full 3D
% volume rather than only on the central slice.

clear; clc; close all;
root_dir=fileparts(mfilename('fullpath'));
addpath(root_dir);

%% Configuration
cfg.output_dir=fullfile(root_dir,'results_model_consistent');
cfg.sources={'J1','J2'};
cfg.sampling_rates=[0.30 0.40 0.50];
cfg.snr_db=[Inf 10];
cfg.qualitative_rate=0.30;
cfg.checkpoint_rate=0.50;
cfg.num_trials=5;              % use 30 for final manuscript statistics
cfg.random_seed=20260730;

cfg.spatial_grid_size=101;
cfg.volume_ssim_slice_stride=5; % set to 1 for every slice in all orientations
cfg.figure.axis_limits=[-0.40 0.40];
cfg.figure.resolution=600;

cfg.preprocess.symmetrize_coefficients=true;
cfg.sampling.conjugate_paired_masks=true;

% L1-CS baseline, retained from the revised package.
cfg.l1.mode='complex_dct';      % or 'joint_group'
cfg.l1.rho=20;
cfg.l1.max_iterations=800;
cfg.l1.tolerance=1e-6;
cfg.l1.zero_energy_threshold=1e-8;
cfg.l1.noise_tolerance_scale=1.0;
cfg.l1.group_lambda_fraction=0.01;
cfg.l1.group_max_iterations=500;
cfg.l1.group_tolerance=1e-6;
cfg.l1.group_min_iterations=50;

% Standard and proposed structured-Hankel methods use the same patch, rank,
% mu, and iteration count. Thus the only algorithmic difference is the
% Maxwell-model projection.
cfg.aloha.tolerance=0;
cfg.aloha.minimum_data_weight=0.65;

cfg.statistics.enable=true;
cfg.statistics.primary_method='Proposed MC-Hankel';
cfg.statistics.comparators={'Standard 3D ALOHA','L1-CS','Subsampled'};
cfg.statistics.metrics={'PSNRdB','SSIM'};
cfg.statistics.alpha=0.05;
cfg.statistics.bootstrap_samples=10000;
cfg.statistics.bootstrap_seed=420260730;
cfg.statistics.exact_wilcoxon_max_n=50;

if ~exist(cfg.output_dir,'dir'), mkdir(cfg.output_dir); end
checkpoint_dir=fullfile(cfg.output_dir,'reconstruction_3D');
if ~exist(checkpoint_dir,'dir'), mkdir(checkpoint_dir); end

sources_all=source_registry_model_consistent(root_dir);
sources=sources_all(ismember({sources_all.id},cfg.sources));
assert(numel(sources)==2,'This package expects J1 and J2.');

all_rows={};
qualitative=struct();
diagnostics=struct();

for source_index=1:numel(sources)
    source=sources(source_index);
    fprintf('\n============================================================\n');
    fprintf('Processing %s\n',source.name);
    fprintf('============================================================\n');

    D=load(source.data_file);
    validate_maxwell_data(D,source.id);
    N=double(D.N); n=2*N+1; center=N+1;
    origin_ind=sub2ind([n n n],center,center,center);

    %% Fully sampled clean reference
    [f_full,g_full]=maxwell_fg_coefficients(D.H_inf,D);
    if source.use_f
        p=reshape(double(D.p),1,3);
        f_exact=D.J_exact*p.'/sum(p.^2);
        f_full(origin_ind)=mean(f_exact);
    else
        f_full(:)=0;
    end
    g_full(origin_ind)=0;
    if cfg.preprocess.symmetrize_coefficients
        f_full=symmetrize_fourier_volume(f_full);
        g_full=symmetrize_fourier_volume(g_full);
    end
    Jhat_gt=maxwell_current_coefficients(f_full,g_full,D);
    [gt_frame,gt_volume,spatial_axis]=reconstruct_current_from_fourier( ...
        Jhat_gt,D,cfg.spatial_grid_size);

    qualitative.(source.id)=struct();
    diagnostics.(source.id)=struct();

    for trial=1:cfg.num_trials
        mask_seed=cfg.random_seed+100000*source_index+1000*trial;
        if cfg.sampling.conjugate_paired_masks
            [masks,actual_rates]=make_nested_symmetric_masks( ...
                n,cfg.sampling_rates,mask_seed);
        else
            [masks,actual_rates]=make_nested_random_masks( ...
                n,cfg.sampling_rates,mask_seed);
        end

        for snr_index=1:numel(cfg.snr_db)
            snr_db=cfg.snr_db(snr_index);
            if isinf(snr_db)
                scenario_label='Without noise';
                noise_seed=NaN;
                H_condition=D.H_inf;
                epsilon_fraction=0;
                data_weight=1;
            else
                scenario_label=sprintf('AWGN, %g dB SNR',snr_db);
                noise_seed=cfg.random_seed+1000000*source_index+ ...
                    10000*trial+round(snr_db);
                H_condition=add_complex_awgn(D.H_inf,snr_db,noise_seed);
                epsilon_fraction=cfg.l1.noise_tolerance_scale/ ...
                    sqrt(10^(snr_db/10)+1);
                data_weight=max(cfg.aloha.minimum_data_weight, ...
                    1-epsilon_fraction);
            end

            [f_condition,g_condition]=maxwell_fg_coefficients(H_condition,D);
            if source.use_f
                f_condition(origin_ind)=f_full(origin_ind);
            elseif isinf(snr_db)
                % The clean J1 source is exactly curl-type.
                f_condition(:)=0;
            else
                % Preserve the noise-induced out-of-model component in the
                % observed data. The proposed method must remove it through
                % its explicit pure-curl projection.
                f_condition(origin_ind)=0;
            end
            g_condition(origin_ind)=0;
            if cfg.preprocess.symmetrize_coefficients
                f_condition=symmetrize_fourier_volume(f_condition);
                g_condition=symmetrize_fourier_volume(g_condition);
            end
            Jhat_condition=maxwell_current_coefficients( ...
                f_condition,g_condition,D);

            for rate_index=1:numel(cfg.sampling_rates)
                requested_rate=cfg.sampling_rates(rate_index);
                actual_rate=actual_rates(rate_index);
                mask=masks{rate_index};

                f_measured=complex(zeros(size(f_condition)));
                g_measured=complex(zeros(size(g_condition)));
                f_measured(mask)=f_condition(mask);
                g_measured(mask)=g_condition(mask);

                Jhat_measured=complex(zeros(size(Jhat_condition)));
                for component=1:3
                    full_component=Jhat_condition(:,:,:,component);
                    current=complex(zeros(n,n,n));
                    current(mask)=full_component(mask);
                    Jhat_measured(:,:,:,component)=current;
                end

                %% 1) Zero-filled subsampled reconstruction
                timer=tic;
                [frame_sub,volume_sub]=reconstruct_current_from_fourier( ...
                    Jhat_measured,D,cfg.spatial_grid_size);
                time_sub=toc(timer);
                metrics_sub=volume_metrics_3d(gt_volume,volume_sub, ...
                    cfg.volume_ssim_slice_stride);
                residual_sub=maxwell_model_residual( ...
                    Jhat_measured,D,source.use_f);

                %% 2) L1-CS
                timer=tic;
                switch lower(cfg.l1.mode)
                    case 'complex_dct'
                        fg_scale=max([norm(f_measured(mask)), ...
                            norm(g_measured(mask)),eps]);
                        [f_l1,f_l1_info]=recover_l1_if_present( ...
                            f_measured,mask,cfg.l1,epsilon_fraction,fg_scale);
                        [g_l1,g_l1_info]=recover_l1_if_present( ...
                            g_measured,mask,cfg.l1,epsilon_fraction,fg_scale);
                        if ~source.use_f
                            f_l1(:)=0;
                        end
                        Jhat_l1=maxwell_current_coefficients(f_l1,g_l1,D);
                        l1_info=struct('mode','complex_dct', ...
                            'f',f_l1_info,'g',g_l1_info);
                    case 'joint_group'
                        [Jhat_l1,l1_info]=l1cs_joint_group_fista( ...
                            Jhat_measured,mask, ...
                            cfg.l1.group_lambda_fraction, ...
                            cfg.l1.group_max_iterations, ...
                            cfg.l1.group_tolerance, ...
                            cfg.l1.group_min_iterations);
                    otherwise
                        error('Unknown cfg.l1.mode: %s',cfg.l1.mode);
                end
                if cfg.preprocess.symmetrize_coefficients
                    Jhat_l1=symmetrize_fourier_volume(Jhat_l1);
                end
                [frame_l1,volume_l1]=reconstruct_current_from_fourier( ...
                    Jhat_l1,D,cfg.spatial_grid_size);
                time_l1=toc(timer);
                metrics_l1=volume_metrics_3d(gt_volume,volume_l1, ...
                    cfg.volume_ssim_slice_stride);
                residual_l1=maxwell_model_residual(Jhat_l1,D,source.use_f);

                %% 3) Standard joint 3D ALOHA
                timer=tic;
                [Jhat_aloha,aloha_info]=aloha3d_joint_admm( ...
                    Jhat_measured,mask,source.patch_size,source.rank, ...
                    source.mu,source.iterations,cfg.aloha.tolerance,data_weight);
                if cfg.preprocess.symmetrize_coefficients
                    Jhat_aloha=symmetrize_fourier_volume(Jhat_aloha);
                end
                [frame_aloha,volume_aloha]=reconstruct_current_from_fourier( ...
                    Jhat_aloha,D,cfg.spatial_grid_size);
                time_aloha=toc(timer);
                metrics_aloha=volume_metrics_3d(gt_volume,volume_aloha, ...
                    cfg.volume_ssim_slice_stride);
                residual_aloha=maxwell_model_residual( ...
                    Jhat_aloha,D,source.use_f);

                %% 4) Proposed model-consistent Hankel completion
                timer=tic;
                [Jhat_mc,mc_info]=mc_aloha3d_maxwell( ...
                    Jhat_measured,mask,D,source.use_f,source.patch_size, ...
                    source.rank,source.mu,source.iterations, ...
                    cfg.aloha.tolerance,data_weight,source.model_relaxation);
                [frame_mc,volume_mc]=reconstruct_current_from_fourier( ...
                    Jhat_mc,D,cfg.spatial_grid_size);
                time_mc=toc(timer);
                metrics_mc=volume_metrics_3d(gt_volume,volume_mc, ...
                    cfg.volume_ssim_slice_stride);
                residual_mc=maxwell_model_residual(Jhat_mc,D,source.use_f);

                all_rows(end+1,:)=make_row(source.id,scenario_label,snr_db, ...
                    trial,requested_rate,actual_rate,'Subsampled',time_sub, ...
                    metrics_sub,residual_sub,mask_seed,noise_seed); %#ok<SAGROW>
                all_rows(end+1,:)=make_row(source.id,scenario_label,snr_db, ...
                    trial,requested_rate,actual_rate,'L1-CS',time_l1, ...
                    metrics_l1,residual_l1,mask_seed,noise_seed); %#ok<SAGROW>
                all_rows(end+1,:)=make_row(source.id,scenario_label,snr_db, ...
                    trial,requested_rate,actual_rate,'Standard 3D ALOHA', ...
                    time_aloha,metrics_aloha,residual_aloha, ...
                    mask_seed,noise_seed); %#ok<SAGROW>
                all_rows(end+1,:)=make_row(source.id,scenario_label,snr_db, ...
                    trial,requested_rate,actual_rate,'Proposed MC-Hankel', ...
                    time_mc,metrics_mc,residual_mc,mask_seed,noise_seed); %#ok<SAGROW>

                if trial==1
                    key=condition_key(snr_db,requested_rate);
                    qualitative.(source.id).(key)=cat(3,gt_frame,frame_sub, ...
                        frame_l1,frame_aloha,frame_mc);
                    diagnostics.(source.id).(key)=struct( ...
                        'l1',l1_info,'standard_aloha',aloha_info, ...
                        'model_consistent',mc_info);
                end

                if trial==1 && abs(requested_rate-cfg.checkpoint_rate)<1e-12
                    meta=struct('source_id',source.id,'source_name',source.name, ...
                        'scenario',scenario_label,'snr_db',snr_db, ...
                        'sampling_rate',actual_rate,'trial',trial, ...
                        'mask_seed',mask_seed,'noise_seed',noise_seed, ...
                        'use_f',source.use_f);
                    checkpoint_file=fullfile(checkpoint_dir,sprintf( ...
                        '%s_MC_comparison_%s_r%d.mat',source.id, ...
                        snr_tag(snr_db),round(100*requested_rate)));
                    save(checkpoint_file,'spatial_axis','gt_volume','volume_sub', ...
                        'volume_l1','volume_aloha','volume_mc','Jhat_gt', ...
                        'Jhat_measured','Jhat_l1', ...
                        'Jhat_aloha','Jhat_mc','meta','-v7.3');
                end

                fprintf(['Trial %d/%d | %s | %s | %.0f%% | ', ...
                    'PSNR3D Sub %.2f, L1 %.2f, ALOHA %.2f, Proposed %.2f | ', ...
                    'model res. %.2e -> %.2e\n'], ...
                    trial,cfg.num_trials,source.id,scenario_label,100*actual_rate, ...
                    metrics_sub.PSNR3D,metrics_l1.PSNR3D, ...
                    metrics_aloha.PSNR3D,metrics_mc.PSNR3D, ...
                    residual_aloha,residual_mc);
            end
        end
    end
end

%% Export tables, figures, statistics, and checkpoints
results=cell2table(all_rows,'VariableNames', ...
    {'Source','Scenario','SNRdB','Trial','RequestedSamplingPercent', ...
    'ActualSamplingPercent','Method','TimeSeconds','PSNRdB','SSIM', ...
    'NMSE3D','RelL2','Dice25','Dice55','ModelResidual', ...
    'MaskSeed','NoiseSeed'});
writetable(results,fullfile(cfg.output_dir,'MC3D_detailed_metrics.csv'));

summary=aggregate_model_consistent_results(results);
writetable(summary,fullfile(cfg.output_dir,'MC3D_summary_metrics.csv'));

if cfg.statistics.enable
    significance=paired_significance_analysis(results,cfg.statistics);
    writetable(significance,fullfile(cfg.output_dir, ...
        'MC3D_paired_significance.csv'));
else
    significance=table();
end

plot_model_consistent_qualitative(qualitative,sources, ...
    cfg.qualitative_rate,cfg.snr_db,spatial_axis,cfg.figure.axis_limits, ...
    fullfile(cfg.output_dir,'Fig1_MC3D_qualitative'),cfg.figure.resolution);
plot_model_consistent_metrics(summary,sources,cfg.sampling_rates,cfg.snr_db, ...
    fullfile(cfg.output_dir,'Fig2_MC3D_full_volume_metrics'), ...
    cfg.figure.resolution);
plot_model_residual_ablation(summary,sources,cfg.sampling_rates,cfg.snr_db, ...
    fullfile(cfg.output_dir,'Fig3_MC3D_model_residual'), ...
    cfg.figure.resolution);
write_model_consistent_tables(summary,sources,cfg.snr_db,cfg.sampling_rates, ...
    fullfile(cfg.output_dir,'Table1_MC3D_results.tex'));

save(fullfile(cfg.output_dir,'MC3D_complete_results.mat'), ...
    'results','summary','significance','qualitative','diagnostics', ...
    'cfg','sources','-v7.3');
write_configuration(cfg,sources,fullfile(cfg.output_dir,'configuration.txt'));

fprintf('\nCompleted. Outputs are in:\n%s\n',cfg.output_dir);
fprintf('Representative 3D checkpoints are in:\n%s\n',checkpoint_dir);

%% Local helper functions
function validate_maxwell_data(D,source_id)
required={'H_inf','L','k','x_hat','p','i1','i2','i3','N','a','J_exact'};
for q=1:numel(required)
    assert(isfield(D,required{q}),'%s is missing variable %s.', ...
        source_id,required{q});
end
end

function [value,info]=recover_l1_if_present( ...
    measured,mask,l1cfg,epsilon_fraction,fg_scale)
observed_norm=norm(measured(mask));
if observed_norm/fg_scale<l1cfg.zero_energy_threshold
    value=complex(zeros(size(measured)));
    info=struct('iterations',0,'skipped',true, ...
        'reason','Observed coefficient energy below threshold.');
else
    [value,info]=l1cs_dct3_admm(measured,mask,l1cfg.rho, ...
        l1cfg.max_iterations,epsilon_fraction,l1cfg.tolerance);
    info.skipped=false;
end
end

function row=make_row(source,scenario,snr_db,trial,requested,actual,method, ...
    time_s,metrics,model_residual,mask_seed,noise_seed)
row={source,scenario,snr_db,trial,100*requested,100*actual,method,time_s, ...
    metrics.PSNR3D,metrics.SSIM3D,metrics.NMSE3D,metrics.RelL2, ...
    metrics.Dice25,metrics.Dice55,model_residual,mask_seed,noise_seed};
end

function key=condition_key(snr_db,rate)
if isinf(snr_db), prefix='clean'; else, prefix=sprintf('snr%d',round(snr_db)); end
key=sprintf('%s_r%d',prefix,round(100*rate));
end

function tag=snr_tag(snr_db)
if isinf(snr_db), tag='clean'; else, tag=sprintf('snr%d',round(snr_db)); end
end

function write_configuration(cfg,sources,output_file)
fid=fopen(output_file,'w');
assert(fid>=0,'Could not create configuration file.');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Model-consistent 3D structured-Hankel Maxwell experiment\n');
fprintf(fid,'Trials: %d (set to 30 for final paper)\n',cfg.num_trials);
fprintf(fid,'Sampling rates: %s\n',mat2str(cfg.sampling_rates));
fprintf(fid,'SNRs: clean and 10 dB AWGN\n');
fprintf(fid,'Spatial grid: %d^3\n',cfg.spatial_grid_size);
fprintf(fid,'Tri-planar SSIM slice stride: %d\n',cfg.volume_ssim_slice_stride);
fprintf(fid,'L1 mode: %s\n',cfg.l1.mode);
for k=1:numel(sources)
    fprintf(fid,['%s: use_f=%d, patch=%d, rank=%d, mu=%g, ', ...
        'iterations=%d, model relaxation=%g\n'], ...
        sources(k).id,sources(k).use_f,sources(k).patch_size, ...
        sources(k).rank,sources(k).mu,sources(k).iterations, ...
        sources(k).model_relaxation);
end
end
