function work=run_mc_hankel(mode)
%RUN_MC_HANKEL Reconstruct sparse Maxwell currents with a known polarization.
%   run_mc_hankel('smoke')      Six test cases, independent cache (default)
%   run_mc_hankel('benchmark')  All 720 acquisitions, seven methods
%   run_mc_hankel('controls')   All 390 additional control cases
%   run_mc_hankel('all')        Benchmark followed by controls
%   The return value is the output directory. Reissue a command to resume.
if nargin<1, mode='smoke'; end
mode=validatestring(mode,{'smoke','benchmark','controls','all'});
root=fileparts(mfilename('fullpath'));
old=rng; cleanup=onCleanup(@() rng(old)); %#ok<NASGU>
if strcmp(mode,'all')
    run_mc_hankel('benchmark');
    run_mc_hankel('controls');
    work=fullfile(root,'results');
    return
end
jobs=plan_jobs(mode);
work=fullfile(root,'results',mode);
cache=fullfile(work,'checkpoints_v2');
ensure_folder(work); ensure_folder(cache);
ensure_folder(fullfile(work,'spectra'));
T=cell(size(jobs,1),1); H=T;
sources=source_registry_model_consistent(root);
last=0; started=tic; done=0;
fprintf('MC-Hankel / %s / %d acquisition cases\n',mode,numel(T));
for i=1:numel(T)
    j=jobs{i,1}; t=jobs{i,2}; snr=jobs{i,3}; r=jobs{i,4}; variant=jobs{i,5};
    key=sprintf('J%d_t%02d_s%g_r%d_%s',j,t,snr,r,variant);
    target=fullfile(cache,[key '.mat']);
    if exist(target,'file')
        a=load(target,'block'); block=a.block;
        assert(strcmp(block.key,key),'Checkpoint key mismatch in %s',target);
    else
        if last~=j
            base=prepare_source(sources(min(j,2)),j); last=j;
        end
        fprintf('[%d/%d] %s ... ',i,numel(T),key); step=tic;
        block=run_case(base,j,t,snr,r,variant);
        block.key=key;
        % Write the compact spectra first, then commit the checkpoint.
        if ~isempty(block.snapshot)
            snapshot=block.snapshot; %#ok<NASGU>
            dest=fullfile(cache,[key '_spectra.mat']);
            tmp=[dest '.part.mat']; save(tmp,'snapshot','-v7');
            movefile(tmp,dest,'f'); block.snapshot=[];
        end
        tmp=[target '.part.mat']; save(tmp,'block','-v7'); movefile(tmp,target,'f');
        done=done+1;
        fprintf('%.1f s, elapsed %.1f min\n',toc(step),toc(started)/60);
    end
    if t==1 && strcmp(variant,'benchmark')
        fn=[key '_spectra.mat'];
        copyfile(fullfile(cache,fn),fullfile(work,'spectra',fn),'f');
    end
    T{i}=block.trials; H{i}=block.history;
end
trials=vertcat(T{:});
if strcmp(mode,'benchmark')
    % Keep the same 14 columns as the reference study. Store timing separately.
    writetable(trials(:,1:14),fullfile(work,'trials.csv'));
    writetable(trials(ismember(trials.SNR,[5 20]),:),fullfile(work,'diagnostics.csv'));
else
    writetable(trials,fullfile(work,'trials.csv'));
end
hasHistory=~cellfun(@isempty,H);
if any(hasHistory)
    histories=vertcat(H{hasHistory});
    writetable(histories,fullfile(work,'histories.csv'));
end
fprintf('Completed %d new cases, loaded %d saved cases. Checking results ...\n', ...
    done,numel(T)-done);
report_results(trials,work,mode);
fid=fopen(fullfile(work,'run_info.txt'),'w');
assert(fid~=-1,'Could not create run_info.txt');
fprintf(fid,'MC-HANKEL v2.0\nMode %s\nMATLAB %s\nPlatform %s\nCases %d\nMethod rows %d\n', ...
    mode,version,computer,numel(T),height(trials));
fprintf(fid,'Rank J1 22, mixed 30, independent scalars 12. Patch 3, mu 10, iterations 30.\n');
fprintf(fid,'Timing columns are wall seconds and exclude scores. Spectra are unpadded 21^3 by 3.\n');
fclose(fid);
fprintf('Output directory: %s\n',work);
if strcmp(mode,'smoke')
    fprintf('Smoke checks passed. To inspect the example, run view_trial(''J2'',10,40,''smoke'').\n');
end
end

function jobs=plan_jobs(mode)
% Each job is {source, trial, SNR, percentage, variant}.
if strcmp(mode,'smoke')
    jobs={2,1,10,40,'benchmark'; 1,1,5,30,'benchmark'; 2,1,20,50,'benchmark'; ...
          2,1,10,40,'matched'; 2,1,10,40,'variable'; 4,1,10,40,'phantom'};
    return
end
jobs=cell(0,5);
if strcmp(mode,'benchmark')
    for j=1:2
        for t=1:30
            for s=[Inf 20 10 5]
                for r=[30 40 50]
                    jobs(end+1,:)={j,t,s,r,'benchmark'}; %#ok<AGROW>
                end
            end
        end
    end
    assert(size(jobs,1)==720);
elseif strcmp(mode,'controls')
    for j=1:4
        for t=1:30
            if j<=2
                for s=[Inf 10]
                    jobs(end+1,:)={j,t,s,40,'matched'}; %#ok<AGROW>
                    if j==2
                        for r=[30 50]
                            jobs(end+1,:)={j,t,s,r,'dc'}; %#ok<AGROW>
                        end
                    end
                end
                if j==2
                    for v={'rotation','extra_current','variable'}
                        jobs(end+1,:)={j,t,10,40,v{1}}; %#ok<AGROW>
                    end
                end
            else
                jobs(end+1,:)={j,t,10,40,'phantom'}; %#ok<AGROW>
            end
        end
    end
    assert(size(jobs,1)==390);
end
end

function ensure_folder(p)
if ~exist(p,'dir'), mkdir(p); end
end
