function [volumes,s]=view_trial(source,snr,rate,study)
%VIEW_TRIAL Display trial 1 or return its magnitude volumes and spectra.
%   view_trial('J2',10,40,'smoke')     After the six-case smoke test
%   view_trial('J1',Inf,30)            After the full benchmark
%   view_trial('J2',10,50,'reference') After unpacking the results asset
if nargin<4, study='benchmark'; end
study=validatestring(study,{'benchmark','reference','smoke'});
source=validatestring(source,{'J1','J2'});
assert(isscalar(snr) && ismember(snr,[Inf 20 10 5]),'SNR must be Inf, 20, 10 or 5.');
assert(isscalar(rate) && ismember(rate,[30 40 50]),'Rate must be 30, 40 or 50.');
root=fileparts(mfilename('fullpath'));
fn=sprintf('%s_t01_s%g_r%d_benchmark_spectra.mat',source,snr,rate);
if strcmp(study,'reference')
    file=fullfile(root,'published','spectra',fn);
else
    file=fullfile(root,'results',study,'spectra',fn);
end
assert(isfile(file),'Missing %s. Check the study selection and the README.',file);
a=load(file,'snapshot'); s=a.snapshot;
methods={'truth','sub','L1','ALOHA','scalar_independent','final_only','initial_final','MC'};
labels={'Reference','Zero-filled','DCT L1','Joint ALOHA','Scalar','Final only','Input + final','MC-Hankel'};
volumes=struct();
for k=1:numel(methods)
    [~,v]=reconstruct_current_from_fourier(s.(methods{k}),s,101);
    volumes.(methods{k})=v;
end
if nargout>0, return; end
figure('Color','w','Name',sprintf('%s | %g dB | %g%%',char(source),snr,rate));
layout=tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
peak=max(volumes.truth(:));
for k=1:numel(methods)
    nexttile(layout); v=volumes.(methods{k});
    imagesc(v(:,:,51),[0 peak]); axis image off; set(gca,'YDir','normal');
    title(labels{k});
end
colormap(parula(256));
end
