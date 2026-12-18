function statistics=paired_significance_analysis(results,cfg)
%PAIRED_SIGNIFICANCE_ANALYSIS Paired Monte Carlo significance analysis.
%
% Each ALOHA result is paired with a comparator from the same source,
% SNR, sampling rate, and trial. The function reports:
%   - two-sided Wilcoxon signed-rank p-value;
%   - Holm-adjusted p-value within each comparator-by-metric family;
%   - paired mean and median improvement (ALOHA - comparator);
%   - percentile-bootstrap 95% CI of the mean paired improvement;
%   - paired Cohen's d_z and rank-biserial correlation;
%   - proportion of trials in which ALOHA is better.
%
% No Statistics and Machine Learning Toolbox functions are required.

required={'Source','Scenario','SNRdB','Trial', ...
    'RequestedSamplingPercent','Method','PSNRdB','SSIM'};
assert(all(ismember(required,results.Properties.VariableNames)), ...
    'The detailed results table is missing required columns.');

primary_method=cfg.primary_method;
comparators=cfg.comparators;
metrics=cfg.metrics;
alpha=cfg.alpha;
bootstrap_samples=cfg.bootstrap_samples;
base_seed=cfg.bootstrap_seed;
exact_max_n=cfg.exact_wilcoxon_max_n;

sources=unique(results.Source,'stable');
snrs=unique(results.SNRdB,'stable');
rates=unique(results.RequestedSamplingPercent,'stable');
rows={};
row_counter=0;

for c=1:numel(comparators)
    comparator=comparators{c};
    for m=1:numel(metrics)
        metric=metrics{m};
        for s=1:numel(sources)
            for q=1:numel(snrs)
                for r=1:numel(rates)
                    common_filter=strcmp(results.Source,sources{s}) & ...
                        same_snr(results.SNRdB,snrs(q)) & ...
                        results.RequestedSamplingPercent==rates(r);
                    primary=results(common_filter & ...
                        strcmp(results.Method,primary_method),:);
                    baseline=results(common_filter & ...
                        strcmp(results.Method,comparator),:);
                    if isempty(primary) || isempty(baseline)
                        continue;
                    end

                    primary=sortrows(primary,'Trial');
                    baseline=sortrows(baseline,'Trial');
                    [common_trials,ia,ib]=intersect(primary.Trial, ...
                        baseline.Trial,'stable');
                    x=primary.(metric)(ia);
                    y=baseline.(metric)(ib);
                    valid=isfinite(x) & isfinite(y);
                    x=x(valid); y=y(valid);
                    common_trials=common_trials(valid); %#ok<NASGU>
                    differences=x-y;
                    n=numel(differences);
                    if n==0
                        continue;
                    end

                    [p_value,w_plus,w_minus,z_value,n_nonzero, ...
                        rank_biserial,test_method]=signed_rank_test( ...
                        differences,exact_max_n);

                    row_counter=row_counter+1;
                    bootstrap_seed=base_seed+100000*c+10000*m+ ...
                        1000*s+100*q+r;
                    [ci_low,ci_high]=bootstrap_mean_ci( ...
                        differences,bootstrap_samples,alpha,bootstrap_seed);
                    difference_std=safe_std(differences);
                    cohen_dz=paired_cohen_dz(differences);
                    win_rate=mean(differences>0)+0.5*mean(differences==0);
                    scenario=primary.Scenario{1};
                    family_id=sprintf('%s__%s',safe_field(comparator),metric);

                    rows(end+1,:)={sources{s},scenario,snrs(q),rates(r), ...
                        metric,primary_method,comparator,family_id,n,n_nonzero, ...
                        mean(x),mean(y),mean(differences),median(differences), ...
                        difference_std,ci_low,ci_high,cohen_dz,rank_biserial, ...
                        win_rate,w_plus,w_minus,z_value,p_value,NaN,false, ...
                        test_method,bootstrap_samples,bootstrap_seed}; %#ok<AGROW>
                end
            end
        end
    end
end

statistics=cell2table(rows,'VariableNames',{ ...
    'Source','Scenario','SNRdB','RequestedSamplingPercent','Metric', ...
    'PrimaryMethod','Comparator','FamilyID','NumPairs','NumNonzeroPairs', ...
    'PrimaryMean','ComparatorMean','MeanDifference','MedianDifference', ...
    'DifferenceStd','BootstrapCI95Low','BootstrapCI95High','CohenDz', ...
    'RankBiserial','WinRate','WilcoxonWPlus','WilcoxonWMinus', ...
    'WilcoxonZ','WilcoxonP','HolmAdjustedP','SignificantHolm', ...
    'TestMethod','BootstrapSamples','BootstrapSeed'});

% Control family-wise error separately for each metric and comparator.
families=unique(statistics.FamilyID,'stable');
for f=1:numel(families)
    idx=strcmp(statistics.FamilyID,families{f});
    adjusted=holm_adjust(statistics.WilcoxonP(idx));
    statistics.HolmAdjustedP(idx)=adjusted;
    statistics.SignificantHolm(idx)=adjusted<alpha;
end

% Stable manuscript-friendly order.
statistics=sortrows(statistics, ...
    {'Comparator','Metric','Source','SNRdB','RequestedSamplingPercent'}, ...
    {'ascend','ascend','ascend','descend','ascend'});
end

function [p_value,w_plus,w_minus,z_value,n,rank_biserial,method]= ...
    signed_rank_test(differences,exact_max_n)
% Two-sided paired Wilcoxon signed-rank test with average ranks for ties.
differences=differences(:);
scale=max(abs(differences));
zero_tolerance=max(1e-12,100*eps(max(scale,1)));
differences=differences(abs(differences)>zero_tolerance);
n=numel(differences);
if n==0
    p_value=1; w_plus=0; w_minus=0; z_value=0;
    rank_biserial=0; method='All paired differences were zero';
    return;
end

ranks=tied_ranks(abs(differences));
w_plus=sum(ranks(differences>0));
w_minus=sum(ranks(differences<0));
total_rank=w_plus+w_minus;
rank_biserial=(w_plus-w_minus)/max(total_rank,eps);
mean_w=0.5*sum(ranks);
variance_w=0.25*sum(ranks.^2);

if n<=exact_max_n
    p_value=exact_signed_rank_p(ranks,w_plus,w_minus);
    z_value=NaN;
    method='Exact paired Wilcoxon signed-rank';
else
    if variance_w<=0
        z_value=0;
        p_value=1;
    else
        continuity=0.5*sign(w_plus-mean_w);
        z_value=(w_plus-mean_w-continuity)/sqrt(variance_w);
        p_value=erfc(abs(z_value)/sqrt(2));
        p_value=min(max(p_value,0),1);
    end
    method='Normal-approximation paired Wilcoxon signed-rank';
end
end

function ranks=tied_ranks(values)
values=values(:);
[sorted_values,order]=sort(values);
n=numel(values);
sorted_ranks=zeros(n,1);
i=1;
while i<=n
    j=i;
    tolerance=max(1e-12,10*eps(max(abs(sorted_values(i)),1)));
    while j<n && abs(sorted_values(j+1)-sorted_values(i))<=tolerance
        j=j+1;
    end
    sorted_ranks(i:j)=mean(i:j);
    i=j+1;
end
ranks=zeros(n,1);
ranks(order)=sorted_ranks;
end

function p_value=exact_signed_rank_p(ranks,w_plus,w_minus)
% Exact sign-permutation distribution using dynamic programming. Ranks are
% multiplied by two so that average ranks from ties become integer-valued.
scaled_ranks=round(2*ranks(:));
total=sum(scaled_ranks);
counts=zeros(total+1,1);
counts(1)=1;
current_total=0;
for k=1:numel(scaled_ranks)
    step=scaled_ranks(k);
    for partial=current_total:-1:0
        counts(partial+step+1)=counts(partial+step+1)+counts(partial+1);
    end
    current_total=current_total+step;
end
observed=round(2*min(w_plus,w_minus));
lower_probability=sum(counts(1:observed+1))/(2^numel(scaled_ranks));
p_value=min(1,2*lower_probability);
end

function [ci_low,ci_high]=bootstrap_mean_ci(differences,B,alpha,seed)
differences=differences(:);
n=numel(differences);
if n==1 || B<=0
    ci_low=differences(1);
    ci_high=differences(1);
    return;
end
stream=RandStream('mt19937ar','Seed',seed);
indices=randi(stream,n,[n B]);
bootstrap_means=mean(differences(indices),1);
bootstrap_means=sort(bootstrap_means);
ci_low=linear_percentile(bootstrap_means,100*alpha/2);
ci_high=linear_percentile(bootstrap_means,100*(1-alpha/2));
end

function value=linear_percentile(sorted_values,percent)
sorted_values=sorted_values(:);
n=numel(sorted_values);
if n==1, value=sorted_values(1); return; end
position=1+(n-1)*percent/100;
lo=floor(position); hi=ceil(position);
weight=position-lo;
value=(1-weight)*sorted_values(lo)+weight*sorted_values(hi);
end

function adjusted=holm_adjust(p_values)
p_values=p_values(:);
m=numel(p_values);
[sorted_p,order]=sort(p_values);
adjusted_sorted=zeros(m,1);
running_max=0;
for k=1:m
    candidate=(m-k+1)*sorted_p(k);
    running_max=max(running_max,candidate);
    adjusted_sorted(k)=min(1,running_max);
end
adjusted=zeros(m,1);
adjusted(order)=adjusted_sorted;
end

function d=paired_cohen_dz(differences)
mu=mean(differences);
sigma=safe_std(differences);
if sigma<=eps
    if abs(mu)<=eps
        d=0;
    else
        d=sign(mu)*Inf;
    end
else
    d=mu/sigma;
end
end

function value=safe_std(x)
if numel(x)<=1, value=0; else, value=std(x,0); end
end

function idx=same_snr(values,target)
if isinf(target), idx=isinf(values); else, idx=values==target; end
end

function out=safe_field(in)
out=regexprep(in,'[^a-zA-Z0-9]','_');
end
