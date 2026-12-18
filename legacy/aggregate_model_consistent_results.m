function summary=aggregate_model_consistent_results(results)
%AGGREGATE_MODEL_CONSISTENT_RESULTS Mean, SD, SEM, and 95% CI by condition.
rows={};
sources=unique(results.Source,'stable');
methods=unique(results.Method,'stable');
snrs=unique(results.SNRdB,'stable');
rates=unique(results.RequestedSamplingPercent,'stable');
metric_names={'TimeSeconds','PSNRdB','SSIM','NMSE3D','RelL2', ...
    'Dice25','Dice55','ModelResidual'};
for s=1:numel(sources)
    for q=1:numel(snrs)
        for r=1:numel(rates)
            for m=1:numel(methods)
                idx=strcmp(results.Source,sources{s}) & ...
                    same_snr(results.SNRdB,snrs(q)) & ...
                    results.RequestedSamplingPercent==rates(r) & ...
                    strcmp(results.Method,methods{m});
                if ~any(idx), continue; end
                part=results(idx,:);
                values=cell(1,5*numel(metric_names));
                pos=1;
                for k=1:numel(metric_names)
                    [mu,sd,sem,lo,hi]=mean_ci95(part.(metric_names{k}));
                    values(pos:pos+4)={mu,sd,sem,lo,hi};
                    pos=pos+5;
                end
                rows(end+1,:)=[{sources{s},part.Scenario{1},snrs(q),rates(r), ...
                    mean(part.ActualSamplingPercent),methods{m},height(part)},values]; %#ok<AGROW>
            end
        end
    end
end
var_names={'Source','Scenario','SNRdB','RequestedSamplingPercent', ...
    'ActualSamplingPercent','Method','NumTrials'};
for k=1:numel(metric_names)
    var_names=[var_names,{[metric_names{k} 'Mean'],[metric_names{k} 'Std'], ...
        [metric_names{k} 'SEM'],[metric_names{k} 'CI95Low'], ...
        [metric_names{k} 'CI95High']}]; %#ok<AGROW>
end
summary=cell2table(rows,'VariableNames',var_names);
end

function [mu,sd,sem,lo,hi]=mean_ci95(x)
x=x(isfinite(x)); n=numel(x);
if n==0
    mu=NaN; sd=NaN; sem=NaN; lo=NaN; hi=NaN; return;
end
mu=mean(x);
if n==1
    sd=0; sem=0; lo=mu; hi=mu; return;
end
sd=std(x,0); sem=sd/sqrt(n);
tcrit=student_t_quantile(0.975,n-1);
lo=mu-tcrit*sem; hi=mu+tcrit*sem;
end

function t=student_t_quantile(p,nu)
if p==0.5, t=0; return; end
if p<0.5, t=-student_t_quantile(1-p,nu); return; end
x=betaincinv(2*(1-p),nu/2,0.5);
t=sqrt(nu*(1-x)/max(x,realmin));
end

function idx=same_snr(values,target)
if isinf(target), idx=isinf(values); else, idx=values==target; end
end
