function report_results(T,work,mode)
% Score primary and control families separately, using base MATLAB.
metrics={'VectorRel','HeldRel','PSNR','SSIM','MagRel','Dice25','Dice55'};
assert(all(all(isfinite(T{:,metrics}))));
assert(all(T.Acquired+T.HeldOut==9260));
master=T(:,1:14);
if strcmp(mode,'smoke')
    assert(height(T)==7*3+18+6+6);
    assert(abs(signed_p(ones(5,1))-.0625)<1e-12);
    assert(signed_p([1;-1;0])==1);
    return
end
master.Variant=T.Variant;
if strcmp(mode,'benchmark')
    keys={'Source','Trial','SNR','Rate','Method'};
    assert(height(master)==5040 && height(unique(master(:,keys)))==5040);
    assert(all(master.Variant=="benchmark"));
    assert(~any(ismember(master.Method,["MC_oracle","MC_zero"])));
else
    assert(strcmp(mode,'controls') && height(master)==3240);
end
% Summary groups include the variant to avoid mixing different masks/priors.
group={'Variant','Source','SNR','Rate','Method'};
[gid,U]=findgroups(master(:,group));
U.Trials=splitapply(@numel,master.Trial,gid);
assert(all(U.Trials==30));
for i=1:numel(metrics)
    name=metrics{i};
    U.([name '_mean'])=splitapply(@mean,master.(name),gid);
    U.([name '_sd'])=splitapply(@std,master.(name),gid);
end
U.MeanAbsDC=splitapply(@mean,abs(master.DCinput-master.DCreference),gid);
writetable(U,fullfile(work,'summary.csv'));
% Comparisons share one bootstrap index matrix per condition, preserving
% within-trial pairing. Use linearly interpolated percentile endpoints.
rng(108,'twister');
[g,C]=findgroups(master(:,group(1:4)));
rows=cell(0,13);
for i=1:height(C)
    A=master(g==i,:);
    mc=sortrows(A(A.Method=="MC",:),'Trial');
    assert(isequal(mc.Trial,(1:30)'));
    draw=randi(30,30,10000);
    others=unique(A.Method(A.Method~="MC"));
    for k=1:numel(others)
        alt=sortrows(A(A.Method==others(k),:),'Trial');
        assert(isequal(mc.Trial,alt.Trial));
        if ~any(others(k)==["MC_zero","MC_oracle"])
            assert(isequal(mc.DCinput,alt.DCinput));
        end
        for m=1:numel(metrics)
            name=metrics{m};
            x=mc.(name); y=alt.(name); d=x-y;
            if endsWith(name,'Rel'), d=-d; end
            b=sort(mean(d(draw),1));
            z=1+9999*[.025 .975]; low=floor(z);
            ci=b(low)+(z-low).*(b(low+1)-b(low));
            rows(end+1,:)={C.Variant(i),C.Source(i),C.SNR(i),C.Rate(i), ...
                others(k),string(name),mean(x),mean(y),mean(d),ci(1),ci(2), ...
                sum(d>0),signed_p(d)}; %#ok<AGROW>
        end
    end
end
R=cell2table(rows,'VariableNames',{'Variant','Source','SNR','Rate','Comparator', ...
    'Metric','MC','Baseline','Gain','Lower95','Upper95','Wins','P'});
fam=findgroups(R.Comparator,R.Metric);
R.Holm=nan(height(R),1); R.FamilySize=R.Holm;
for i=1:max(fam)
    ii=find(fam==i);
    [p,ord]=sort(R.P(ii)); n=numel(ii);
    R.Holm(ii(ord))=min(1,cummax(p.*(n:-1:1)'));
    R.FamilySize(ii)=n;
end
if strcmp(mode,'benchmark')
    assert(height(R)==1008 && all(R.FamilySize==24));
else
    assert(height(R)==665);
end
writetable(R,fullfile(work,'paired.csv'));
end

function p=signed_p(d)
% Exact, two-sided signed-rank test with doubled average ranks for ties.
d=d(d~=0);
if isempty(d), p=1; return; end
[v,order]=sort(abs(d)); d=d(order);
w=zeros(size(d)); i=1;
while i<=numel(v)
    j=i;
    while j<numel(v) && v(j+1)==v(i), j=j+1; end
    w(i:j)=i+j; i=j+1;
end
pmf=1;
for i=1:numel(w)
    zeros_i=zeros(1,w(i));
    pmf=([pmf zeros_i]+[zeros_i pmf])/2;
end
tail=min(sum(w(d>0)),sum(w(d<0)));
p=min(1,2*sum(pmf(1:tail+1)));
end
