function maxGap = verify_results(study)
%VERIFY_RESULTS Check a run against archived scores by key, independent of row order.
%   verify_results('smoke'), verify_results('benchmark'), verify_results('controls')
%   verify_results('reference') validates the supplied primary table and
%   prints the count of significant improvements without running a solver.
if nargin==0, study='reference'; end
study=validatestring(study,{'reference','benchmark','controls','smoke'});
root=fileparts(mfilename('fullpath'));
ref=fullfile(root,'reference');
fields={'DCinput','DCreference','VectorRel','HeldRel','PSNR','SSIM','MagRel','Dice25','Dice55'};
key={'Source','Trial','SNR','Rate','Method'};
base=read_scores(fullfile(ref,'benchmark','trials.csv'));
assert(height(base)==5040 && height(unique(base(:,key)))==5040);
assert(all(isfinite(base{:,fields}),'all'));
assert(isequal(sort(unique(base.SNR)),[5;10;20;Inf]));
assert(all(ismember(base.Method,["MC","ALOHA","initial_final","final_only", ...
    "scalar_independent","L1","sub"])));
group=findgroups(base(:,{'Source','Trial','SNR','Rate'}));
assert(max(group)==720 && all(splitapply(@numel,base.Trial,group)==7));
assert(all(splitapply(@(x) max(x)-min(x),base.DCinput,group)==0));
if strcmp(study,'reference')
    paired=read_scores(fullfile(ref,'benchmark','paired.csv'));
    assert(height(paired)==1008 && all(paired.FamilySize==24));
    for comparator=["ALOHA","initial_final","final_only","scalar_independent"]
        for metric=["VectorRel","HeldRel"]
            here=paired.Comparator==comparator & paired.Metric==metric;
            assert(nnz(here)==24);
            count=nnz(here & paired.Holm<0.05 & paired.Gain>0);
            fprintf('MC vs %-19s %-10s %d/24 significant reductions\n',comparator,metric,count);
        end
    end
    maxGap=[];
    return
end
got=read_scores(fullfile(root,'results',study,'trials.csv'));
if strcmp(study,'benchmark')
    expected=base;
else
    ctrl=read_scores(fullfile(ref,'controls','trials.csv'));
    key=[{'Variant'},key];
    if strcmp(study,'controls')
        assert(height(ctrl)==3240);
        expected=ctrl;
    else
        base.Variant=repmat("benchmark",height(base),1);
        cols=[key,fields];
        expected=[base(:,cols);ctrl(:,cols)];
        assert(height(got)==51);
    end
end
if ~strcmp(study,'smoke'), assert(height(got)==height(expected)); end
assert(height(unique(got(:,key)))==height(got),'Duplicate keys.');
[found,loc]=ismember(got(:,key),expected(:,key));
assert(all(found),'Unexpected trial key.');
gap=abs(got{:,fields}-expected{loc,fields});
assert(all(isfinite(gap),'all'),'Nonfinite differences.');
[maxGap,idx]=max(gap(:));
[row,col]=ind2sub(size(gap),idx);
fprintf('%s: %d rows, maximum absolute difference %.4g (%s)\n', ...
    study,height(got),maxGap,fields{col});
if maxGap>1e-5
    disp(got(row,key))
    error('Difference above 1e-5. Check the MATLAB version, inputs, settings and cache.');
end
end

function T=read_scores(name)
assert(isfile(name),'Cannot find %s. See README.md for the required run.',name);
opt=detectImportOptions(name,'Delimiter',',');
opt=setvartype(opt,'SNR','double');
for col={'Source','Method','Variant','Comparator','Metric'}
    if ismember(col{1},opt.VariableNames)
        opt=setvartype(opt,col{1},'string');
    end
end
T=readtable(name,opt);
end
