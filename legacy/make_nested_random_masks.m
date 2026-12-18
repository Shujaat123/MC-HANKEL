function [masks,actual_rates]=make_nested_random_masks(n,rates,seed)
%MAKE_NESTED_RANDOM_MASKS Standard nested random masks (optional baseline).
center=(n+1)/2;
origin=sub2ind([n n n],center,center,center);
ids=setdiff(1:n^3,origin);
old_rng=rng; cleanup=onCleanup(@() rng(old_rng)); %#ok<NASGU>
rng(seed,'twister'); ids=ids(randperm(numel(ids)));
masks=cell(size(rates)); actual_rates=zeros(size(rates));
for r=1:numel(rates)
    keep=ids(1:round(rates(r)*numel(ids)));
    mask=false(n,n,n); mask(keep)=true; mask(origin)=true;
    masks{r}=mask; actual_rates(r)=(nnz(mask)-1)/(n^3-1);
end
end
