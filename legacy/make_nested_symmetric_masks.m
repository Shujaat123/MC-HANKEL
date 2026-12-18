function [masks, actual_rates] = make_nested_symmetric_masks(n, rates, seed)
%MAKE_NESTED_SYMMETRIC_MASKS Nested Fourier masks with conjugate pairs.
% For a real spatial source, C(-ell)=conj(C(ell)). Selecting coefficient
% pairs from the outset preserves the requested sampling budget and gives
% every method exactly the same physically valid measurements.

assert(mod(n,2)==1,'n must be odd.');
rates = rates(:).';
assert(all(rates>0 & rates<=1),'Rates must be in (0,1].');

center = (n+1)/2;
origin = sub2ind([n n n],center,center,center);
all_ids = (1:n^3).';
mirror_ids = reshape(n^3:-1:1,[n n n]);
mirror_ids = mirror_ids(:);

% Keep one representative from each non-origin conjugate pair.
representative = all_ids < mirror_ids;
first_ids = all_ids(representative);
second_ids = mirror_ids(representative);

old_rng = rng;
cleanup = onCleanup(@() rng(old_rng)); %#ok<NASGU>
rng(seed,'twister');
order = randperm(numel(first_ids));
first_ids = first_ids(order);
second_ids = second_ids(order);

masks = cell(size(rates));
actual_rates = zeros(size(rates));
for r = 1:numel(rates)
    target_nonzero = max(0,round(rates(r)*(n^3-1)));
    num_pairs = min(numel(first_ids),round(target_nonzero/2));
    mask = false(n,n,n);
    if num_pairs>0
        mask(first_ids(1:num_pairs)) = true;
        mask(second_ids(1:num_pairs)) = true;
    end
    mask(origin)=true;
    masks{r}=mask;
    actual_rates(r)=(nnz(mask)-1)/(n^3-1);
end
end
