function metrics=volume_metrics_3d(reference,estimate,slice_stride)
%VOLUME_METRICS_3D Full-volume and tri-planar structural metrics.
%
% SSIM is averaged over non-negligible slices in all three orientations.
% slice_stride=1 uses every slice; a larger fixed stride reduces runtime.

if nargin<3 || isempty(slice_stride), slice_stride=1; end
reference=double(abs(reference));
estimate=double(abs(estimate));
assert(isequal(size(reference),size(estimate)),'Volume size mismatch.');

difference=estimate-reference;
ref_norm=norm(reference(:));
mse_value=mean(difference(:).^2);
data_range=max(reference(:))-min(reference(:));
if data_range<=eps
    data_range=max(reference(:));
end
if data_range<=eps
    psnr_value=Inf;
else
    psnr_value=10*log10(data_range^2/max(mse_value,realmin));
end

metrics.PSNR3D=psnr_value;
metrics.NMSE3D=norm(difference(:))^2/max(ref_norm^2,eps);
metrics.RelL2=norm(difference(:))/max(ref_norm,eps);
metrics.SSIM3D=triplanar_ssim(reference,estimate,slice_stride);

peak=max(reference(:));
for threshold=[0.25 0.55]
    ref_mask=reference>=threshold*peak;
    est_mask=estimate>=threshold*peak;
    denom=nnz(ref_mask)+nnz(est_mask);
    if denom==0
        dice=1;
    else
        dice=2*nnz(ref_mask & est_mask)/denom;
    end
    if abs(threshold-0.25)<1e-12
        metrics.Dice25=dice;
    else
        metrics.Dice55=dice;
    end
end
end

function value=triplanar_ssim(reference,estimate,stride)
scores=[];
n=size(reference,1);
indices=1:stride:n;
energy_threshold=1e-8*max(reference(:))^2*numel(reference(:,:,1));
for orientation=1:3
    for k=indices
        switch orientation
            case 1
                ref_slice=squeeze(reference(k,:,:));
                est_slice=squeeze(estimate(k,:,:));
            case 2
                ref_slice=squeeze(reference(:,k,:));
                est_slice=squeeze(estimate(:,k,:));
            otherwise
                ref_slice=reference(:,:,k);
                est_slice=estimate(:,:,k);
        end
        if sum(ref_slice(:).^2)<=energy_threshold
            continue;
        end
        [~,score]=image_metrics(ref_slice,est_slice);
        scores(end+1)=score; %#ok<AGROW>
    end
end
if isempty(scores), value=1; else, value=mean(scores); end
end
