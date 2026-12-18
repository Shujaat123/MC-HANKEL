function [psnr_db, ssim_value] = image_metrics(reference, estimate)
%IMAGE_METRICS PSNR and Gaussian-window SSIM for a 2D frame.
reference = double(real(reference));
estimate = double(real(estimate));
data_range = max(reference(:)) - min(reference(:));
if data_range <= eps
    data_range = 1;
end
mse_value = mean((reference(:) - estimate(:)).^2);
if mse_value == 0
    psnr_db = Inf;
else
    psnr_db = 10*log10(data_range^2/mse_value);
end
ssim_value = local_ssim(reference, estimate, data_range);
end

function value = local_ssim(x, y, data_range)
window_size = 11;
sigma = 1.5;
radius = floor(window_size/2);
[t1,t2] = meshgrid(-radius:radius, -radius:radius);
w = exp(-(t1.^2+t2.^2)/(2*sigma^2));
w = w/sum(w(:));

mu_x = conv2(x, w, 'same');
mu_y = conv2(y, w, 'same');
mu_x2 = mu_x.^2;
mu_y2 = mu_y.^2;
mu_xy = mu_x.*mu_y;

sigma_x2 = conv2(x.^2, w, 'same') - mu_x2;
sigma_y2 = conv2(y.^2, w, 'same') - mu_y2;
sigma_xy = conv2(x.*y, w, 'same') - mu_xy;

c1 = (0.01*data_range)^2;
c2 = (0.03*data_range)^2;
ssim_map = ((2*mu_xy + c1).*(2*sigma_xy + c2)) ./ ...
    ((mu_x2 + mu_y2 + c1).*(sigma_x2 + sigma_y2 + c2));
value = mean(ssim_map(:), 'omitnan');
end
