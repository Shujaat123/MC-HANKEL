function y = add_complex_awgn(x, snr_db, seed)
%ADD_COMPLEX_AWGN Add circular complex AWGN without requiring a toolbox.
if nargin >= 3
    old_rng = rng;
    cleanup = onCleanup(@() rng(old_rng)); %#ok<NASGU>
    rng(seed, 'twister');
end
signal_power = mean(abs(x(:)).^2);
noise_power = signal_power / 10^(snr_db/10);
noise = sqrt(noise_power/2) * (randn(size(x)) + 1i*randn(size(x)));
y = x + noise;
end
