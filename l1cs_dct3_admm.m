function [recovered, info] = l1cs_dct3_admm(measured, mask, rho, ...
    max_iter, epsilon_fraction, tolerance)
%L1CS_DCT3_ADMM Scale-normalized complex 3D DCT L1-CS recovery.
%
% Solves the complex-valued basis-pursuit-denoising problem
%
%   minimize ||D3(x)||_1
%   subject to ||P_Omega(x-y)||_2 <= epsilon,
%
% using an ADMM/splitting iteration. D3 is an orthonormal separable 3D
% DCT. The observed data are RMS-normalized before thresholding, which is
% essential for Maxwell coefficients whose magnitudes may be 1e-2 or less.
%
% INPUTS
%   measured          Complex n-by-n-by-n zero-filled measurements.
%   mask              Logical n-by-n-by-n sampling mask.
%   rho               ADMM penalty. Recommended starting value: 20.
%   max_iter          Maximum number of iterations.
%   epsilon_fraction  Relative l2 measurement tolerance. Use 0 for clean
%                     measurements and approximately 1/sqrt(SNR+1) for
%                     noisy measurements.
%   tolerance         Relative coefficient-change stopping tolerance.
%
% OUTPUTS
%   recovered         Recovered complex coefficient volume.
%   info              Convergence and scaling diagnostics.

if nargin < 6 || isempty(tolerance), tolerance = 0; end
assert(isequal(size(measured),size(mask)), 'measured/mask size mismatch.');
assert(ndims(measured)==3, 'measured must be a 3D coefficient volume.');
assert(rho>0, 'rho must be positive.');
assert(max_iter>=1, 'max_iter must be at least one.');
assert(epsilon_fraction>=0, 'epsilon_fraction must be nonnegative.');

observed = measured(mask);
if isempty(observed)
    recovered = complex(zeros(size(measured)));
    info = empty_info(rho);
    return;
end

% RMS normalization makes the shrinkage threshold independent of the raw
% Maxwell coefficient scale. This fixes the near-zero solution produced
% by the old unnormalized threshold 1/rho.
data_scale = norm(observed) / sqrt(numel(observed));
if ~isfinite(data_scale) || data_scale <= eps
    recovered = complex(zeros(size(measured)));
    info = empty_info(rho);
    info.data_scale = data_scale;
    return;
end

y = measured / data_scale;
n = size(measured,1);
assert(all(size(measured)==n), 'Only cubic coefficient volumes are supported.');
D = orthonormal_dct_matrix(n);

[normalized_recovery, solve_info] = solve_complex( ...
    y, mask, D, rho, max_iter, epsilon_fraction, tolerance);
recovered = normalized_recovery * data_scale;

info = solve_info;
info.data_scale = data_scale;
info.rho = rho;
info.normalized_threshold = 1/rho;
info.absolute_equivalent_threshold = data_scale/rho;
info.final_observed_residual = norm(recovered(mask)-measured(mask));
info.relative_observed_residual = info.final_observed_residual / ...
    max(norm(measured(mask)),eps);
end

function [x,info] = solve_complex(y,mask,D,rho,max_iter, ...
    epsilon_fraction,tolerance)
% Complex shrinkage preserves phase and avoids independent real/imaginary
% thresholding artifacts.

z = dct3_apply(y,D,false);
u = complex(zeros(size(z)));
alpha = z;
z_previous = z;
iterations = max_iter;
relative_change_history = nan(max_iter,1);
measurement_residual_history = nan(max_iter,1);
epsilon = epsilon_fraction * norm(y(mask));

for iter = 1:max_iter
    alpha = complex_soft_threshold(z-u,1/rho);

    v = alpha + u;
    x_trial = dct3_apply(v,D,true);

    % Projection onto the l2 data-fidelity ball.
    residual = x_trial(mask)-y(mask);
    residual_norm = norm(residual);
    if residual_norm > epsilon
        if epsilon > 0
            x_trial(mask) = y(mask) + epsilon*residual/residual_norm;
        else
            x_trial(mask) = y(mask);
        end
    end

    z = dct3_apply(x_trial,D,false);
    u = u + alpha-z;

    measurement_residual_history(iter) = norm(x_trial(mask)-y(mask));
    if iter >= 2
        relative_change_history(iter) = norm(z(:)-z_previous(:)) / ...
            max(norm(z_previous(:)),eps);
    end

    if tolerance > 0 && iter >= 30 && mod(iter,10)==0 && ...
            relative_change_history(iter) < tolerance
        iterations = iter;
        break;
    end
    z_previous = z;
end

x = dct3_apply(z,D,true);
info.iterations = iterations;
info.epsilon_fraction = epsilon_fraction;
info.normalized_epsilon = epsilon;
info.nonzero_transform_coefficients = nnz(abs(alpha)>1e-8);
info.transform_sparsity_fraction = ...
    info.nonzero_transform_coefficients/numel(alpha);
info.relative_change = relative_change_history(1:iterations);
info.measurement_residual = measurement_residual_history(1:iterations);
end

function output = complex_soft_threshold(input,tau)
magnitude = abs(input);
output = max(1-tau./max(magnitude,eps),0).*input;
end

function info = empty_info(rho)
info.iterations = 0;
info.epsilon_fraction = 0;
info.normalized_epsilon = 0;
info.nonzero_transform_coefficients = 0;
info.transform_sparsity_fraction = 0;
info.relative_change = [];
info.measurement_residual = [];
info.data_scale = 0;
info.rho = rho;
info.normalized_threshold = 1/rho;
info.absolute_equivalent_threshold = 0;
info.final_observed_residual = 0;
info.relative_observed_residual = 0;
end
