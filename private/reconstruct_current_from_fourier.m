function [frame, magnitude, spatial_axis] = ...
    reconstruct_current_from_fourier(Jhat, D, spatial_grid_size)
%RECONSTRUCT_CURRENT_FROM_FOURIER Evaluate the truncated Fourier series on
% a fine spatial grid and extract the central z=0 magnitude frame.
%
% The measured coefficient cube has only (2N+1)^3 samples.  That number
% determines spectral bandwidth, not the number of pixels used to display
% the reconstructed source.  Centered zero-padding evaluates the same
% band-limited Fourier series on a finer grid without inventing additional
% measured frequencies.

n = size(Jhat,1);
assert(ndims(Jhat) == 4 && size(Jhat,4) == 3, ...
    'Jhat must be n-by-n-by-n-by-3.');
sz = size(Jhat);
assert(all(sz(1:3) == n), 'Coefficient volumes must be cubic.');
assert(spatial_grid_size >= n, ...
    'spatial_grid_size must be at least the coefficient-grid size.');
assert(mod(spatial_grid_size,2) == 1 && mod(n,2) == 1, ...
    'Use odd coefficient and spatial grid sizes for exact centering.');

magnitude_squared = zeros(spatial_grid_size, spatial_grid_size, ...
    spatial_grid_size);
for component = 1:3
    value = real(fourier_series_synthesis_upsampled( ...
        Jhat(:,:,:,component), spatial_grid_size));
    magnitude_squared = magnitude_squared + value.^2;
end
magnitude = sqrt(magnitude_squared);
center = (spatial_grid_size + 1)/2;
frame = magnitude(:,:,center);

% FFT-periodic grid over [-a/2,a/2).  For odd grid sizes, zero is included.
a = double(D.a);
half = (spatial_grid_size - 1)/2;
spatial_axis = (-half:half) * (a/spatial_grid_size);
end

function x = fourier_series_synthesis_upsampled(c, output_size)
input_size = size(c,1);
padded = complex(zeros(output_size, output_size, output_size));
first = (output_size - input_size)/2 + 1;
last = first + input_size - 1;
padded(first:last, first:last, first:last) = c;

% MATLAB's IFFT includes 1/output_size^3 normalization.  Multiplication by
% output_size^3 gives the Fourier-series sum at the fine-grid locations.
x = fftshift(ifftn(ifftshift(padded))) * output_size^3;
end
