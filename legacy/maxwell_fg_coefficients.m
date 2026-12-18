function [f_cube, g_cube] = maxwell_fg_coefficients(H_inf, D)
%MAXWELL_FG_COEFFICIENTS Convert vector Maxwell far-field data to the
% scalar Fourier coefficient volumes used by the source decomposition
%       J = f p + p x grad(g).

N = double(D.N);
n = 2*N + 1;
a = double(D.a);
p = reshape(double(D.p), 1, 3);
k = double(D.k(:));
L = double(D.L);
x_hat = double(D.x_hat);
H_inf = double(H_inf);

p_rep = repmat(p, numel(k), 1);
vl = cross(x_hat, p_rep, 2);
f_values = 4*pi*sum(vl .* H_inf, 2) ./ ...
    (1i*k*a^3 .* sum(vl.^2, 2));

temp_w1 = cross(p_rep, L*a/(2*pi), 2);
wl = cross(x_hat, temp_w1, 2);
g_values = -2*sum(wl .* H_inf, 2) ./ ...
    (k*a^2 .* sum(wl.^2, 2));

assert(all(isfinite(f_values)), 'Non-finite f coefficients were produced.');
assert(all(isfinite(g_values)), 'Non-finite g coefficients were produced.');

% MATLAB meshgrid ordering: array dimension 1 corresponds to i2,
% dimension 2 to i1, and dimension 3 to i3.
row = double(D.i2(:)) + N + 1;
col = double(D.i1(:)) + N + 1;
pag = double(D.i3(:)) + N + 1;
ind = sub2ind([n,n,n], row, col, pag);

f_cube = complex(zeros(n,n,n));
g_cube = complex(zeros(n,n,n));
f_cube(ind) = f_values;
g_cube(ind) = g_values;
end
