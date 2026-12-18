function Jhat = maxwell_current_coefficients(f_cube, g_cube, D)
%MAXWELL_CURRENT_COEFFICIENTS Fourier coefficients of the vector current.
%   J = f p + p x grad(g), therefore
%   Jhat(l) = fhat(l) p + p x (i l ghat(l)).
%
% Recovering these three coupled volumes is more appropriate for the
% Maxwell example than completing fhat and ghat independently: all three
% current components share the same spatial support.

N = double(D.N);
a = double(D.a);
p = reshape(double(D.p), 1, 3);
[I1,I2,I3] = meshgrid(-N:N, -N:N, -N:N);
scale = 2*pi/a;

q1 = 1i*scale*I1 .* g_cube;
q2 = 1i*scale*I2 .* g_cube;
q3 = 1i*scale*I3 .* g_cube;

Jhat = complex(zeros([size(f_cube), 3]));
Jhat(:,:,:,1) = f_cube*p(1) + p(2)*q3 - p(3)*q2;
Jhat(:,:,:,2) = f_cube*p(2) + p(3)*q1 - p(1)*q3;
Jhat(:,:,:,3) = f_cube*p(3) + p(1)*q2 - p(2)*q1;
end
