function [J_projected, f_cube, g_cube, info] = ...
    project_maxwell_model(J, D, use_f, relaxation)
%PROJECT_MAXWELL_MODEL Orthogonally project vector Fourier coefficients
% onto the Maxwell source subspace
%
%       J(l) = p f(l) + i (p x kappa_l) g(l).
%
% Inputs
%   J          n-by-n-by-n-by-3 complex coefficient array.
%   D          Maxwell data structure containing N, a, and p.
%   use_f      true for the mixed source model; false for the pure curl model.
%   relaxation projection strength in [0,1]. 1 gives the exact projector.
%
% Outputs
%   J_projected projected coefficient array.
%   f_cube, g_cube least-squares scalar coefficient volumes.
%   info       projection diagnostics.
%
% The implementation uses the exact two-column least-squares projector at
% every Fourier mode. For the supplied real polarization vectors, p is
% orthogonal to i(p x kappa_l), so the Gram matrix is diagonal up to roundoff.

if nargin < 3 || isempty(use_f), use_f = true; end
if nargin < 4 || isempty(relaxation), relaxation = 1; end
assert(ndims(J)==4 && size(J,4)==3, ...
    'J must be n-by-n-by-n-by-3.');
assert(relaxation>=0 && relaxation<=1, ...
    'relaxation must be in [0,1].');

n = size(J,1);
sz=size(J);
assert(all(sz(1:3)==n),'Coefficient volumes must be cubic.');
N = double(D.N);
assert(n==2*N+1,'Coefficient-grid size does not match D.N.');
a = double(D.a);
p = reshape(double(D.p),1,3);
scale = 2*pi/a;

% Match maxwell_current_coefficients.m and MATLAB meshgrid ordering.
[I1,I2,I3] = meshgrid(-N:N,-N:N,-N:N);
b1 = 1i*scale*(p(2)*I3 - p(3)*I2);
b2 = 1i*scale*(p(3)*I1 - p(1)*I3);
b3 = 1i*scale*(p(1)*I2 - p(2)*I1);

j1 = J(:,:,:,1);
j2 = J(:,:,:,2);
j3 = J(:,:,:,3);

aa = sum(abs(p).^2);
bb = abs(b1).^2 + abs(b2).^2 + abs(b3).^2;
ab = conj(p(1))*b1 + conj(p(2))*b2 + conj(p(3))*b3;
r1 = conj(p(1))*j1 + conj(p(2))*j2 + conj(p(3))*j3;
r2 = conj(b1).*j1 + conj(b2).*j2 + conj(b3).*j3;

f_cube = complex(zeros(n,n,n));
g_cube = complex(zeros(n,n,n));

tol = 100*eps(max([aa,max(bb(:)),1]));
if use_f
    det_gram = aa*bb - abs(ab).^2;
    valid = det_gram > tol;
    f_cube(valid) = (bb(valid).*r1(valid) - ab(valid).*r2(valid)) ./ ...
        det_gram(valid);
    g_cube(valid) = (-conj(ab(valid)).*r1(valid) + aa*r2(valid)) ./ ...
        det_gram(valid);

    % At zero frequency b=0, only the component parallel to p is identifiable.
    zero_b = ~valid;
    f_cube(zero_b) = r1(zero_b)/aa;
    g_cube(zero_b) = 0;
else
    valid = bb > tol;
    g_cube(valid) = r2(valid)./bb(valid);
    f_cube(:) = 0;
end

J_exact = maxwell_current_coefficients(f_cube,g_cube,D);
J_projected = (1-relaxation)*J + relaxation*J_exact;

denominator = max(norm(J(:)),eps);
info.use_f = logical(use_f);
info.relaxation = relaxation;
info.relative_change = norm(J_projected(:)-J(:))/denominator;
info.input_model_residual = norm(J(:)-J_exact(:))/denominator;
info.output_model_residual = maxwell_model_residual(J_projected,D,use_f);
info.max_p_b_inner_product = max(abs(ab(:)));
end
