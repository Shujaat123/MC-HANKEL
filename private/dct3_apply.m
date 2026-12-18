function Y = dct3_apply(X, D, inverse)
%DCT3_APPLY Apply a separable orthonormal 3D DCT or inverse DCT.
if inverse
    M = D.';
else
    M = D;
end
Y = apply_along_dimension(X, M, 1);
Y = apply_along_dimension(Y, M, 2);
Y = apply_along_dimension(Y, M, 3);
end

function Y = apply_along_dimension(X, M, dim)
order = [dim, setdiff(1:3, dim, 'stable')];
Xp = permute(X, order);
sz = size(Xp);
Yp = reshape(M * reshape(Xp, sz(1), []), sz);
Y = ipermute(Yp, order);
end
