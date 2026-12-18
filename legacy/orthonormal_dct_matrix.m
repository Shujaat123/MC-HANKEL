function D = orthonormal_dct_matrix(n)
%ORTHONORMAL_DCT_MATRIX Toolbox-free orthonormal DCT-II matrix.
D = zeros(n,n);
for k = 0:n-1
    if k == 0
        alpha = sqrt(1/n);
    else
        alpha = sqrt(2/n);
    end
    for m = 0:n-1
        D(k+1,m+1) = alpha*cos(pi*(2*m+1)*k/(2*n));
    end
end
end
