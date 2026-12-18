function X = dehankelize3d(H, n, p)
%DEHANKELIZE3D Adjoint averaging of overlapping entries in a 3D Hankel matrix.
out = n - p + 1;
X = complex(zeros(n,n,n));
weight = zeros(n,n,n);
q = 1;
for a = 0:p-1
    for b = 0:p-1
        for c = 0:p-1
            block = reshape(H(:,q), [out,out,out]);
            X(1+a:out+a, 1+b:out+b, 1+c:out+c) = ...
                X(1+a:out+a, 1+b:out+b, 1+c:out+c) + block;
            weight(1+a:out+a, 1+b:out+b, 1+c:out+c) = ...
                weight(1+a:out+a, 1+b:out+b, 1+c:out+c) + 1;
            q = q + 1;
        end
    end
end
X = X ./ weight;
end
