function H = hankelize3d(X, p)
%HANKELIZE3D Multi-level 3D trajectory/Hankel matrix from all p^3 patches.
n = size(X,1);
out = n - p + 1;
H = complex(zeros(out^3, p^3));
q = 1;
for a = 0:p-1
    for b = 0:p-1
        for c = 0:p-1
            block = X(1+a:out+a, 1+b:out+b, 1+c:out+c);
            H(:,q) = block(:);
            q = q + 1;
        end
    end
end
end
