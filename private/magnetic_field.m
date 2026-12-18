function h=magnetic_field(X,D,idx)
flat=reshape(X,[],3);
h=(1i*double(D.k(:))*double(D.a)^3/(4*pi)).*cross(D.x_hat,flat(idx,:),2);
end
