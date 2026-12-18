function value = maxwell_model_residual(J,D,use_f)
%MAXWELL_MODEL_RESIDUAL Relative distance to the Maxwell source subspace.
[J_model,~,~,~] = project_maxwell_model_no_recursion(J,D,use_f);
value = norm(J(:)-J_model(:))/max(norm(J(:)),eps);
end

function [J_model,f_cube,g_cube,info] = ...
    project_maxwell_model_no_recursion(J,D,use_f)
% Internal exact projection without calling maxwell_model_residual.
n=size(J,1);
N=double(D.N);
a=double(D.a);
p=reshape(double(D.p),1,3);
scale=2*pi/a;
[I1,I2,I3]=meshgrid(-N:N,-N:N,-N:N);
b1=1i*scale*(p(2)*I3-p(3)*I2);
b2=1i*scale*(p(3)*I1-p(1)*I3);
b3=1i*scale*(p(1)*I2-p(2)*I1);
j1=J(:,:,:,1); j2=J(:,:,:,2); j3=J(:,:,:,3);
aa=sum(abs(p).^2);
bb=abs(b1).^2+abs(b2).^2+abs(b3).^2;
ab=conj(p(1))*b1+conj(p(2))*b2+conj(p(3))*b3;
r1=conj(p(1))*j1+conj(p(2))*j2+conj(p(3))*j3;
r2=conj(b1).*j1+conj(b2).*j2+conj(b3).*j3;
f_cube=complex(zeros(n,n,n)); g_cube=complex(zeros(n,n,n));
tol=100*eps(max([aa,max(bb(:)),1]));
if use_f
    det_gram=aa*bb-abs(ab).^2;
    valid=det_gram>tol;
    f_cube(valid)=(bb(valid).*r1(valid)-ab(valid).*r2(valid))./det_gram(valid);
    g_cube(valid)=(-conj(ab(valid)).*r1(valid)+aa*r2(valid))./det_gram(valid);
    zero_b=~valid;
    f_cube(zero_b)=r1(zero_b)/aa;
else
    valid=bb>tol;
    g_cube(valid)=r2(valid)./bb(valid);
end
J_model=maxwell_current_coefficients(f_cube,g_cube,D);
info=struct();
end
