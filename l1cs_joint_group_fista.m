function [recovered,info] = l1cs_joint_group_fista(measured,mask, ...
    lambda_fraction,max_iter,tolerance,min_iter)
%L1CS_JOINT_GROUP_FISTA Joint spatial-domain group-L1 CS baseline.
%
% Solves
%
%   min_J 0.5 ||P_Omega F(J)-Y||_F^2 + lambda sum_x ||J(x)||_2,
%
% where F is the unitary centered 3D DFT and the l2 norm couples the three
% vector-current components at each spatial location. This is a stronger
% and fairer optional baseline because, like joint ALOHA, it exploits the
% common spatial support of J1, J2, and J3.
%
% measured is n-by-n-by-n-by-3 and contains zero at unmeasured positions.
% lambda is selected as lambda_fraction*lambda_max. A useful fixed range is
% 0.005--0.02; the package default is 0.01.

if nargin<6 || isempty(min_iter), min_iter=50; end
if nargin<5 || isempty(tolerance), tolerance=1e-6; end
assert(ndims(measured)==4 && size(measured,4)==3, ...
    'measured must be n-by-n-by-n-by-3.');
assert(isequal(size(mask),size(measured(:,:,:,1))), 'Mask size mismatch.');
assert(lambda_fraction>0, 'lambda_fraction must be positive.');

n=size(measured,1);
assert(isequal(size(measured,1),size(measured,2),size(measured,3)), ...
    'Only cubic coefficient volumes are supported.');
num_channels=size(measured,4);
mask4=repmat(mask,[1 1 1 num_channels]);
observed=measured(mask4);

if isempty(observed)
    recovered=complex(zeros(size(measured)));
    info=struct('iterations',0,'data_scale',0,'lambda',0, ...
        'lambda_fraction',lambda_fraction,'relative_change',[],'objective',[]);
    return;
end

data_scale=norm(observed)/sqrt(numel(observed));
if ~isfinite(data_scale) || data_scale<=eps
    recovered=complex(zeros(size(measured)));
    info=struct('iterations',0,'data_scale',data_scale,'lambda',0, ...
        'lambda_fraction',lambda_fraction,'relative_change',[],'objective',[]);
    return;
end

Y=measured/data_scale;
Yzero=complex(zeros(size(Y)));
Yzero(mask4)=Y(mask4);

% Adjoint initialization and lambda_max for the group-l1 regularizer.
x=centered_ifft3_unitary(Yzero);
z=x;
t=1;
adjoint_data=x;
group_norm=sqrt(sum(abs(adjoint_data).^2,4));
lambda_max=max(group_norm(:));
lambda=lambda_fraction*lambda_max;

relative_change_history=nan(max_iter,1);
objective_history=nan(max_iter,1);
iterations=max_iter;

for iter=1:max_iter
    Fz=centered_fft3_unitary(z);
    residual=complex(zeros(size(Fz)));
    residual(mask4)=Fz(mask4)-Y(mask4);
    gradient=centered_ifft3_unitary(residual);

    candidate=z-gradient;  % step size 1; ||P_Omega F||_2 <= 1
    magnitude=sqrt(sum(abs(candidate).^2,4));
    shrink=max(1-lambda./max(magnitude,eps),0);
    x_new=bsxfun(@times,candidate,shrink);

    t_new=(1+sqrt(1+4*t^2))/2;
    z_new=x_new+((t-1)/t_new)*(x_new-x);

    relative_change_history(iter)=norm(x_new(:)-x(:))/max(norm(x(:)),eps);
    if mod(iter,10)==0 || iter==1
        Fx=centered_fft3_unitary(x_new);
        data_residual=Fx(mask4)-Y(mask4);
        group_penalty=sum(sqrt(sum(abs(x_new).^2,4)),'all');
        objective_history(iter)=0.5*norm(data_residual)^2+lambda*group_penalty;
    end

    x=x_new;
    z=z_new;
    t=t_new;

    if iter>=min_iter && mod(iter,10)==0 && ...
            relative_change_history(iter)<tolerance
        iterations=iter;
        break;
    end
end

recovered=centered_fft3_unitary(x)*data_scale;
info.iterations=iterations;
info.data_scale=data_scale;
info.lambda=lambda;
info.lambda_max=lambda_max;
info.lambda_fraction=lambda_fraction;
info.relative_change=relative_change_history(1:iterations);
info.objective=objective_history(1:iterations);
info.final_relative_measurement_residual= ...
    norm(recovered(mask4)-measured(mask4))/max(norm(measured(mask4)),eps);
info.active_spatial_groups=nnz(sqrt(sum(abs(x).^2,4))>1e-8);
info.active_group_fraction=info.active_spatial_groups/(n^3);
end

function spatial=centered_ifft3_unitary(coefficients)
n=size(coefficients,1);
num_channels=size(coefficients,4);
spatial=complex(zeros(size(coefficients)));
normalization=sqrt(n^3);
for c=1:num_channels
    current=coefficients(:,:,:,c);
    spatial(:,:,:,c)=fftshift(ifftn(ifftshift(current)))*normalization;
end
end

function coefficients=centered_fft3_unitary(spatial)
n=size(spatial,1);
num_channels=size(spatial,4);
coefficients=complex(zeros(size(spatial)));
normalization=sqrt(n^3);
for c=1:num_channels
    current=spatial(:,:,:,c);
    coefficients(:,:,:,c)=fftshift(fftn(ifftshift(current)))/normalization;
end
end
