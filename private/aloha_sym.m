function [X, info] = aloha_sym(measured, mask, patch_size, ...
    rank_est, mu, num_iter, tolerance, data_weight)
%ALOHA3D_JOINT_ADMM Joint 3D structured-Hankel completion for vector data.
%
% measured is n-by-n-by-n-by-C. A single low-rank factorization is fitted
% to [H(X1),H(X2),...,H(XC)], exploiting common spatial support across the
% electromagnetic current components.
%
% data_weight controls noisy data consistency:
%   1.0  hard consistency (recommended for clean data)
%   <1   convex blend of measured and model-predicted observed samples.

if nargin < 7 || isempty(tolerance), tolerance = 0; end
if nargin < 8 || isempty(data_weight), data_weight = 1; end
assert(ndims(measured)==4,'measured must be n-by-n-by-n-by-C.');
assert(isequal(size(measured,1),size(measured,2),size(measured,3)), ...
    'Only cubic coefficient volumes are supported.');
assert(isequal(size(mask),size(measured(:,:,:,1))),'Mask size mismatch.');
assert(mod(patch_size,2)==1,'patch_size must be odd.');
assert(data_weight>0 && data_weight<=1,'data_weight must be in (0,1].');

n=size(measured,1);
num_channels=size(measured,4);
block_width=patch_size^3;
mask4=repmat(mask,[1 1 1 num_channels]);
observed=abs(measured(mask4));
data_scale=max(observed(:));
if isempty(data_scale) || data_scale<=eps, data_scale=1; end
Y=measured/data_scale;

H0=[];
for channel=1:num_channels
    H0=[H0,hankelize3d(Y(:,:,:,channel),patch_size)]; %#ok<AGROW>
end
[Us,Ss,Vs]=svd(H0,'econ');
r=min([rank_est,size(Us,2),size(Vs,2)]);
s=max(real(diag(Ss(1:r,1:r))),0);
root_s=diag(sqrt(s));
U=Us(:,1:r)*root_s;
V=Vs(:,1:r)*root_s;
Lambda=complex(zeros(size(H0)));
I=eye(r);

primal_history=zeros(num_iter,1);
change_history=zeros(num_iter,1);
X=complex(zeros(size(Y)));
X_previous=X;
iterations_used=num_iter;

for iter=1:num_iter
    factorized=U*V'-Lambda;
    for channel=1:num_channels
        columns=(channel-1)*block_width+(1:block_width);
        current=dehankelize3d(factorized(:,columns),n,patch_size);
        observed_channel=Y(:,:,:,channel);
        current(mask)=data_weight*observed_channel(mask)+ ...
            (1-data_weight)*current(mask);
        X(:,:,:,channel)=current;
    end

    X=symmetrize_fourier_volume(X);
    Hx=[];
    for channel=1:num_channels
        Hx=[Hx,hankelize3d(X(:,:,:,channel),patch_size)]; %#ok<AGROW>
    end

    U=mu*(Hx+Lambda)*V/(I+mu*(V'*V));
    V=mu*(Hx+Lambda)'*U/(I+mu*(U'*U));
    residual=Hx-U*V';
    Lambda=residual+Lambda;

    primal_history(iter)=norm(residual,'fro')/max(norm(Hx,'fro'),eps);
    change_history(iter)=norm(X(:)-X_previous(:))/max(norm(X_previous(:)),eps);
    X_previous=X;

    if tolerance>0 && iter>=8 && primal_history(iter)<tolerance && ...
            change_history(iter)<tolerance
        iterations_used=iter;
        break;
    end
end

factorized=U*V'-Lambda;
for channel=1:num_channels
    columns=(channel-1)*block_width+(1:block_width);
    current=dehankelize3d(factorized(:,columns),n,patch_size);
    observed_channel=Y(:,:,:,channel);
    current(mask)=data_weight*observed_channel(mask)+ ...
        (1-data_weight)*current(mask);
    X(:,:,:,channel)=current;
end
X=symmetrize_fourier_volume(X);
X=X*data_scale;

info.rank=r;
info.iterations=iterations_used;
info.data_weight=data_weight;
info.primal_residual=primal_history(1:iterations_used);
info.relative_change=change_history(1:iterations_used);
end
