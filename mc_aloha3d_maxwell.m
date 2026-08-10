function [X,info] = mc_aloha3d_maxwell(measured,mask,D,use_f,patch_size, ...
    rank_est,mu,num_iter,tolerance,data_weight,model_relaxation)
%MC_ALOHA3D_MAXWELL Model-consistent joint 3D structured-Hankel completion.
%
% The algorithm alternates among:
%   1) joint vector-current Hankel low-rank factorization;
%   2) exact Maxwell-model projection J=M_p(f,g);
%   3) real-source conjugate-symmetry projection;
%   4) measured-data consistency.
%
% This differs from standard joint 3D ALOHA, which imposes only the
% low-rank Hankel and measured-data constraints.

if nargin<9 || isempty(tolerance), tolerance=0; end
if nargin<10 || isempty(data_weight), data_weight=1; end
if nargin<11 || isempty(model_relaxation), model_relaxation=1; end

assert(ndims(measured)==4 && size(measured,4)==3, ...
    'measured must be n-by-n-by-n-by-3.');
assert(isequal(size(mask),size(measured(:,:,:,1))),'Mask size mismatch.');
assert(mod(patch_size,2)==1,'patch_size must be odd.');
assert(data_weight>0 && data_weight<=1,'data_weight must be in (0,1].');
assert(model_relaxation>=0 && model_relaxation<=1, ...
    'model_relaxation must be in [0,1].');

n=size(measured,1);
num_channels=3;
block_width=patch_size^3;
mask4=repmat(mask,[1 1 1 num_channels]);

% Project noisy observed vectors onto the admissible source subspace before
% they are used for data consistency. This prevents hard consistency from
% reintroducing a source component that violates the assumed Maxwell model.
[Y_model,~,~,initial_projection]= ...
    project_maxwell_model(measured,D,use_f,1);
Y_model=symmetrize_fourier_volume(Y_model);

observed=abs(Y_model(mask4));
data_scale=max(observed(:));
if isempty(data_scale) || data_scale<=eps, data_scale=1; end
Y=Y_model/data_scale;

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
model_before_history=zeros(num_iter,1);
model_after_history=zeros(num_iter,1);
data_history=zeros(num_iter,1);
X=Y;
X_previous=X;
iterations_used=num_iter;

for iter=1:num_iter
    factorized=U*V'-Lambda;
    candidate=complex(zeros(size(X)));
    for channel=1:num_channels
        columns=(channel-1)*block_width+(1:block_width);
        candidate(:,:,:,channel)= ...
            dehankelize3d(factorized(:,columns),n,patch_size);
    end

    model_before_history(iter)=maxwell_model_residual(candidate,D,use_f);
    [candidate,~,~,projection_info]= ...
        project_maxwell_model(candidate,D,use_f,model_relaxation);
    candidate=symmetrize_fourier_volume(candidate);

    % Because both candidate and Y lie in the same linear Maxwell subspace,
    % their convex blend remains model-consistent.
    for channel=1:num_channels
        current=candidate(:,:,:,channel);
        observed_channel=Y(:,:,:,channel);
        current(mask)=data_weight*observed_channel(mask)+ ...
            (1-data_weight)*current(mask);
        X(:,:,:,channel)=current;
    end
    X=symmetrize_fourier_volume(X);
    model_after_history(iter)=maxwell_model_residual(X,D,use_f);
    data_history(iter)=norm(X(mask4)-Y(mask4))/max(norm(Y(mask4)),eps);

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

% Final low-rank estimate followed by all physical constraints.
factorized=U*V'-Lambda;
for channel=1:num_channels
    columns=(channel-1)*block_width+(1:block_width);
    X(:,:,:,channel)=dehankelize3d(factorized(:,columns),n,patch_size);
end
[X,f_cube,g_cube,final_projection]= ...
    project_maxwell_model(X,D,use_f,model_relaxation);
X=symmetrize_fourier_volume(X);
for channel=1:num_channels
    current=X(:,:,:,channel);
    observed_channel=Y(:,:,:,channel);
    current(mask)=data_weight*observed_channel(mask)+ ...
        (1-data_weight)*current(mask);
    X(:,:,:,channel)=current;
end
X=symmetrize_fourier_volume(X);
X=X*data_scale;
f_cube=f_cube*data_scale;
g_cube=g_cube*data_scale;

info.rank=r;
info.iterations=iterations_used;
info.data_weight=data_weight;
info.model_relaxation=model_relaxation;
info.use_f=logical(use_f);
info.initial_projection=initial_projection;
info.final_projection=final_projection;
info.primal_residual=primal_history(1:iterations_used);
info.relative_change=change_history(1:iterations_used);
info.model_residual_before=model_before_history(1:iterations_used);
info.model_residual_after=model_after_history(1:iterations_used);
info.data_residual=data_history(1:iterations_used);
info.final_model_residual=maxwell_model_residual(X,D,use_f);
info.f_cube=f_cube;
info.g_cube=g_cube;
end
