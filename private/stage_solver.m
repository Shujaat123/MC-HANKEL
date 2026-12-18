function [X,history]=stage_solver(Y,mask,D,mixed,r,alpha,flags,logHistory)
% Flags independently control projected input/target, gamma, final P and C.
% Full MC logging follows the production update order, including the extra
% fold after iteration 30. We never include this logging in solver timings.
n=size(Y,1); mu=10; K=30; m4=repmat(mask,[1 1 1 3]);
if flags(1), Y=project_maxwell_model(Y,D,mixed,1); end
if flags(4), Y=symmetrize_fourier_volume(Y); end
scale=max(abs(Y(m4))); if scale<=eps, scale=1; end
Y=Y/scale;
[Us,Ss,Vs]=svd(lift(Y),'econ');
root=diag(sqrt(max(real(diag(Ss(1:r,1:r))),0)));
U=Us(:,1:r)*root; V=Vs(:,1:r)*root;
Lambda=complex(zeros(size(Us))); I=eye(r);
history=[];
if logHistory
    w=conv(ones(n-2,1),ones(3,1));
    W=repmat(reshape(w,[],1,1).*reshape(w,1,[],1).*reshape(w,1,1,[]),[1 1 1 3]);
    logdata=zeros(K,6);
end
for it=1:K
    Z=U*V';
    X=fold(Z-Lambda,n);
    if flags(2)>0, X=project_maxwell_model(X,D,mixed,flags(2)); end
    if flags(4), X=symmetrize_fourier_volume(X); end
    X(m4)=alpha*Y(m4)+(1-alpha)*X(m4);
    if flags(4), X=symmetrize_fourier_volume(X); end
    A=lift(X);
    U=mu*(A+Lambda)*V/(I+mu*(V'*V));
    V=mu*(A+Lambda)'*U/(I+mu*(U'*U));
    next=U*V'; R=A-next; Lambda=R+Lambda;
    if logHistory
        obj=(norm(U,'fro')^2+norm(V,'fro')^2)/2;
        err=X(m4)-Y(m4);
        if alpha<1
            obj=obj+mu*alpha/(2*(1-alpha))*sum(W(m4).*abs(err).^2);
        end
        dual=mu.*W.*fold(next-Z,n);
        logdata(it,:)=[it obj norm(R,'fro') norm(dual(:)) norm(err) scale];
    end
end
X=fold(U*V'-Lambda,n);
if logHistory
    X=project_maxwell_model(X,D,mixed,1);
end
if flags(4), X=symmetrize_fourier_volume(X); end
X(m4)=alpha*Y(m4)+(1-alpha)*X(m4);
if flags(4), X=symmetrize_fourier_volume(X); end
if flags(3) && ~logHistory
    X=project_maxwell_model(X,D,mixed,1);
end
X=X*scale;
if logHistory
    history=array2table(logdata,'VariableNames', ...
        {'Iteration','Objective','Primal','Dual','DataResidual','Scale'});
end
end

function Z=lift(X)
Z=[hankelize3d(X(:,:,:,1),3),hankelize3d(X(:,:,:,2),3),hankelize3d(X(:,:,:,3),3)];
end

function X=fold(Z,n)
X=complex(zeros(n,n,n,3));
for c=1:3
    X(:,:,:,c)=dehankelize3d(Z(:,(c-1)*27+(1:27)),n,3);
end
end
