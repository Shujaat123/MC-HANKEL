function b=prepare_source(S,j)
% Prepare scoring reference and acquisition geometry once per source.
D=load(S.data_file);
n=2*double(D.N)+1; c=(n+1)/2;
assert(n==21 && D.a==1);
o=sub2ind([n n n],c,c,c);
idx=sub2ind([n n n],double(D.i2(:))+c,double(D.i1(:))+c,double(D.i3(:))+c);
assert(numel(unique(idx))==n^3-1 && ~any(idx==o));
p=reshape(double(D.p),1,3);
assert(abs(norm(p)-1)<1e-10);
if j<=2
    [fr,gr]=maxwell_fg_coefficients(D.H_inf,D);
    if S.use_f
        fr(o)=mean(D.J_exact*p.')/sum(p.^2);
    else
        fr(:)=0;
    end
    field=D.H_inf;
else
    [x,y,z]=meshgrid((1:n)-c); x=x/n; y=y/n; z=z/n;
    G=@(a,b0,d,w) exp(-((x-a).^2+(y-b0).^2+(z-d).^2)/w^2);
    if j==3
        F=G(.14,.08,-.11,.10)-.65*G(-.20,-.13,.05,.13);
        G0=.04*G(-.09,.12,.13,.12);
    else
        F=double((hypot(x,y)-.22).^2+z.^2 < .075^2);
        G0=.02*G(.10,-.12,-.11,.08);
    end
    fr=fftshift(fftn(ifftshift(F)))/n^3;
    gr=fftshift(fftn(ifftshift(G0)))/n^3; gr(o)=0;
end
% Deliberately strip all field and truth arrays from solver metadata.
info=struct();
for name={'i1','i2','i3','L','a','N','k','x_hat','p'}
    info.(name{1})=D.(name{1});
end
X=symmetrize_fourier_volume(maxwell_current_coefficients(fr,gr,info));
check=magnetic_field(X,info,idx);
if j>2, field=check; end
assert(norm(check-field,'fro')<1e-5*norm(field,'fro'),'Forward consistency failed');
[~,A]=reconstruct_current_from_fourier(X,info,101);
b=struct('D',info,'n',n,'o',o,'idx',idx,'p',p,'field',field,'ref',X, ...
    'A',A,'dc',real(fr(o)),'rank',S.rank,'mixed',S.use_f);
end
