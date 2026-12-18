function block=run_case(b,j,t,snr,rate,variant)
% One unit of work. Only acquisition generation, scoring and the explicitly
% named oracle control have access to the unobserved data.
D=b.D; n=b.n; idx=b.idx; o=b.o; ref=b.ref; A=b.A; field=b.field;
p=b.p; q=cross(p,[0 0 1]); q=q/norm(q);
angle=0; beta=0;
if strcmp(variant,'rotation')
    angle=5; D.p=p*cosd(angle)+q*sind(angle);
elseif strcmp(variant,'extra_current')
    beta=.1;
    [x,y,z]=meshgrid(-10:10);
    bump=exp(-.08*(x.^2+y.^2+z.^2)-2i*pi*(.16*x-.09*y+.12*z));
    extra=bump.*reshape(q,1,1,1,3);
    extra=extra-project_maxwell_model(extra,D,true,1);
    extra(11,11,11,:)=0;
    extra=extra*(beta*norm(ref(:))/norm(extra(:)));
    ref=ref+extra;
    field=field+magnetic_field(extra,D,idx);
    [~,A]=reconstruct_current_from_fourier(ref,D,101);
end
floorRel=maxwell_model_residual(ref,D,b.mixed);
maskSeed=20260730+100000*j+1000*t;
if strcmp(variant,'variable')
    [x,y,z]=meshgrid(-10:10);
    weights=1./(1+(x.^2+y.^2+z.^2)/16);
    rng(maskSeed,'twister');
    count=(n^3-1)/2;
    keys=-log(max(rand(count,1),realmin))./reshape(weights(1:count),[],1);
    [~,order]=sort(keys);
    ids=order(1:round(count*rate/100));
    train=false(n,n,n); train(ids)=true; train(n^3+1-ids)=true;
else
    [masks,~]=make_nested_symmetric_masks(n,[.3 .4 .5],maskSeed);
    train=masks{find([30 40 50]==rate,1)};
end
train(o)=false; take=train(idx);
assert(nnz(take)==round((n^3-1)*rate/100));
assert(isequal(train,flip(flip(flip(train,1),2),3)));
h=complex(zeros(size(field))); h(take,:)=field(take,:);
sd=0; noiseSeed=NaN;
if isfinite(snr)
    noiseSeed=20260730+1000000*j+10000*t+snr;
    rng(noiseSeed,'twister');
    z=(randn(size(h))+1i*randn(size(h)))/sqrt(2);
    v=h(take,:); sd=sqrt(mean(abs(v(:)).^2)*10^(-snr/10));
    h(take,:)=v+sd*z(take,:);
end
assert(~any(any(h(~take,:))) && ~train(o));
epsf=1/sqrt(1+10^(snr/10)); alpha=max(.65,1-epsf);
ticPre=tic;
[f,g]=maxwell_fg_coefficients(h,D);
f=symmetrize_fourier_volume(f); g=symmetrize_fourier_volume(g);
f(~train)=0; g(~train)=0;
pilotSec=0;
if b.mixed
    timer=tic;
    pilot=scalar_pilot(f,train,3,12,10,30,0,alpha);
    pilotSec=toc(timer);
    f(o)=real(pilot(o));
elseif isinf(snr)
    f(:)=0;
end
estimated=real(f(o));
mask=train; mask(o)=true;
Y=maxwell_current_coefficients(f,g,D);
prepSec=toc(ticPre);
names={'sub','L1','ALOHA','MC','initial_final','final_only','scalar_independent'};
if strcmp(variant,'matched')
    names=[names,{'sym_only','initial_only','iter_only','iter_final', ...
        'gamma_025','gamma_050','gamma_075','no_sym_MC'}];
    if b.mixed, names=[names,{'scalar_joint','MC_zero','MC_oracle'}]; end
elseif strcmp(variant,'dc')
    names={'MC','MC_zero','MC_oracle'};
elseif ~strcmp(variant,'benchmark')
    names={'ALOHA','MC','initial_final','final_only','scalar_independent','scalar_joint'};
end
saveSpectrum=t==1 && strcmp(variant,'benchmark');
snap=[];
if saveSpectrum
    snap=struct('source',sprintf('J%d',j),'trial',t,'snr',snr,'rate',rate/100, ...
        'N',D.N,'a',D.a,'p',D.p,'truth',ref,'train',train,'dc_input',estimated);
end
source="J"+string(j);
rows=cell(numel(names),1); history=[];
for k=1:numel(names)
    method=names{k}; dcValue=estimated;
    % The only privileged solve is isolated from the primary benchmark.
    if strcmp(method,'MC_zero'), dcValue=0; end
    if strcmp(method,'MC_oracle'), dcValue=b.dc; end
    ticSolve=tic;
    X=solve_one(method,Y,f,g,mask,D,b.mixed,b.rank,alpha,epsf,dcValue,o);
    X=symmetrize_fourier_volume(X);
    solverSec=toc(ticSolve);
    if saveSpectrum, snap.(method)=X; end
    ticSynth=tic;
    [~,V]=reconstruct_current_from_fourier(X,D,101);
    synthSec=toc(ticSynth);
    met=volume_metrics_3d(A,V,5);
    pred=magnetic_field(X,D,idx);
    held=norm(pred(~take,:)-field(~take,:),'fro')/norm(field(~take,:),'fro');
    vec=norm(X(:)-ref(:))/norm(ref(:));
    model=maxwell_model_residual(X,D,b.mixed);
    flat=reshape(X,[],3); pa=reshape(double(D.p),1,3);
    dcOut=real(flat(o,:)*pa.')/sum(pa.^2);
    scores=[vec held met.PSNR3D met.SSIM3D met.RelL2 met.Dice25 met.Dice55];
    assert(all(isfinite(scores)),'Nonfinite output from %s.',method);
    if strcmp(method,'sub'), assert(abs(held-1)<1e-10); end
    if strcmp(method,'MC')
        assert(model<1e-9 && vec+1e-10>=floorRel,'Model projection consistency failed.');
        if strcmp(variant,'matched')
            % Collect extra diagnostics separately so solver timing is comparable.
            [test,history]=stage_solver(Y,mask,D,b.mixed,b.rank,alpha,[1 1 1 1],true);
            delta=norm(test(:)-X(:))/max(norm(X(:)),eps);
            assert(delta<1e-6,'MC history solver and primary solver disagree (relative difference %g).',delta);
            history.Source=repmat(source,height(history),1);
            history.Trial=repmat(t,height(history),1);
            history.SNR=repmat(snr,height(history),1);
            history.Rate=repmat(rate/100,height(history),1);
            history.SolverDifference=repmat(delta,height(history),1);
        end
    end
    rows{k}={source,t,snr,rate/100,string(method),dcValue,b.dc,vec,held, ...
        met.PSNR3D,met.SSIM3D,met.RelL2,met.Dice25,met.Dice55,string(variant), ...
        estimated,dcOut,angle,beta,floorRel,model,nnz(take),nnz(~take), ...
        maskSeed,noiseSeed,sd,alpha,prepSec,pilotSec,solverSec,synthSec, ...
        prepSec+solverSec+synthSec};
end
T=cell2table(vertcat(rows{:}),'VariableNames',{'Source','Trial','SNR','Rate', ...
    'Method','DCinput','DCreference','VectorRel','HeldRel','PSNR','SSIM', ...
    'MagRel','Dice25','Dice55','Variant','DCestimate','DCoutput','AngleDeg', ...
    'ExtraFraction','ModelFloor','ModelResidual','Acquired','HeldOut', ...
    'MaskSeed','NoiseSeed','Sigma','Alpha','PrepSec','PilotSec','SolverSec', ...
    'SynthesisSec','TotalSec'});
T.Source=string(T.Source); T.Method=string(T.Method); T.Variant=string(T.Variant);
block=struct('trials',T,'history',history,'snapshot',snap);
end

function X=solve_one(method,Y,f,g,mask,D,mixed,r,alpha,epsf,dc,o)
switch method
    case 'sub'
        X=Y;
    case 'L1'
        F=zeros(size(f));
        if mixed, F=l1cs_dct3_admm(f,mask,20,800,epsf,1e-6); end
        G=l1cs_dct3_admm(g,mask,20,800,epsf,1e-6);
        X=maxwell_current_coefficients(F,G,D);
    case 'ALOHA'
        X=aloha3d_joint_admm(Y,mask,3,r,10,30,0,alpha);
    case {'MC','MC_zero','MC_oracle'}
        if ~strcmp(method,'MC')
            f(o)=dc;
            Y=maxwell_current_coefficients(f,g,D);
        end
        X=mc_aloha3d_maxwell(Y,mask,D,mixed,3,r,10,30,0,alpha,1);
    case {'initial_final','final_only'}
        if strcmp(method,'initial_final')
            Y=project_maxwell_model(Y,D,mixed,1);
        end
        X=aloha_sym(Y,mask,3,r,10,30,0,alpha);
        X=project_maxwell_model(X,D,mixed,1);
    case 'scalar_independent'
        F=zeros(size(f));
        if mixed, F=scalar_pilot(f,mask,3,12,10,30,0,alpha); end
        G=scalar_pilot(g,mask,3,12,10,30,0,alpha);
        X=maxwell_current_coefficients(F,G,D);
    case 'scalar_joint'
        sf=max(max(abs(f(:))),1e-15); sg=max(max(abs(g(:))),1e-15);
        Z=aloha_sym(cat(4,f/sf,g/sg),mask,3,r,10,30,0,alpha);
        X=maxwell_current_coefficients(Z(:,:,:,1)*sf,Z(:,:,:,2)*sg,D);
    otherwise
        % [input projection, internal gamma, exact output projection, symmetry]
        switch method
            case 'sym_only',     flags=[0 0 0 1];
            case 'initial_only', flags=[1 0 0 1];
            case 'iter_only',    flags=[0 1 0 1];
            case 'iter_final',   flags=[0 1 1 1];
            case 'gamma_025',    flags=[1 .25 1 1];
            case 'gamma_050',    flags=[1 .50 1 1];
            case 'gamma_075',    flags=[1 .75 1 1];
            case 'no_sym_MC',    flags=[1 1 1 0];
            otherwise, error('Unknown method %s',method);
        end
        X=stage_solver(Y,mask,D,mixed,r,alpha,flags,false);
end
end
