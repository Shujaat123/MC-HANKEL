function validate_model_projection
%VALIDATE_MODEL_PROJECTION Numerical unit tests for the Maxwell projector.
root_dir=fileparts(mfilename('fullpath'));
sources=source_registry_model_consistent(root_dir);

fprintf('Validating Maxwell model projection...\n');
for s=1:numel(sources)
    source=sources(s);
    D=load(source.data_file);
    [f,g]=maxwell_fg_coefficients(D.H_inf,D);
    n=2*double(D.N)+1;
    center=double(D.N)+1;
    origin=sub2ind([n n n],center,center,center);
    if ~source.use_f
        f(:)=0;
    else
        p=reshape(double(D.p),1,3);
        f_exact=D.J_exact*p.'/sum(p.^2);
        f(origin)=mean(f_exact);
    end
    g(origin)=0;
    J=maxwell_current_coefficients(f,g,D);

    [P,~,~,info1]=project_maxwell_model(J,D,source.use_f,1);
    [PP,~,~,info2]=project_maxwell_model(P,D,source.use_f,1);
    exact_error=norm(P(:)-J(:))/max(norm(J(:)),eps);
    idempotence_error=norm(PP(:)-P(:))/max(norm(P(:)),eps);

    rng(100+s,'twister');
    perturbation=randn(size(J))+1i*randn(size(J));
    J_bad=J+0.05*norm(J(:))/norm(perturbation(:))*perturbation;
    before=maxwell_model_residual(J_bad,D,source.use_f);
    J_fixed=project_maxwell_model(J_bad,D,source.use_f,1);
    after=maxwell_model_residual(J_fixed,D,source.use_f);

    fprintf('%s: exact %.3e, idempotence %.3e, residual %.3e -> %.3e\n', ...
        source.id,exact_error,idempotence_error,before,after);
    assert(exact_error<1e-10,'Exact model vector was changed for %s.',source.id);
    assert(idempotence_error<1e-10,'Projector is not idempotent for %s.',source.id);
    assert(after<1e-10,'Projection did not enforce the model for %s.',source.id);
    assert(info1.max_p_b_inner_product<1e-9, ...
        'Unexpected loss of p/b orthogonality for %s.',source.id);
end
fprintf('All projection tests passed.\n');
end
