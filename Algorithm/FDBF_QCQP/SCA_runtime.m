function result=SCA_runtime(initial,model,sys,alg,method)
ctx=QCQP_context(model,sys);
[U,d]=eig(ctx.W*ctx.W','vector'); d=max(real(d),0);
F=initial;
[~,csr]=Rate_FDBF_compute(F,model.H,sys.K,model.Qinv,sys.L);
result=struct('method',method,'system',sys,'algorithm',alg,'initial',initial, ...
    'time',0,'CSR',csr,'F',F,'stopReason','time_limit');
timer=tic;
for iteration=1:alg.SCA.maxOuterIter
    if toc(timer)>=alg.SCA.maxTime, break; end
    s=QCQP_surrogate(ctx,F,U,d,[]);
    if strcmp(method,'ADMM')
        [candidate,info]=QCQP_ADMM(s,F,alg.ADMM,timer,Inf);
        if ~info.converged, result.stopReason=info.stopReason; break; end
    else
        candidate=QCQP_MOSEK(s,F);
    end
    [~,csr]=Rate_FDBF_compute(candidate,model.H,sys.K,model.Qinv,sys.L);
    elapsed=toc(timer);
    if elapsed>alg.SCA.maxTime, break; end
    change=abs(csr-result.CSR(end))/abs(result.CSR(end));
    F=candidate; result.time(end+1)=elapsed; result.CSR(end+1)=csr;
    if change<=alg.SCA.rateTolerance
        result.stopReason='sca_rate_tolerance'; break;
    end
    if iteration==alg.SCA.maxOuterIter, result.stopReason='sca_iteration_limit'; end
end
result.wallSeconds=toc(timer); result.F=F;
result.audit=Check_FDBF(F,model,sys);
fprintf('%s: CSR %.9f; time %.3f s; stop %s\n', ...
    method,result.CSR(end),result.time(end),result.stopReason);
end
