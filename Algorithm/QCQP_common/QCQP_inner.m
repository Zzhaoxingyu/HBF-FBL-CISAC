function result=QCQP_inner(F,model,sys,alg,al)
if nargin<5, al=[]; end
audit=Check_FDBF(F,model,sys);
if isempty(al)
    assert(audit.feasible,'A matching feasible full-digital initial point is required.');
end
timer=tic;
ctx=QCQP_context(model,sys);
[U,eigenvalues]=eig(ctx.W*ctx.W','vector');
eigenvalues=max(real(eigenvalues),0);
rate=zeros(1,alg.SCA.maxOuterIter+1);
time=zeros(size(rate)); violation=zeros(size(rate));
rate(1)=audit.CSR; violation(1)=audit.maximumViolation;
stopReason='iteration_limit'; accepted=0; admmIterations=0;
objective=@(F,csr) -csr;
if ~isempty(al)
    objective=@(F,csr) -csr+norm(F-al.target,'fro')^2/(2*al.rho);
end
previous=objective(F,audit.CSR);
for outer=1:alg.SCA.maxOuterIter
    s=QCQP_surrogate(ctx,F,U,eigenvalues,al);
    [candidate,info]=QCQP_ADMM(s,F,alg.ADMM,timer,alg.SCA.maxTime);
    admmIterations=admmIterations+info.iterations;
    if ~info.converged
        stopReason=info.stopReason; break;
    end
    F=candidate; audit=Check_FDBF(F,model,sys); accepted=accepted+1;
    rate(accepted+1)=audit.CSR; time(accepted+1)=toc(timer);
    violation(accepted+1)=audit.maximumViolation;
    current=objective(F,audit.CSR);
    change=abs((current-previous)/previous);
    previous=current;
    if isempty(al) && (outer==1 || mod(outer,100)==0 || change<=alg.SCA.rateTolerance)
        fprintf('FDBF-QCQP SCA=%d CSR=%.6f change=%.3e ADMM=%d time=%.2f s\n', ...
            outer,audit.CSR,change,info.iterations,time(accepted+1));
    end
    if change<=alg.SCA.rateTolerance
        stopReason='relative_rate_tolerance';
        if ~isempty(al), stopReason='relative_objective_tolerance'; end
        break;
    end
    if toc(timer)>=alg.SCA.maxTime, stopReason='time_limit'; break; end
end
result=struct('F',F,'audit',audit,'wallSeconds',toc(timer), ...
    'rate',rate(1:accepted+1),'timeHistory',time(1:accepted+1), ...
    'violationHistory',violation(1:accepted+1),'scaIterations',accepted, ...
    'admmIterations',admmIterations,'lastADMM',info, ...
    'stopReason',stopReason);
result.converged=ismember(stopReason,{'relative_rate_tolerance','relative_objective_tolerance'});
result.feasibleHistory=result.violationHistory<=audit.tolerance;
end
