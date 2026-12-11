function result=HBF_QCQP(initial,model,sys,alg)
F=initial.F; RF=initial.RF; D=initial.D;
physical=Check_HBF(RF,D,model,sys,alg.bits);
auxiliary=Check_FDBF(F,model,sys);
assert(physical.feasible && auxiliary.feasible,'A matching feasible initial point is required.');
assert(alg.PDD.rho0>0 && alg.PDD.thetaRho>0 && alg.PDD.thetaRho<1);
assert(alg.PDD.etaFactor>0 && alg.PDD.etaFactor<1);
rho=alg.PDD.rho0; Phi=alg.PDD.multiplier0*ones(size(F));
timer=tic; history=make_record(0);
innerObjectives=cell(alg.PDD.maxOuterIter,1);
stopReason='outer_iteration_limit'; scaIterations=0; admmIterations=0;
for outer=1:alg.PDD.maxOuterIter
    if outer==1
        dualThreshold=alg.PDD.eta0;
    else
        dualThreshold=alg.PDD.etaFactor*history(end).coupling;
    end
    previous=PDD_objective(F,RF,D,rho,Phi,model,sys);
    values=zeros(1,alg.PDD.maxInnerIter+1); values(1)=previous;
    completed=0; failed=false;
    for inner=1:alg.PDD.maxInnerIter
        al=struct('target',RF*D-rho*Phi,'rho',rho);
        update=QCQP_inner(F,model,sys,alg,al);
        scaIterations=scaIterations+update.scaIterations;
        admmIterations=admmIterations+update.admmIterations;
        if ~update.converged
            stopReason=['auxiliary_' update.stopReason]; failed=true; break;
        end
        F=update.F;
        RF=HBF_update_RF(F,RF,D,rho,Phi,alg.bits,alg.RF);
        D=HBF_update_D(F,RF,rho,Phi);
        current=PDD_objective(F,RF,D,rho,Phi,model,sys);
        change=HBF_relative_change(current,previous);
        values(inner+1)=current; previous=current; completed=inner;
        if change<=alg.PDD.innerTolerance, break; end
    end
    innerObjectives{outer}=values(1:completed+1);
    history(outer+1)=make_record(outer);
    coupling=history(end).coupling;
    fprintf('HBF-QCQP Nrf=%d outer=%d inner=%d CSR=%.6f h=%.3e violation=%.3e time=%.2f s\n', ...
        sys.Nrf,outer,completed,history(end).CSR,coupling,history(end).maximumViolation,toc(timer));
    if failed, break; end
    [Phi,rho]=PDD_update_dual(Phi,rho,F-RF*D,coupling,dualThreshold,alg.PDD.thetaRho);
    if coupling<=alg.PDD.couplingTolerance
        stopReason='coupling_tolerance'; break;
    end
end
result=struct('F',F,'RF',RF,'D',D,'audit',Check_HBF(RF,D,model,sys,alg.bits), ...
    'auxiliaryAudit',Check_FDBF(F,model,sys),'history',history, ...
    'wallSeconds',toc(timer),'stopReason',stopReason, ...
    'scaIterations',scaIterations,'admmIterations',admmIterations);
result.innerObjectives=innerObjectives(1:outer);
    function record=make_record(iteration)
        audit=Check_HBF(RF,D,model,sys,alg.bits);
        record=struct('iteration',iteration,'CSR',audit.CSR, ...
            'coupling',max(abs(F-RF*D),[],'all'),'maximumViolation',audit.maximumViolation);
    end
end
