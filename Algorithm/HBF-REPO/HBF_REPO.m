function result = HBF_REPO(initial,model,sys,alg)

RF = initial.RF; D = initial.D; F = initial.F;
assert(isinf(alg.bits) || (alg.bits>=1 && alg.bits==fix(alg.bits)));
assert(alg.PDD.rho0>0 && alg.PDD.thetaRho>0 && alg.PDD.thetaRho<1);
startAudit = Check_HBF(RF,D,model,sys,alg.bits);
auxAudit = Check_FDBF(F,model,sys);
if ~isfield(alg,'allowInfeasibleInitial') || ~alg.allowInfeasibleInitial
    assert(startAudit.feasible && auxAudit.feasible,'A matching feasible IPDD start is required.');
end
assert(norm(F,'fro')^2<=model.Pt,'Initial auxiliary F exceeds the power budget.');
rho = alg.PDD.rho0;
Phi = alg.PDD.multiplier0*ones(size(F));
base = REPO_problem(model,sys);
useDynamicThreshold=isfield(alg.PDD,'etaFactor');
if useDynamicThreshold
    assert(alg.PDD.etaFactor>0 && alg.PDD.etaFactor<1);
else
    dualThreshold=alg.PDD.delta;
end
clock = tic;
history = make_record(0);
innerObjectives = cell(alg.PDD.maxOuterIter,1);
stopReason = 'outer_iteration_limit';
for outer = 1:alg.PDD.maxOuterIter
    if useDynamicThreshold
        if outer==1 && isfield(alg.PDD,'eta0')
            dualThreshold=alg.PDD.eta0;
        else
            dualThreshold=alg.PDD.etaFactor*history(end).coupling;
        end
    end
    slack = 1-norm(F,'fro')^2/model.Pt;
    assert(slack>=-1e-12,'Auxiliary beamformer exceeds the power sphere.');
    X = [F/sqrt(model.Pt);sqrt(max(0,slack)/sys.K)*ones(1,sys.K)];
    previous = PDD_objective(F,RF,D,rho,Phi,model,sys);
    values = zeros(1,alg.PDD.maxInnerIter+1); values(1) = previous;
    for inner = 1:alg.PDD.maxInnerIter
        target = RF*D-rho*Phi;
        problem = HBF_auxiliary_problem(base,target,rho,model.Pt,sys.Nt);
        X = REPO_inner(problem,X,alg.REPO,sys.K,model.targetCount);
        F = sqrt(model.Pt)*X(1:sys.Nt,:);
        RF = HBF_update_RF(F,RF,D,rho,Phi,alg.bits,alg.RF);
        D = HBF_update_D(F,RF,rho,Phi);
        current = PDD_objective(F,RF,D,rho,Phi,model,sys);
        relativeChange = HBF_relative_change(current,previous);
        values(inner+1) = current; previous = current;
        if relativeChange<=alg.PDD.innerTolerance
            break;
        end
    end
    innerObjectives{outer} = values(1:inner+1);
    history(outer+1) = make_record(outer);
    coupling = history(outer+1).coupling;
    fprintf('PDD Nrf=%d outer=%d inner=%d CSR=%.6f h=%.3e violation=%.3e time=%.2f s\n', ...
        sys.Nrf,outer,inner,history(end).CSR,coupling,history(end).maximumViolation,toc(clock));
    [Phi,rho] = PDD_update_dual(Phi,rho,F-RF*D,coupling,dualThreshold,alg.PDD.thetaRho);
    if coupling<=alg.PDD.couplingTolerance
        stopReason = 'coupling_tolerance';
        break;
    end
end
result.F = F; result.RF = RF; result.D = D;
result.audit = Check_HBF(RF,D,model,sys,alg.bits);
result.auxiliaryAudit = Check_FDBF(F,model,sys);
result.history = history; result.innerObjectives = innerObjectives(1:outer);
result.wallSeconds = toc(clock); result.stopReason = stopReason;
    function record = make_record(iter)
        physical = Check_HBF(RF,D,model,sys,alg.bits);
        record = struct('iteration',iter,'CSR',physical.CSR, ...
            'coupling',max(abs(F-RF*D),[],'all'), ...
            'maximumViolation',physical.maximumViolation);
    end
end
