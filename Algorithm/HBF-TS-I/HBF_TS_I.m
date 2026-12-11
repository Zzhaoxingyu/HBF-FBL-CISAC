function result=HBF_TS_I(initial,target,model,sys,alg)
Setup_CVX;
clock=tic;
RF=initial.RF; D=initial.D;
[rate,violation]=candidate(RF,D,model,sys);
bestRate=-Inf; bestRF=RF; bestD=D; selectedIteration=0;
if violation<=alg.selectionTolerance
    bestRate=rate;
end
objective=zeros(alg.maxOuterIter+1,1);
objective(1)=norm(target-RF*D,'fro')^2;
stopReason='outer_iteration_limit';
for iteration=1:alg.maxOuterIter
    RF=TS_I_update_RF(target,RF,D,model,alg.RF);
    D=TS_I_update_D(target,RF,D,model,alg.D);
    objective(iteration+1)=norm(target-RF*D,'fro')^2;
    [rate,violation]=candidate(RF,D,model,sys);
    if violation<=alg.selectionTolerance && rate>bestRate
        bestRate=rate; bestRF=RF; bestD=D; selectedIteration=iteration;
    end
    relativeChange=abs(objective(iteration+1)-objective(iteration))/abs(objective(iteration));
    if iteration>=alg.minOuterIter && ...
            (relativeChange<alg.tolerance || objective(iteration+1)<=alg.absoluteTolerance)
        stopReason='objective_tolerance';
        break;
    end
end
if isfinite(bestRate)
    RF=bestRF; D=bestD;
else
    selectedIteration=iteration;
end
result.continuousAudit=Check_HBF(RF,D,model,sys,Inf);
if isfinite(alg.bits)
    step=2*pi/2^alg.bits;
    RF=exp(1i*step*round(angle(RF)/step));
end
result.RF=RF; result.D=D; result.F=RF*D;
result.initializationPolicy='provided_RF_D';
result.wallSeconds=toc(clock);
result.objective=objective(1:iteration+1);
result.selectedIteration=selectedIteration;
result.finalObjective=norm(target-result.F,'fro')^2;
result.stopReason=stopReason;
result.audit=Check_HBF(RF,D,model,sys,alg.bits);
end

function [rate,violation]=candidate(RF,D,model,sys)
audit=Check_HBF(RF,D,model,sys,Inf);
Y=model.H'*(RF*D);
qos=sum(abs(Y).^2,2)-(1+1/model.qosThreshold)*abs(diag(Y)).^2+1;
violation=max([0; audit.residual(1:2+model.targetCount); qos]);
rate=audit.CSR;
end
