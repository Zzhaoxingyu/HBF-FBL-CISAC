function [F,rate,constraintValues,solverTime,legacyViolation,info] = FDBF_REPO(F_initial,model,sys,options)
slack=1-norm(F_initial,'fro')^2/model.Pt;
assert(slack>=0,'The initial beamformer exceeds the power budget.');
X=[(1/sqrt(model.Pt))*F_initial;sqrt(slack)/sqrt(sys.K)*ones(1,sys.K)];
problem=REPO_problem(model,sys);
[X,info]=REPO_inner(problem,X,options,sys.K,model.targetCount);
F=sqrt(model.Pt)*X(1:sys.Nt,:);
rate=-[info.cost]; solverTime=[info.time];
values=cat(1,info.cost_const).'; N=model.targetCount;
constraintValues.Covertness=values(1,:);
constraintValues.Sen=values(2:1+N,:);
constraintValues.Com=values(2+N:end,:);
sense=10*log10(model.sensingThreshold);
q=model.qosThreshold;
minimumRate=log(1+q)-model.Qinv*sqrt(2/sys.L)*sqrt(q/(1+q));
legacyViolation=max([zeros(1,numel(info)); ...
    values(1,:)/model.covertThreshold-1; ...
    (sense-constraintValues.Sen)/sense; ...
    (minimumRate-constraintValues.Com)/minimumRate],[],1);
end
