function result=Solve_case(name)
root=Setup;
[sys,alg,input]=Case_config(name);
data=load(fullfile(root,'Data_set','Channel.mat'));
model=Prepare_system(sys,data,1);
z=load(fullfile(root,'Data_set',[input '.mat'])); initial=z.initial;
rng(731,'twister');
if strcmp(name,'FDBF')
    clock=tic;
    [result.F,result.rate,result.constraintValues,result.solverTime,result.legacyViolation,result.info]= ...
        FDBF_REPO(initial.F,model,sys,alg.REPO);
    result.wallSeconds=toc(clock);
    result.audit=Check_FDBF(result.F,model,sys);
elseif startsWith(name,'HBF_')
    result=HBF_REPO(initial,model,sys,alg);
else
    z=load(fullfile(root,'Result','FDBF.mat')); target=z.result.F;
    if startsWith(name,'TSII_')
        result=HBF_TS_II(initial,target,model,sys,alg);
    elseif isinf(alg.bits)
        result=HBF_TS_I(initial,target,model,sys,alg);
    else
        z=load(fullfile(root,'Result','TSI_Nrf8.mat')); result=z.result;
        assert(isequal(result.targetF,target),'Recompute TSI_Nrf8 with the current FDBF result first.');
        clock=tic;
        step=2*pi/2^alg.bits;
        result.RF=exp(1i*step*round(angle(result.RF)/step));
        power=norm(result.RF*result.D,'fro')^2;
        scale=min(1,sqrt(model.Pt/power));
        result.D=result.D*scale;
        result.F=result.RF*result.D;
        result.projectionPowerScale=scale;
        result.audit=Check_HBF(result.RF,result.D,model,sys,alg.bits);
        result.finalObjective=norm(target-result.F,'fro')^2;
        result.wallSeconds=result.wallSeconds+toc(clock);
    end
    result.targetF=target;
end
result.system=sys; result.algorithm=alg; result.input=input;
save(fullfile(root,'Result',[name '.mat']),'result');
fprintf('%s: CSR %.12f; time %.6f s; violation %.6g; feasible %d\n', ...
    name,result.audit.CSR,result.wallSeconds,result.audit.maximumViolation,result.audit.feasible);
end
