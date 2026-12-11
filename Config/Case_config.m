function [sys,alg,input]=Case_config(name)
Nrf=8; bits=Inf;
if contains(name,'_Nrf'), Nrf=str2double(extractAfter(name,'_Nrf')); end
if contains(name,'_B'), bits=str2double(extractAfter(name,'_B')); end
sys=System_config(Nrf);
input=sprintf('HBF_Nrf%d',Nrf);
if isfinite(bits), input=sprintf('HBF_B%d',bits); end
if strcmp(name,'FDBF')
    input='FDBF'; alg.REPO=REPO_config(Inf);
elseif startsWith(name,'HBF_')
    alg.bits=bits;
    [alg.PDD,alg.RF]=PDD_config(bits);
    alg.REPO=REPO_config(bits);
elseif startsWith(name,'TSI_')
    input=sprintf('HBF_Nrf%d',Nrf);
    alg.bits=bits;
    alg.maxOuterIter=100;
    alg.minOuterIter=2;
    alg.tolerance=1e-4;
    alg.absoluteTolerance=0;
    alg.selectionTolerance=2e-3;
    alg.D=struct('maxIter',100,'tolerance',1e-4);
    alg.RF=struct('initialPenalty',0.01,'penaltyGrowth',5,'penaltyTolerance',1e-4,'maxPenaltyIter',100);
elseif startsWith(name,'TSII_')
    alg.bits=bits;
    alg.maxOuterIter=100;
    alg.maxInnerIter=100;
    alg.outerTolerance=1e-4;
    alg.innerTolerance=1e-4;
else
    error('Unknown case: %s',name);
end
end
