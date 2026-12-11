function [options,rf]=PDD_config(bits)
rf=struct('maxSweeps',100,'tolerance',1e-5);
options.rho0=1000;
options.thetaRho=0.2;
options.multiplier0=0;
options.eta0=10;
options.etaFactor=0.99;
options.couplingTolerance=1e-6;
options.innerTolerance=1e-3;
options.maxOuterIter=200;
options.maxInnerIter=100;
if bits==1
    options.rho0=50;
    options.thetaRho=0.5;
elseif bits==3
    options.rho0=500;
end
end
