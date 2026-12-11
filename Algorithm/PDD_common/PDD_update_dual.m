function [Phi,rho]=PDD_update_dual(Phi,rho,residual,coupling,threshold,thetaRho)
if coupling<=threshold
    Phi=Phi+residual/rho;
else
    rho=thetaRho*rho;
end
end
