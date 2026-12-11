function value=PDD_objective(F,RF,D,rho,Phi,model,sys)
[~,csr]=Rate_FDBF_compute(F,model.H,sys.K,model.Qinv,sys.L);
value=-csr+norm(F-RF*D+rho*Phi,'fro')^2/(2*rho);
end
