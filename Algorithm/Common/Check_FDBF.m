function audit = Check_FDBF(F, model, sys)
[audit.rate,audit.CSR,audit.sinr] = Rate_FDBF_compute(F,model.H,sys.K,model.Qinv,sys.L);
audit.power = norm(F,'fro')^2;
if isfield(model,'WillieFactor')
    audit.leakage = sum(abs(model.WillieFactor'*F).^2,'all');
else
    audit.leakage = real(sum(conj(F).*(model.OmegaWillie*F),'all'));
end
audit.sensing = sum(abs(model.A'*F).^2,2);
audit.residual = [audit.power/model.Pt-1; ...
    audit.leakage/model.covertThreshold-1; ...
    1-audit.sensing/model.sensingThreshold; 1-audit.sinr/model.qosThreshold];
audit.maximumViolation = max([0; audit.residual]);
audit.tolerance = 5e-4;
audit.feasible = all(isfinite(audit.residual)) && audit.maximumViolation <= audit.tolerance;
end
