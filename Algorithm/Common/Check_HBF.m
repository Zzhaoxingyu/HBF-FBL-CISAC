function audit = Check_HBF(RF,D,model,sys,bits)
assert(isequal(size(RF),[sys.Nt sys.Nrf]) && isequal(size(D),[sys.Nrf sys.K]));
audit = Check_FDBF(RF*D,model,sys);
audit.modulusError = max(abs(abs(RF)-1),[],'all');
audit.phaseError = 0;
if isfinite(bits)
    step = 2*pi/2^bits;
    nearest = exp(1i*step*round(angle(RF)/step));
    audit.phaseError = max(abs(RF-nearest),[],'all');
end
audit.feasible = audit.feasible && audit.modulusError<=1e-10 && audit.phaseError<=1e-10;
end
