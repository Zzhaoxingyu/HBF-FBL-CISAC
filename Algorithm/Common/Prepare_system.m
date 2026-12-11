function model = Prepare_system(sys, data, trial)
assert(size(data.h_bk,1)==sys.Nt && size(data.h_bk,2)==sys.K,'Bob channel dimensions mismatch.');
assert(size(data.var_hw,1)==sys.Nt && size(data.var_hw,2)==sys.Nt,'Willie dimensions mismatch.');
assert(trial>=1 && trial<=min(size(data.h_bk,3),size(data.var_hw,3)) && trial==fix(trial));
assert(sys.Nrf >= sys.K && sys.Nrf <= sys.Nt);
assert(sys.L > 0 && sys.epsilon > 0 && sys.minimumRate > 0);
assert(sys.decodingError > 0 && sys.decodingError < 0.5);
model.H = data.h_bk(:,:,trial)/sqrt(10^(sys.noiseBobDbm/10));
Omega = data.var_hw(:,:,trial);
model.OmegaWillie = Omega/10^(sys.noiseWillieDbm/10);
[V,d] = eig((Omega+Omega')/2,'vector'); d=real(d);
assert(min(d)>=-1e-12*max(d),'Willie covariance is not positive semidefinite.');
keep=d>1e-12*max(d);
W=V(:,keep)*diag(sqrt(d(keep)));
assert(norm(W*W'-Omega,'fro')<=1e-12*norm(Omega,'fro'),'Covariance factorization mismatch.');
model.WillieFactor = W/sqrt(10^(sys.noiseWillieDbm/10));
model.Pt = 10^(sys.PtDbm/10);
model.targetCount = numel(sys.targetAnglesDeg);
model.A = exp(1i*pi*(0:sys.Nt-1)'*sind(sys.targetAnglesDeg))/sqrt(sys.Nt);
model.T = zeros(sys.Nt,sys.Nt,model.targetCount);
for n = 1:model.targetCount
    model.T(:,:,n) = model.A(:,n)*model.A(:,n)';
end
model.sensingThreshold = 10^(sys.sensingDb/10);
model.covertThreshold = 2*sys.epsilon/sqrt(sys.L);
model.Qinv = sqrt(2)*erfinv(1-2*sys.decodingError);
rateResidual = @(g) log(1+g)-model.Qinv*sqrt(2/sys.L)*sqrt(g/(1+g))-sys.minimumRate;
upper = max(100,exp(sys.minimumRate));
while rateResidual(upper) < 0, upper = 2*upper; end
model.qosThreshold = fzero(rateResidual,[0 upper]);
end
