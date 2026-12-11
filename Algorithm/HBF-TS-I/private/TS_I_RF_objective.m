function [value,gradient,g]=TS_I_RF_objective(RF,D,target,model,penalty)
F=RF*D; Y=model.H'*F;
willie=model.OmegaWillie*F;
desired=abs(diag(Y)).^2;
interference=sum(abs(Y).^2,2)-desired+1;
sensing=model.A'*F;
g=[real(sum(conj(F).*willie,'all'))/model.covertThreshold-1;
    norm(F,'fro')^2/model.Pt-1;
    1-sum(abs(sensing).^2,2)/model.sensingThreshold;
    1-desired./interference/model.qosThreshold];
positive=max(g,0);
value=norm(F-target,'fro')^2+sum(penalty.*positive.^2);
if nargout<2, return; end
gradientF=2*(F-target);
coeff=2*penalty.*positive;
gradientF=gradientF+coeff(1)*2*willie/model.covertThreshold ...
    +coeff(2)*2*F/model.Pt;
N=model.targetCount;
for n=1:N
    gradientF=gradientF-coeff(2+n)*2*model.A(:,n)*sensing(n,:)/model.sensingThreshold;
end
for k=1:size(D,2)
    row=desired(k)/interference(k)^2*Y(k,:);
    row(k)=-Y(k,k)/interference(k);
    gradientF=gradientF+coeff(2+N+k)*2*model.H(:,k)*row/model.qosThreshold;
end
gradient=gradientF*D';
end
