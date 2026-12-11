function s=QCQP_surrogate(ctx,F,U,eigenvalues,al)
K=ctx.K; H=ctx.H; Z=H'*F;
desired=abs(diag(Z)).^2; total=1+sum(abs(Z).^2,2);
interference=total-desired;
assert(all(desired>0),'Positive desired power is required.');
d=ctx.fblScale./(2*sqrt(desired./total));
weight=desired./(interference.*total)+d.*interference./total.^2;
s.B=(H.*weight.')*H'; s.B=(s.B+s.B')/2;
linear=(d./total).*Z;
linear(1:K+1:end)=diag(Z)./interference;
s.b=-H*linear;
if nargin>4 && ~isempty(al)
    s.B=s.B+eye(ctx.Nt)/(2*al.rho);
    s.b=s.b-al.target/(2*al.rho);
end

blank=struct('type','','D',[],'c',0,'h',[],'columns',[], ...
    'U',[],'eigenvalues',[],'scale',1);
s.constraints=repmat(blank,1,2+ctx.N+K);
s.constraints(1).type='covertness';
s.constraints(1).U=U; s.constraints(1).eigenvalues=eigenvalues;
s.constraints(1).c=-ctx.covert; s.constraints(1).scale=ctx.covert;
s.constraints(2).type='power';
s.constraints(2).c=-ctx.P; s.constraints(2).scale=ctx.P;
for j=1:ctx.N
    a=ctx.A(:,j); projection=a'*F; i=2+j;
    s.constraints(i).type='sensing';
    s.constraints(i).D=a*projection;
    s.constraints(i).c=ctx.sensing(j)+sum(abs(projection).^2);
    s.constraints(i).scale=ctx.sensing(j);
end
for k=1:K
    i=2+ctx.N+k; D=zeros(size(F));
    D(:,k)=H(:,k)*Z(k,k)/ctx.qos(k);
    s.constraints(i).type='qos'; s.constraints(i).D=D;
    s.constraints(i).h=H(:,k); s.constraints(i).columns=setdiff(1:K,k);
    s.constraints(i).c=1+desired(k)/ctx.qos(k);
    s.constraints(i).scale=max(1,interference(k));
end
end
