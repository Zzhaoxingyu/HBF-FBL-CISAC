function [F,info]=QCQP_ADMM(s,F,opt,timer,maxTime)
Nt=size(F,1); m=numel(s.constraints); rho=opt.rho;
Z=repmat(F,1,1,m); U=zeros(size(Z));
factor=chol(2*s.B+m*rho*eye(Nt),'lower');
reason='admm_iteration_limit';
for iteration=1:opt.maxIterations
    oldZ=Z;
    rhs=-2*s.b+rho*sum(Z-U,3);
    F=factor'\(factor\rhs);
    for j=1:m
        Z(:,:,j)=project(F+U(:,:,j),s.constraints(j),opt);
    end
    U=U+F-Z;
    primal=norm(reshape(F-Z,[],1));
    dual=rho*norm(Z(:)-oldZ(:));
    if primal<=opt.residualTolerance && dual<=opt.residualTolerance
        reason='admm_residual_tolerance'; break;
    end
    if toc(timer)>=maxTime, reason='time_limit'; break; end
    if opt.adaptiveRho && mod(iteration,opt.updateInterval)==0
        oldRho=rho;
        if primal>opt.balanceRatio*dual, rho=2*rho;
        elseif dual>opt.balanceRatio*primal, rho=rho/2; end
        if rho~=oldRho
            U=U*(oldRho/rho);
            factor=chol(2*s.B+m*rho*eye(Nt),'lower');
        end
    end
end
violation=0;
for j=1:m
    violation=max(violation,constraint_value(F,s.constraints(j))/s.constraints(j).scale);
end
info=struct('iterations',iteration,'stopReason',reason, ...
    'primalResidual',primal,'dualResidual',dual,'maximumViolation',violation,'rho',rho);
info.converged=strcmp(reason,'admm_residual_tolerance');
end

function Z=project(Y,c,opt)
g=constraint_value(Y,c);
if g<=0, Z=Y; return; end
switch c.type
    case 'power'
        Z=Y*(sqrt(-c.c)/norm(Y,'fro')); return;
    case 'sensing'
        Z=Y+g/(2*norm(c.D,'fro')^2)*c.D; return;
    case 'covertness'
        Yhat=c.U'*Y; lambda=c.eigenvalues;
        energy=sum(abs(Yhat).^2,2);
        offset=c.c; slope=0;
    case 'qos'
        lambda=real(c.h'*c.h);
        energy=sum(abs(c.h'*Y(:,c.columns)).^2)/lambda;
        offset=c.c-2*real(sum(conj(c.D).*Y,'all'));
        slope=4*norm(c.D,'fro')^2;
end
evaluate=@(mu) sum(lambda.*energy./(1+2*mu*lambda).^2)+offset-mu*slope;
mu=opt.projectionInitial;
for k=1:opt.projectionMaxIterations
    residual=evaluate(mu);
    if abs(residual)<=opt.projectionTolerance, break; end
    derivative=-4*sum(lambda.^2.*energy./(1+2*mu*lambda).^3)-slope;
    mu=max(0,mu-residual/derivative);
end
assert(isfinite(mu) && abs(evaluate(mu))<=opt.projectionTolerance, ...
    'QCQP projection did not reach its requested accuracy.');
if strcmp(c.type,'covertness')
    Z=Y+c.U*((1./(1+2*mu*lambda)-1).*Yhat);
else
    Z=Y+2*mu*c.D;
    Z(:,c.columns)=Z(:,c.columns)-2*mu/(1+2*mu*lambda)*c.h*(c.h'*Y(:,c.columns));
end
end

function g=constraint_value(F,c)
switch c.type
    case 'power', g=norm(F,'fro')^2+c.c;
    case 'sensing', g=c.c-2*real(sum(conj(c.D).*F,'all'));
    case 'covertness'
        g=sum(c.eigenvalues.*sum(abs(c.U'*F).^2,2))+c.c;
    case 'qos'
        g=sum(abs(c.h'*F(:,c.columns)).^2)-2*real(sum(conj(c.D).*F,'all'))+c.c;
end
end
