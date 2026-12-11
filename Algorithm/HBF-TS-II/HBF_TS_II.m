function result=HBF_TS_II(initial,target,model,sys,alg)
clock=tic;
RF=initial.RF; D=initial.D;
objective=zeros(alg.maxOuterIter+1,1);
objective(1)=norm(target-RF*D,'fro');
change=1; iteration=0;
while change>=alg.outerTolerance && iteration<alg.maxOuterIter
    RF=update_RF(target,RF,D,alg);
    D=pinv(RF)*target;
    iteration=iteration+1;
    objective(iteration+1)=norm(target-RF*D,'fro');
    change=abs(objective(iteration+1)-objective(iteration))/objective(iteration);
end
D=D*norm(target,'fro')/norm(RF*D,'fro');
result.RF=RF; result.D=D; result.F=RF*D;
result.initializationPolicy='provided_RF_D';
result.wallSeconds=toc(clock);
result.objective=objective(1:iteration+1);
result.finalObjective=norm(target-result.F,'fro');
result.audit=Check_HBF(RF,D,model,sys,alg.bits);
end

function RF=update_RF(target,RF,D,alg)
[Nt,Nrf]=size(RF);
B=target*D'; C=D*D'; product=RF*C;
previous=real(trace(RF'*RF*C))-2*real(trace(RF'*B));
change=1; sweep=0;
while change>=alg.innerTolerance && sweep<alg.maxInnerIter
    for i=1:Nt
        for j=1:Nrf
            b=RF(i,j)*C(j,j)-product(i,j)+B(i,j);
            phase=angle(b);
            if isfinite(alg.bits)
                step=2*pi/2^alg.bits;
                phase=step*mod(round(phase/step),2^alg.bits);
            end
            x=exp(1i*phase);
            product(i,:)=product(i,:)+(x-RF(i,j))*C(j,:);
            RF(i,j)=x;
        end
    end
    current=real(trace(RF'*RF*C))-2*real(trace(RF'*B));
    change=abs(current-previous)/abs(previous);
    previous=current; sweep=sweep+1;
end
end
