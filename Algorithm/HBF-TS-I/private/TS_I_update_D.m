function D=TS_I_update_D(target,RF,D,model,options)
[Nrf,K]=size(D); N=model.targetCount;
E=eye(K);
Y1=kron(E,RF'*model.OmegaWillie*RF); Y1=(Y1+Y1')/2;
Y2=kron(E,RF'*RF); Y2=(Y2+Y2')/2;
T=zeros(Nrf*K,Nrf*K,N);
Q=zeros(Nrf*K,Nrf*K,K); H=model.H'*RF;
for n=1:N
    a=RF'*model.A(:,n);
    T(:,:,n)=kron(E,a*a'); T(:,:,n)=(T(:,:,n)+T(:,:,n)')/2;
end
for k=1:K
    Ek=E(:,k)*E(:,k)'; h=RF'*model.H(:,k);
    Q(:,:,k)=kron(Ek,h*h'); Q(:,:,k)=(Q(:,:,k)+Q(:,:,k)')/2;
end
BD=kron(E,RF'*RF); c=RF'*target; c=c(:);
previous=norm(target-RF*D,'fro')^2;
for iteration=1:options.maxIter
    reference=D(:);
    cvx_begin quiet
        cvx_solver mosek
        variable x(Nrf*K) complex
        X=reshape(x,Nrf,K);
        minimize(real(x'*BD*x)-2*real(c'*x))
        subject to
        real(x'*Y1*x)<=model.covertThreshold;
        real(x'*Y2*x)<=model.Pt;
        for n=1:N
            model.sensingThreshold+real(reference'*T(:,:,n)*reference) ...
                -2*real(reference'*T(:,:,n)*x)<=0;
        end
        for k=1:K
            sum_square_abs(H(k,:)*X(:,[1:k-1 k+1:K])) ...
                -2/model.qosThreshold*real(reference'*Q(:,:,k)*x) ...
                +real(reference'*Q(:,:,k)*reference)/model.qosThreshold+1<=0;
        end
    cvx_end
    D=reshape(x,Nrf,K);
    current=norm(target-RF*D,'fro')^2;
    if abs(current-previous)/abs(previous)<options.tolerance, break; end
    previous=current;
end
end
