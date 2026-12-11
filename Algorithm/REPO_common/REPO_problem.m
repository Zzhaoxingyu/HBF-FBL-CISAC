function problem = REPO_problem(model,sys)
K=sys.K; N=model.targetCount; Pt=model.Pt;
H=sqrt(Pt)*[model.H;zeros(1,K)];
W=sqrt(Pt)*[model.WillieFactor;zeros(1,size(model.WillieFactor,2))];
A=sqrt(Pt)*[model.A;zeros(1,N)];
b=model.covertThreshold; gamma=model.sensingThreshold; q=model.qosThreshold;
Q=model.Qinv; L=sys.L;
cachedX=[]; data=struct(); cachedGradient=[];
problem.M=spherecomplexfactory(sys.Nt+1,K);
problem.cost=@objective;
problem.egrad=@objective_gradient;
problem.constraintData=@constraint_data;
problem.constraintGradient=@constraint_gradient;
problem.penaltyCost=@penalty_cost;
problem.penaltyGradient=@penalty_gradient;
for constraintIndex=1:1+N+K
    problem.constraints_cost{constraintIndex}=@(X) single_constraint(X,constraintIndex);
    problem.constraints_value{constraintIndex}=@(X) single_value(X,constraintIndex);
    problem.constraints_grad{constraintIndex}=@(X) single_gradient(X,constraintIndex);
end

    function prepare(X)
        if isequal(X,cachedX), return; end
        cachedX=X; cachedGradient=[];
        data.Z=H'*X; data.U=W'*X; data.V=A'*X;
        data.total=1+sum(abs(data.Z).^2,2);
        data.signal=abs(diag(data.Z)).^2;
        data.interference=data.total-data.signal;
        data.leakage=sum(abs(data.U).^2,'all');
        data.sensing=sum(abs(data.V).^2,2);
        data.sinr=data.signal./data.interference;
        data.cost=sum(Q*sqrt(2/L)*sqrt(1-data.interference./data.total) ...
            -log(data.total./data.interference));
        data.residual=[data.leakage/b-1;1-data.sensing/gamma;1-data.sinr/q].';
        data.values=[];
        data.userTerms=[]; data.objectiveWeight=[];
    end
    function value=objective(X)
        prepare(X); value=data.cost;
    end
    function gradient=objective_gradient(X)
        prepare(X);
        gradient=objective_gradient_cached();
    end
    function gradient=objective_gradient_cached()
        if isempty(cachedGradient)
            prepare_user_gradient();
            cachedGradient=H*(data.userTerms.*data.objectiveWeight);
        end
        gradient=cachedGradient;
    end
    function prepare_user_gradient()
        if ~isempty(data.userTerms), return; end
        coefficients=repmat(data.interference-data.total,1,K);
        coefficients(1:K+1:end)=data.interference;
        data.userTerms=data.Z.*coefficients;
        data.objectiveWeight=Q./(data.total.^(3/2).*sqrt(2*L*(data.total-data.interference))) ...
            -1./(data.total.*data.interference);
    end
    function [residual,values]=constraint_data(X)
        prepare(X); residual=data.residual;
        if nargout>1, values=physical_values(); end
    end
    function gradient=constraint_gradient(X,weights)
        prepare(X); gradient=weighted_gradient(weights);
    end
    function gradient=weighted_gradient(weights,includeObjective)
        if nargin<2, includeObjective=false; end
        gradient=zeros(size(cachedX),'like',cachedX);
        if weights(1)~=0, gradient=weights(1)*(W*data.U)/b; end
        ws=weights(2:1+N).'; active=find(ws~=0);
        if ~isempty(active)
            gradient=gradient-A(:,active)*(data.V(active,:).*(ws(active)/gamma));
        end
        wq=weights(2+N:end).'; active=find(wq~=0);
        if includeObjective
            prepare_user_gradient();
            weight=data.objectiveWeight-wq./(q*data.interference.^2);
            gradient=gradient+H*(data.userTerms.*weight);
        elseif ~isempty(active)
            prepare_user_gradient();
            scale=-wq(active)./(q*data.interference(active).^2);
            gradient=gradient+H(:,active)*(data.userTerms(active,:).*scale);
        end
    end
    function value=single_constraint(X,j)
        prepare(X); value=data.residual(j);
    end
    function value=single_value(X,j)
        prepare(X); values=physical_values(); value=values(j);
    end
    function gradient=single_gradient(X,j)
        weights=zeros(1,1+N+K); weights(j)=1;
        gradient=constraint_gradient(X,weights);
    end
    function values=physical_values()
        if isempty(data.values)
            rates=log(1+data.sinr)-Q*sqrt(2/L)*sqrt(data.sinr./(1+data.sinr));
            data.values=[data.leakage;10*log10(data.sensing);rates].';
        end
        values=data.values;
    end
    function value=penalty_cost(X,weights,epsilon,offset)
        if nargin<4, offset=0; end
        prepare(X); value=data.cost+offset;
        for termIndex=1:numel(weights)
            g=data.residual(termIndex);
            if g<=0
                g=0;
            elseif g>epsilon
                g=g-epsilon/2;
            else
                g=g^2/(2*epsilon);
            end
            value=value+weights(termIndex)*g;
        end
    end
    function gradient=penalty_gradient(X,weights,epsilon,offset)
        prepare(X);
        w=weights.*min(1,max(0,data.residual/epsilon));
        if any(w(2+N:end))
            gradient=weighted_gradient(w,true);
            if nargin>=4, gradient=gradient+offset; end
        else
            gradient=objective_gradient_cached();
            if nargin>=4, gradient=gradient+offset; end
            gradient=gradient+weighted_gradient(w);
        end
    end
end
