function problem = HBF_auxiliary_problem(base,target,rho,Pt,Nt)
problem=base; scale=sqrt(Pt); cachedX=[]; residual=[];
problem.cost=@cost;
problem.egrad=@gradient;
if isfield(base,'penaltyCost')
    problem.penaltyCost=@penalty_cost;
    problem.penaltyGradient=@penalty_gradient;
end
    function prepare(X)
        if ~isequal(X,cachedX)
            cachedX=X; residual=scale*X(1:Nt,:)-target;
        end
    end
    function value=cost(X)
        prepare(X); value=base.cost(X)+norm(residual,'fro')^2/(2*rho);
    end
    function g=gradient(X)
        prepare(X); g=base.egrad(X);
        g(1:Nt,:)=g(1:Nt,:)+scale*residual/(2*rho);
    end
    function value=penalty_cost(X,weights,epsilon)
        prepare(X);
        value=base.penaltyCost(X,weights,epsilon,norm(residual,'fro')^2/(2*rho));
    end
    function g=penalty_gradient(X,weights,epsilon)
        prepare(X); g=base.penaltyGradient(X,weights,epsilon);
        g(1:Nt,:)=g(1:Nt,:)+scale*residual/(2*rho);
    end
end
