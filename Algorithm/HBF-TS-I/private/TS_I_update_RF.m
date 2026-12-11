function RF=TS_I_update_RF(target,RF,D,model,options)
penalty=options.initialPenalty*ones(2+model.targetCount+size(D,2),1);
problem.M=complexcirclefactory(size(RF,1),size(RF,2));
solver.verbosity=0;
problem.cost=@cost;
problem.egrad=@gradient;
for iteration=1:options.maxPenaltyIter
    RF=conjugategradient(problem,RF,solver);
    [~,~,violation]=TS_I_RF_objective(RF,D,target,model,penalty);
    active=violation>options.penaltyTolerance;
    penalty(active)=penalty(active)*options.penaltyGrowth;
    if max(violation)<options.penaltyTolerance, break; end
end
if max(violation)>=options.penaltyTolerance
    warning('HBF-TS:AnalogPenaltyLimit','RF penalty limit reached; violation %.3e.',max(violation));
end
    function value=cost(X)
        value=TS_I_RF_objective(X,D,target,model,penalty);
    end
    function g=gradient(X)
        [~,g]=TS_I_RF_objective(X,D,target,model,penalty);
    end
end
