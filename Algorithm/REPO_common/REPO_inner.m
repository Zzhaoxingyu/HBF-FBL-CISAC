function [X,info,options] = REPO_inner(base,X,options,userCount,targetCount)
assert(nargin>=3 && ~isempty(options),'Pass the selected scheme configuration explicitly.');
options = mergeOptions(getGlobalDefaults(),options);
if ~isfield(options,'variableTolerance')
    options.variableTolerance = options.minstepsize;
end
constraintCount = 1+userCount+targetCount;
if isscalar(options.rho)
    options.rho = repmat(options.rho,1,constraintCount);
end
assert(numel(options.rho)==constraintCount && all(options.rho>0));
assert(options.variableTolerance>0);
assert(options.thetarho>0 && options.thetarho<1);
assert(options.thetaepsilon>0 && options.thetaepsilon<1);

penaltyWeights = options.rho;
smoothing = options.startingepsilon;
gradientTolerance = options.startingtolgradnorm;
previousX = X;
iteration = 0;
recordHistory = nargout>1;
if recordHistory
    info = make_record(X);
    info(min(10000,options.maxOuterIter+1)).iter = [];
end
stopReason = 'outer_iteration_limit';

problem.M = base.M;
innerOptions.verbosity = 0;
innerOptions.maxiter = options.maxInnerIter;
innerOptions.minstepsize = options.minstepsize;
innerOptions.beta_type = 'H-Z';
for name = {'ls_suff_decr','ls_initial_stepsize','ls_contraction_factor','ls_max_steps'}
    if isfield(options,name{1})
        innerOptions.(name{1}) = options.(name{1});
    end
end

clock = tic;
if isfield(options,'runtimeClock'), clock=options.runtimeClock; end
for iteration = 1:options.maxOuterIter
    problem.cost = @(Y) base.penaltyCost(Y,penaltyWeights,smoothing);
    problem.egrad = @(Y) 2*base.penaltyGradient(Y,penaltyWeights,smoothing);
    innerOptions.tolgradnorm = gradientTolerance;
    if recordHistory, innerClock = tic; end
    [X,~,~,~] = conjugategradient(problem,X,innerOptions);
    if recordHistory
        innerSeconds = toc(innerClock);
        [stats,residual] = make_record(X);
        info(iteration+1) = stats;
    else
        residual = base.constraintData(X);
    end

    for j = 1:constraintCount
        if residual(j)>smoothing
            penaltyWeights(j) = penaltyWeights(j)/options.thetarho;
        end
    end
    smoothing = max(options.endingepsilon,options.thetaepsilon*smoothing);
    gradientTolerance = max(options.endingtolgradnorm,gradientTolerance*options.thetatolgradnorm);

    distance = norm(previousX-X,'fro');
    if distance<options.variableTolerance && gradientTolerance<=options.endingtolgradnorm
        stopReason = 'variable_distance_tolerance';
        break;
    end
    if toc(clock)>options.maxtime
        stopReason = 'time_limit';
        break;
    end
    previousX = X;
end
if recordHistory
    info = info(1:iteration+1);
    info(end).stopReason = stopReason;
end

    function [stats,residual] = make_record(Y)
        [residual,values] = base.constraintData(Y);
        stats.iter = iteration;
        if iteration==0
            stats.time = 0;
        else
            stats.time = info(iteration).time+innerSeconds;
        end
        stats.cost = base.cost(Y);
        stats.cost_const = values;
        if isfield(options,'recordFcn')
            stats.audit=options.recordFcn(Y);
            stats.runtime=toc(options.runtimeClock);
            if iteration==0, stats.runtime=0; end
        end
    end
end
