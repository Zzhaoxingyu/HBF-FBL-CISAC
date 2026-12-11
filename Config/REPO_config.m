function options=REPO_config(bits)
options.rho=1e-2;
options.thetarho=0.3;
options.startingepsilon=100;
options.thetaepsilon=0.1;
options.endingepsilon=1e-6;
options.startingtolgradnorm=1e-2;
options.endingtolgradnorm=1e-6;
options.thetatolgradnorm=0.3;
options.maxInnerIter=200;
options.maxOuterIter=100;
options.maxtime=3600;
options.minstepsize=1e-10;
options.variableTolerance=1e-5;
if isfinite(bits)
    options.startingepsilon=1;
    options.maxOuterIter=20;
    options.minstepsize=1e-12;
    options.variableTolerance=1e-4;
    if bits~=5, options.maxInnerIter=100; end
end
end
