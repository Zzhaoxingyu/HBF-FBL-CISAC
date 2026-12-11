function alg=SCA_config
alg=QCQP_config;
alg.validationIterations=100;
alg.objectiveTolerance=1e-6;
alg.feasibilityTolerance=1e-5;
alg.SCA.maxOuterIter=10000;
alg.SCA.maxTime=200;
end
