function alg=HBF_QCQP_config(bits)
if nargin<1, bits=Inf; end
alg=QCQP_config;
alg.bits=bits;
[alg.PDD,alg.RF]=PDD_config(bits);
end
