function Setup_CVX
assert(~isempty(which('cvx_begin')),'Install CVX with MOSEK and run cvx_setup first.');
cvx_solver mosek
end
