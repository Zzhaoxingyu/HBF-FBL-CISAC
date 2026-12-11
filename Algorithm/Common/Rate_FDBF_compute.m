function [rate,sumRate,sinr] = Rate_FDBF_compute(F,H,K,Qinv,L)
assert(size(F,2)==K && size(H,2)==K);
receivedPower = abs(H'*F).^2;
signal = diag(receivedPower);
sinr = signal./(1+sum(receivedPower,2)-signal);
rate = (log(1+sinr)-Qinv*sqrt(2*sinr./(L*(1+sinr)))).';
sumRate = sum(rate);
end
