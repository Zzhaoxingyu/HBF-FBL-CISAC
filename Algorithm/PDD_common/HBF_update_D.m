function D=HBF_update_D(F,RF,rho,Phi)
target=F+rho*Phi;
if rank(RF)<size(RF,2)
    D=pinv(RF)*target;
else
    D=RF\target;
end
end
