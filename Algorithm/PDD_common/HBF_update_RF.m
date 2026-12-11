function RF = HBF_update_RF(F,RF,D,rho,Phi,bits,options)
B = (F+rho*Phi)*D';
C = D*D';
product = RF*C;
objective = @(R,T) real(sum(conj(R).*T,'all')-2*sum(conj(R).*B,'all'));
previous = objective(RF,product);
for sweep = 1:options.maxSweeps
    for j = 1:size(RF,2)
        direction = RF(:,j)*C(j,j)-product(:,j)+B(:,j);
        phase = angle(direction);
        if isfinite(bits)
            step = 2*pi/2^bits;
            phase = step*round(phase/step);
        end
        updated = exp(1i*phase);
        product = product+(updated-RF(:,j))*C(j,:);
        RF(:,j) = updated;
    end
    current = objective(RF,product);
    if HBF_relative_change(current,previous)<=options.tolerance
        break;
    end
    previous = current;
end
end
