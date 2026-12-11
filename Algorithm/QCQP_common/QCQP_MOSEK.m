function [F,info]=QCQP_MOSEK(s,initial)
[Nt,K]=size(initial);
[V,d]=eig((s.B+s.B')/2,'vector');
assert(min(real(d))>=-1e-10*max(1,max(abs(d))),'Nonconvex objective.');
R=diag(sqrt(max(real(d),0)))*V';
power=s.constraints(2).c; scale=sqrt(-power);
linear=s.B*initial+s.b;
timer=tic;
cvx_begin quiet
    cvx_solver mosek
    cvx_precision high
    variable X(Nt,K) complex
    expression beam(Nt,K)
    beam=initial+scale*X;
    minimize(sum_square_abs(reshape(R*(scale*X),[],1)) ...
        +2*real(sum(sum(conj(linear).*(scale*X)))))
    subject to
    for j=1:numel(s.constraints)
        c=s.constraints(j);
        switch c.type
            case 'power'
                sum_square_abs(beam(:))/c.scale<=-c.c/c.scale;
            case 'covertness'
                W=diag(sqrt(c.eigenvalues))*c.U';
                sum_square_abs(reshape(W*beam,[],1))/c.scale<=-c.c/c.scale;
            case 'sensing'
                (c.c-2*real(sum(sum(conj(c.D).*beam))))/c.scale<=0;
            case 'qos'
                (sum_square_abs(reshape(c.h'*beam(:,c.columns),[],1)) ...
                    -2*real(sum(sum(conj(c.D).*beam)))+c.c)/c.scale<=0;
        end
    end
cvx_end
F=initial+scale*X;
info=struct('status',cvx_status,'objectiveChange',cvx_optval,'seconds',toc(timer));
assert(strcmp(cvx_status,'Solved') && all(isfinite(F),'all'), ...
    'MOSEK reference failed: %s',cvx_status);
end
