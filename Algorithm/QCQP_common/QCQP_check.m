function audit=QCQP_check(F,s)
audit.objective=real(sum(conj(F).*(s.B*F),'all')+2*sum(conj(s.b).*F,'all'));
audit.residual=zeros(numel(s.constraints),1);
for j=1:numel(s.constraints)
    c=s.constraints(j);
    switch c.type
        case 'power', value=norm(F,'fro')^2+c.c;
        case 'covertness'
            value=sum(c.eigenvalues.*sum(abs(c.U'*F).^2,2))+c.c;
        case 'sensing', value=c.c-2*real(sum(conj(c.D).*F,'all'));
        case 'qos'
            value=sum(abs(c.h'*F(:,c.columns)).^2)-2*real(sum(conj(c.D).*F,'all'))+c.c;
    end
    audit.residual(j)=value/c.scale;
end
audit.maximumViolation=max([0;audit.residual]);
end
