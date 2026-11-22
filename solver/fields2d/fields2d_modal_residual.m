function relative = fields2d_modal_residual(factor,x,rhs)
applied=factor.diagonal.*x;
applied(1:end-1,:)=applied(1:end-1,:)+factor.lower.*x(2:end,:);
applied(2:end,:)=applied(2:end,:)+factor.lower.*x(1:end-1,:);
relative=norm(applied-rhs,'fro')/(norm(rhs,'fro')+realmin);
end
