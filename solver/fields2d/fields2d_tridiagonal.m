function solution = fields2d_tridiagonal(factor,rhs)
% Vectorized over angular modes, linear work in radial cells per mode.
nr=size(rhs,1);solution=zeros(size(rhs));
solution(1,:)=rhs(1,:).*factor.inverse_pivot(1,:);
for i=2:nr
    solution(i,:)=(rhs(i,:)-factor.lower(i-1)*solution(i-1,:)) ...
        .*factor.inverse_pivot(i,:);
end
for i=nr-1:-1:1
    solution(i,:)=solution(i,:)-factor.upper_ratio(i,:).*solution(i+1,:);
end
end
