function [u,H,s] = wallSolve(N,L,c,b,picard)
% Задача на всей сетке. Включены оба граничных узла.
n = N + 1; h = L / N; u = tanh((0:N)' * h); u(n) = 1; H = u;
I = speye(n); Z = sparse(n,n); im = I(1:N - 1,:); ip = I(3:n,:); ic = I(2:N,:);
D = (ip - im) / (2 * h); D2 = (im - 2 * ic + ip) / h ^ 2;
P = [I(1,:);I(2:n,:) - I(1:N,:)];
Q = [Z(1,:);-h / 2 * (I(2:n,:) + I(1:N,:))];
f = [0;cumsum(h / 2 * (u(1:N) + u(2:n)))];
for k = 1:100
    v = f(2:N);
    if picard
        a = 1 / h ^ 2 - c * v / (2 * h); z = 1 / h ^ 2 + c * v / (2 * h);
        rhs = zeros(N - 1,1); rhs(end) = -z(end);
        w = [0;thomas(a,-2 / h ^ 2 * ones(N - 1,1),z,rhs);1];
        du = w - u; u = w; f = [0;cumsum(h / 2 * (u(1:N) + u(2:n)))];
    else
        R = [P * f + Q * u;u(1);D2 * u + c * v .* (D * u) + b * (1 - u(2:N) .^ 2);u(n) - 1];
        Jf = [Z(1,:);spdiags(c * (D * u),0,N - 1,N - 1) * ic;Z(n,:)];
        Ju = [I(1,:);D2 + spdiags(c * v,0,N - 1,N - 1) * D - 2 * b * spdiags(u(2:N),0,N - 1,N - 1) * ic;I(n,:)];
        dy = -[P Q;Jf Ju] \ R; du = dy(n + 1:end); f = f + dy(1:n); u = u + du;
    end
    H(:,end + 1) = u; %#ok<AGROW>
    if norm(du,inf) < 1e-9, s = (4 * u(2) - u(3)) / (2 * h); return; end
end
error('Нет сходимости на сетке N=%d',N);
end