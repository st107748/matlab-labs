function [G,J] = pseudoRhs(u,h)
% Вектор u состоит только из внутренних узлов.
n = numel(u); v = [0;u;1];
f = h * (cumsum(u) - u / 2);
D = (v(3:end) - v(1:end - 2)) / (2 * h);
G = (v(3:end) - 2 * u + v(1:end - 2)) / h ^ 2 + f .* D / 2;
if nargout > 1
    I = eye(n); B = diag(ones(n - 1,1),1);
    J = (B + B' - 2 * I) / h ^ 2 + f .* (B - B') / (4 * h) + h / 2 * D .* (tril(ones(n)) - I / 2);
end
end