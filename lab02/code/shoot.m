function [r,d,U,stop] = shoot(s,b,L,h,c)
% Пристрелка. Столбцы соответствуют независимым начальным данным.
Y = zeros(6,numel(s)); Y(3,:) = s; Y(6,:) = 1;
F = @(y) [y(2,:); y(3,:); -c * y(1,:) .* y(3,:) + b * (y(2,:) .^ 2 - 1); ...
    y(5,:); y(6,:); -c * (y(1,:) .* y(6,:) + y(3,:) .* y(4,:)) + 2 * b * y(2,:) .* y(5,:)];
n = round(L / h); stop = L;
if nargout > 2, U = zeros(6,n + 1); U(:,1) = Y; end
for i = 1:n
    Y = rkstep(F,Y,h);
    if nargout > 2
        U(:,i + 1) = Y;
        if any(~isfinite(Y)) || abs(Y(2)) > 1e10, stop = i * h; break; end
    end
end
r = Y(2,:) - 1; d = Y(5,:);
end