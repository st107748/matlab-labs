function y = advance(m,y,h,A)
% Линейная система y' = A*y. Для маятника A — пустая матрица.
if isempty(A)
    F = @(u) [u(2,:);-4 * sin(u(1,:))];
else
    F = @(u) A * u;
end
switch m
    case 1
        y = y + h * F(y);
    case 2
        k = F(y); y = y + h * (k + F(y + h * k)) / 2;
    case 3
        y = rkstep(F,y,h);
    case {4,5}
        b = h / (1 + (m == 5)); rhs = y + (h - b) * F(y);
        if ~isempty(A)
            y = (eye(size(A)) - b * A) \ rhs; return
        end
        y = y + h * F(y);
        for k = 1:50
            d = (eye(2) - b * [0 1;-4 * cos(y(1)) 0]) \ (rhs + b * F(y) - y);
            y = y + d;
            if norm(d,inf) < 1e-12, return; end
        end
        error('Ньютон не сошёлся за 50 итераций');
    case 6
        v = F(y); y(2,:) = y(2,:) + h * v(2,:);
        y(1,:) = y(1,:) + h * y(2,:);
end
end