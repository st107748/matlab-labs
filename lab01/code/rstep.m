function y = rstep(m,z)
% Один шаг длины 1 на y' = z*y, y(0) = 1. Массив независимых задач.
y = ones(size(z)); F = @(u) z .* u;
switch m
    case 1
        y = y + F(y);
    case 2
        k = F(y); y = y + (k + F(y + k)) / 2;
    case 3
        y = rkstep(F,y,1);
    case 4
        y = y ./ (1 - z);
    case 5
        y = (y + F(y) / 2) ./ (1 - z / 2);
    case 6
        g = 1 - 1 / sqrt(2);
        Y1 = y ./ (1 - g * z);
        y = (y + (1 - g) * F(Y1)) ./ (1 - g * z);
end
end