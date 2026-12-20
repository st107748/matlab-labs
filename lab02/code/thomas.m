function u = thomas(a,b,c,d)
% Прогонка. Векторы длины n, a(1) и c(n) не используются.
n = numel(d);
for i = 2:n
    t = a(i) / b(i - 1);
    b(i) = b(i) - t * c(i - 1); d(i) = d(i) - t * d(i - 1);
end
u = d; u(n) = d(n) / b(n);
for i = n - 1:-1:1, u(i) = (d(i) - c(i) * u(i + 1)) / b(i); end
end