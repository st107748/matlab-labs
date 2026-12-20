function a = stableLimit(test,a,b)
% Последнее устойчивое значение параметра на заданном отрезке.
assert(test(a) && ~test(b));
for k = 1:48
    mid = (a + b) / 2;
    if test(mid), a = mid; else, b = mid; end
end
end