function [x,H] = secants(fun,a,x)
H = [a x]; fa = fun(a);
for k = 1:40
    fx = fun(x);
    if fx == 0, return; end
    d = -fx * (x - a) / (fx - fa); a = x; fa = fx; x = x + d; H(end + 1) = x; %#ok<AGROW>
    if abs(d) < 1e-9, return; end
end
error('Не сошлись секущие');
end