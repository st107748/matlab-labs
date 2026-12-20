function [s,hist,ok] = shootNewton(s,b,L,h,c,delta)
if nargin < 6, delta = 0; end
hist = s; ok = false;
for k = 1:40
    [r,d] = shoot(s,b,L,h,c);
    if delta > 0, d = (shoot(s + delta,b,L,h,c) - r) / delta; end
    step = -r / d; s = s + step; hist(end + 1) = s; %#ok<AGROW>
    if ~isfinite(s), break; end
    if abs(step) < 1e-9, ok = true; return; end
end
s = NaN;
end