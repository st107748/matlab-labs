function [u,peak] = transport(u,C,m,n,limit)
if nargin < 5, limit = inf; end
if nargout > 1, peak = zeros(n + 1,1); peak(1) = max(abs(u)); end
for j = 1:n
    u = fluxStep(u,C,m);
    if nargout > 1
        peak(j + 1) = max(abs(u));
        if peak(j + 1) > limit, peak = peak(1:j + 1); return; end
    end
end
end