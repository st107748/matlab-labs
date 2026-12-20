function [tbl,p,q,e] = iterstats(H,ref)
% Одно приближение в столбце.
e = max(abs(H - ref),[],1)'; k = (0:numel(e) - 1)';
q = nan(size(e)); p = q;
for i = 1:numel(e) - 1
    if min(e(i:i + 1)) > 1000 * eps(max(1,norm(ref,inf)))
        q(i) = e(i + 1) / e(i);
        if i > 1 && isfinite(q(i - 1)), p(i) = log(q(i)) / log(q(i - 1)); end
    end
end
if size(H,1) == 1
    tbl = mdtable('k|Приближение|e|p|q',[k H' e p q]);
else
    tbl = mdtable('k|e∞|p|q',[k e p q]);
end
p = p(isfinite(p)); q = q(isfinite(q));
end