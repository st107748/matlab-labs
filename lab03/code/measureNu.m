function [nu,th,V] = measureNu(C)
[x,u] = advectionData(); n = numel(u); h = 1 / n;
moment = @(w) sum(w .* (x - sum(x .* w) / sum(w)) .^ 2) / sum(w);
for m = 1:3
    v = transport(u,C,m,round(n / abs(C))); V(:,m) = v; %#ok<AGROW>
    nu(m) = (moment(v) - moment(u)) / 2; %#ok<AGROW>
end
th = h / 2 * [1 - abs(C) (1 - C ^ 2) / abs(C) 0];
end