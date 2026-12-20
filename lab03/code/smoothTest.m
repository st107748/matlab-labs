function [p,tbl,h,E] = smoothTest()
[~,~,C,names] = advectionData(); N = 160 * 2 .^ (0:4)'; h = 1 ./ N; E = zeros(5,3);
for j = 1:5
    u = sin(2 * pi * ((1:N(j))' - .5) / N(j));
    for m = 1:3
        v = transport(u,C,m,round(N(j) / abs(C)));
        E(j,m) = max(abs(v - u));
    end
end
[p,tbl] = orders(h,E,names,{4:5});
end