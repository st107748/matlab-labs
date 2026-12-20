function [p,txt,local] = orders(h,E,names,windows)
% Столбцы E отвечают разным методам. Нули не участвуют в логарифмах.
h = h(:); E(E <= 0) = NaN;
local = [nan(1,size(E,2));log(E(1:end - 1,:) ./ E(2:end,:)) ./ log(h(1:end - 1) ./ h(2:end))];
txt = ''; p = zeros(1,size(E,2));
for j = 1:size(E,2)
    I = windows{min(j,numel(windows))};
    coef = polyfit(log(h(I)),log(E(I,j)),1); p(j) = coef(1);
    txt = [txt sprintf('**%s**. Наклон %.6g на шагах от %.6g до %.6g.\n', ...
        names{j},p(j),min(h(I)),max(h(I))) mdtable('Шаг|Ошибка|p',[h E(:,j) local(:,j)])]; %#ok<AGROW>
end
end