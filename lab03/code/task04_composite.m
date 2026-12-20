% Раздел 6. Монотонность и консервативность.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
[x,~,C,names] = advectionData(); n = numel(x); K = round(n / abs(C)); t = (0:10 * K)' / K;
u = exp(-.5 * ((x - .15) / .02) .^ 2) + double(x >= .3 & x <= .4) + max(0,1 - 20 * abs(x - .55)) + sqrt(max(0,1 - 400 * (x - .75) .^ 2));
tv = @(v) sum(abs(v([2:end 1]) - v));
for m = 1:3
    v = u;
    for k = 1:numel(t)
        TV(k,m) = tv(v) / tv(u); top(k,m) = max(v); bot(k,m) = min(v); mass(k,m) = sum(v) / n;
        if k == K + 1, V1(:,m) = v; end
        if k < numel(t), v = fluxStep(v,C,m); end
    end
    V10(:,m) = v;
end
labfig(1310,880); tiledlayout(2,3);
for j = 1:2
    if j == 1, Y = V1; else, Y = V10; end
    nexttile; plot(x,[u Y]); xlabel('x'); ylabel('u'); title(sprintf('t = %dT',10 ^ (j - 1))); legend([{'Точно'} names],'FontSize',8,'Location','southoutside','NumColumns',2);
end
data = {TV,top,bot,mass - mass(1,:)}; labels = {'TV / TV_0','max u','min u','M − M_0'};
for j = 1:4
    nexttile; plot(t,data{j}); xlabel('t/T'); ylabel(labels{j}); legend(names,'Location','best');
end
fig = finishfig('fig08_composite','Составной профиль и его характеристики');
s = struct('tv10_upwind',TV(end,1),'tv10_lf',TV(end,2),'tvmax_lw',max(TV(:,3)),'max_lw',max(top(:,3)),'min_lw',min(bot(:,3)));
p = smoothTest(); nu = measureNu(C); dm = max(abs(mass - mass(1,:)));
txt = ['## 4. Разрывы и монотонность' newline newline ...
'Переносим гауссиан, прямоугольник, треугольник и полуэллипс. Масса сохраняется, поскольку поток через одну грань входит с противоположными знаками в две ячейки. Вариация учитывает и последнюю периодическую грань.' fig ...
mdtable('№|TV(10T)/TV₀|max TV/TV₀|max u|min u|max дрейф M',[(1:3)' TV(end,:)' max(TV)' max(top)' min(bot)' dm']) ...
'Коэффициенты γ+C/2, 1−2γ, γ−C/2 неотрицательны в полосе abs(C)/2 ≤ γ ≤ 1/2 на рис. 4. У Лакса–Вендроффа γ = C²/2 ниже этой полосы, поэтому возникают выбросы. У Лакса–Фридрихса средний вес нулевой, возможны мелкие чередования чётных и нечётных значений без роста полной вариации.' newline newline ...
'### Свойства схем' newline newline ...
'|Схема|Порядок|Измеренная νc|Масса|TV|Новые экстремумы|' newline '|---|---:|---:|---|---|---|' newline ...
sprintf('|Против потока|%.5g|%.6g|Сохраняется|Не растёт|Нет выбросов|\n',p(1),nu(1)) ...
sprintf('|Лакс–Фридрихс|%.5g|%.6g|Сохраняется|Не растёт|Возможны мелкие, в пределах диапазона|\n',p(2),nu(2)) ...
sprintf('|Лакс–Вендрофф|%.5g|%.6g|Сохраняется|Растёт на разрывах|Есть выбросы и провалы|\n',p(3),nu(3))];
end