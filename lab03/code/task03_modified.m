% Раздел 5. Схемная вязкость и дисперсия.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
[x,u,C,names] = advectionData(); N = numel(x); h = 1 / N; [nu,th,V] = measureNu(C);
labfig(1320,470); tiledlayout(1,3);
for m = 1:2
    width = sqrt(.03 ^ 2 + 2 * th(m)); ad = zeros(size(x));
    for q = -3:3, ad = ad + .03 / width * exp(-.5 * ((x - .5 + q) / width) .^ 2); end
    err(m,1) = norm(ad - V(:,m),inf);
    nexttile; plot(x,u,'k--',x,V(:,m),'-',x,ad,':','LineWidth',1.8);
    xlabel('x'); ylabel('u'); title(names{m}); legend('Перенос','Схема','Адвекция–диффузия','Location','best');
end
cs = [.2 .4 .5 .8 1]';
for j = 1:5
    [a,b] = measureNu(-cs(j)); values(j,:) = [a(1) b(1)];
end
nexttile; c = .2:.005:1; plot(c,(1 - c) / 2,c,(1 - c .^ 2) ./ (2 * c),c,0 * c); hold on
plot(cs,values(:,1) / h,'ko',.5,nu(2) / h,'ks',.5,nu(3) / h,'kd');
xlabel('|C|'); ylabel('ν_c / (|a|h)'); legend([names {'Замер ПП','Замер ЛФ','Замер ЛВ'}]); title('Второй момент');
f6 = finishfig('fig06_modified_equation','Вязкость и ширина гауссиана');
psi = @(p) -angle(1 - 1i * C * sin(p) - 2 * C ^ 2 * sin(p / 2) .^ 2) ./ (C * p);
limit = stableLimit(@(v) 1 - psi(v) <= .01,.01,pi); ppw = ceil(2 * pi / limit);
labfig(920,510);
for j = 1:4
    n = N * 2 ^ (j - 1); z = ((1:n)' - .5) / n; init = double(z > .25 & z < .75);
    v = transport(init,C,3,round(n / abs(C))); plot(z,v,'DisplayName',sprintf('N = %d',n)); hold on
    zone = z > .25 & z < .5 & abs(v - 1) > .01;
    stats(j,:) = [n max(v) - 1 max(z(zone)) - .25];
end
plot([.15 .25 .25 .49],[0 0 1 1],'k--','DisplayName','Точно'); xlim([.15 .49]);
xlabel('x'); ylabel('u'); legend('Location','southeast');
f7 = finishfig('fig07_lw_oscillations','Осцилляции за левым фронтом');
s = struct('err_ad_upwind',err(1),'nu_upwind',nu(1),'nu_lf',nu(2),'ppw_lw',ppw,'lw_overshoot',stats(1,2));
txt = ['## 3. Модифицированное уравнение' newline newline ...
'Сравниваем профиль через один период с периодической суммой гауссианов ширины √(σ²+2νct). Изменение второго центрального момента делим на 2T. Вдали от границ оно равно h²(2γ−C²) за шаг. Периодическое заворачивание хвостов слегка меняет оценку на конечном отрезке.' f6 ...
mdtable('Схема №|Измеренная νc|Теория|Ошибка относительно адвекции–диффузии',[(1:3)' nu' th' [err;NaN]]) ...
'Для схемы против потока получены следующие значения.' mdtable('Модуль C|Измеренная νc|Теория',[cs values]) ...
sprintf('Для Лакса–Вендроффа νc = 0, а μ = −ah²(1−C²)/6. Разложение фазы на рис. 3 даёт ψ ≈ 1−(1−C²)φ²/6. По полной формуле отставание не более 1%% при φ ≤ %.7g рад, то есть от %d ячеек на волну.',limit,ppw) f7 ...
mdtable('N|Выброс|Ширина зоны ошибки более 1% справа от фронта',stats) ...
'Короткие волны движутся медленнее фронта. При a = −1 они остаются справа от него. Зона осцилляций сужается, но максимальный выброс при уточнении не исчезает.'];
end