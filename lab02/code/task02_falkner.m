% Раздел 4. Ветви Фолкнера–Скэна.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
s0 = shootNewton(.47,0,10,.01,1);
B = [0:-.01:-.19 -.195 -.198 -.1985 -.1988 -.1989]'; a = s0;
for j = 1:numel(B)
    [a,H] = shootNewton(a,B(j),10,.01,1); top(j,1) = a; cnt(j,1) = numel(H) - 1;
end
sv = s0;
for b = -.02:-.02:-.12, sv = shootNewton(sv,b,10,.01,1); end
bp = 0:.02:1; sp = nan(size(bp)); sp(1) = s0;
for j = 2:numel(bp)
    a = sp(j - 1); [v,~,ok] = shootNewton(a,bp(j),10,.01,1);
    if ~ok || v < 0 || abs(v - a) > .1
        v = shootNewton(2 * a - sp(j - 2),bp(j),10,.01,1);
    end
    sp(j) = v;
end
assert(all(isfinite(sp)));
[bs,H] = secants(@(b) shoot(0,b,10,.01,1),-.18,-.19);
[tab,p,~,e] = iterstats(H,bs);
S = (.05:-.01:-.14)'; curve = zeros(size(S)); guess = bs;
for j = 1:numel(S)
    guess = secants(@(b) shoot(S(j),b,10,.01,1),guess,guess + .001);
    curve(j) = guess;
end
low = curve(16); I = 2:5; C = sqrt(curve(I) - bs) \ S(I);
labfig(1410,500); tiledlayout(1,3); nexttile
plot([fliplr(bp) B(2:end - 1)'],[fliplr(sp) top(2:end - 1)'],'-',curve,S,'o-');
xlabel('β'); ylabel('s = f″(0)'); title('Полная кривая'); legend('Верхняя ветвь','Продолжение по s','Location','southeast'); nexttile
plot([fliplr(bp) B(2:end - 1)'],[fliplr(sp) top(2:end - 1)'],'-',curve,S,'o-',curve(1:6),C * sqrt(max(0,curve(1:6) - bs)),'--');
xlim([-.201 -.17]); xlabel('β'); ylabel('s = f″(0)'); title('Область отрыва'); legend('Верхняя ветвь','Продолжение по s','Корневой закон','Location','southeast');
nexttile; pairs = [1 sp(end);-.12 sv;0 s0;bs 0;low -.1];
for j = 1:5
    [~,~,U] = shoot(pairs(j,2),pairs(j,1),10,.01,1);
    plot(0:.01:10,U(2,:)); hold on
end
back = find(U(2,:) < 0,1,'last') * .01;
xlabel('η'); ylabel('f′'); legend('β = 1','β = −0.12','β = 0','Отрыв','s = −0.1','Location','southeast');
f4 = finishfig('fig04_falkner_skan','Ветви и профили скорости');
L = (6:2:14)'; gridS = .5:.01:3;
for j = 1:5
    sol = shootNewton(sp(end),1,L(j),.01,1);
    a = gridS; good = false(size(a)); active = true(size(a));
    for k = 1:40
        ids = find(active); if isempty(ids), break; end
        [r,d] = shoot(a(ids),1,L(j),.01,1);
        step = r ./ d; a(ids) = a(ids) - step;
        done = abs(step) < 1e-9;
        good(ids(done)) = abs(a(ids(done)) - sol) < 1e-6;
        active(ids(done | ~isfinite(step))) = false;
    end
    [~,ix] = min(abs(gridS - sol)); assert(good(ix));
    lo = ix; hi = ix;
    while lo > 1 && good(lo - 1), lo = lo - 1; end
    while hi < numel(a) && good(hi + 1), hi = hi + 1; end
    bounds(j,:) = gridS([lo hi]);
end
labfig; tiledlayout(1,2); nexttile; plot(L,bounds,'o-'); xlabel('η_∞'); ylabel('s_0'); legend('Левая граница','Правая граница');
nexttile; semilogy(0:numel(e) - 1,e,'o-'); xlabel('k'); ylabel('Ошибка β'); legend('Секущие');
f5 = finishfig('fig05_fs_basin','Интервал сходимости и поиск отрыва');
s = struct('s_fs_var',sv,'beta_sep',bs,'C_fold',C,'beta_lower',low,'basin_lo_10',bounds(3,1),'basin_hi_10',bounds(3,2));
txt = ['## 2. Уравнение Фолкнера–Скэна' newline newline ...
'Продолжаем решение от β = 0, затем меняем ролями β и s. Дифференцирование по s даёт g‴ = −fg″−f″g+2βf′g′ с начальными данными (0,0,1). Пристрелка использует h = 0.01 и η∞ = 10.' f4 ...
sprintf('При β = 0 получено %.10g против √2 sБ = %.10g. При β = −0.12 с шагом продолжения −0.02 получено %.9g. На нижней ветви при s = −0.1 скорость отрицательна от стенки до η ≈ %.3g.',s0,sqrt(2) * shootNewton(1,0,10,.01,.5),sv,back) ...
mdtable('β|s|Итерации',[B top cnt]) ...
sprintf('Вблизи поворота φₛ стремится к нулю, число итераций растёт. Прочерк при −0.1989 означает отсутствие сходимости. При s = 0 секущие дают βs = %.10g, последняя оценка порядка %.4g. Наклон s по √(β−βs) на s = 0.01…0.04 равен %.6g.',bs,p(end),C) ...
tab mdtable('s|β',[S curve]) f5 mdtable('η∞|Левая граница|Правая граница',[L bounds]) ...
'Для β = 1 проверены старты от 0.5 до 3 через 0.01, максимум 40 итераций. Выбран связный интервал вокруг физического корня. Растущее возмущение порядка η² сужает его при удалении правой границы.'];
end