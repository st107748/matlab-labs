% Раздел 5. Конечно-разностный метод.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
cases = [100 10;200 10;400 10;800 10;320 8;600 15]; tables = '';
labfig(1120,510); tiledlayout(1,2); nexttile
for j = 1:6
    n = cases(j,1); L = cases(j,2);
    [~,P] = wallSolve(n,L,.5,0,true);
    [u,H,a] = wallSolve(n,L,.5,0,false);
    [t1,~,q,e1] = iterstats(P,u);
    [t2,p,~,e2] = iterstats(H,u);
    stats(j,:) = [n L numel(e1) - 1 q(end) numel(e2) - 1 p(end) a];
    tables = [tables sprintf('\n#### N = %d, η∞ = %g\n\nПикар\n',n,L) t1 'Ньютон' newline t2]; %#ok<AGROW>
    if j <= 4
        semilogy(0:numel(e1) - 1,e1,'o-','DisplayName',sprintf('Пикар %d',n)); hold on
        semilogy(0:numel(e2) - 1,e2,'s--','DisplayName',sprintf('Ньютон %d',n));
    end
end
xlabel('Итерация'); ylabel('Ошибка u'); legend('Location','northeast','NumColumns',2);
ns = 50 * 2 .^ (0:5)'; h = 10 ./ ns; ref = shootNewton(1,0,10,.01,.5);
for j = 1:6, [~,~,v(j,1)] = wallSolve(ns(j),10,.5,0,false); end
E = abs(v - ref); [pf,tbl] = orders(h,E,{'Трение на стенке'},{3:6});
nexttile; loglog(h,E,'o-'); xlabel('h'); ylabel('|s − s_{РК4}|'); legend('Разностная схема','Location','northwest');
fig = finishfig('fig06_fd_convergence','Итерации и сходимость по шагу');
data = [-.12 10;1 12;1 20];
for j = 1:3
    L = data(j,2); [~,H,a] = wallSolve(40 * L,L,1,data(j,1),false);
    data(j,3:4) = [size(H,2) - 1 a];
end
sv = .47;
for b = -.02:-.02:-.12, sv = shootNewton(sv,b,10,.01,1); end
s = struct('s_fd_400',stats(3,7),'p_fd',pf,'q_picard',stats(3,4),'n_newton_fd',stats(3,5),'s_fd_var',data(1,4));
txt = ['## 3. Конечно-разностная задача' newline newline ...
'При фиксированном f прогонкой решаем трёхдиагональную систему для u. В методе Ньютона одновременно уточняем f и u. Вариация нелинейных членов равна c(u′δf+fδu′)−2βuδu, где c = 1/2 для Блазиуса и 1 для Фолкнера–Скэна. Начальное приближение u = tanh η, uₙ = 1. Остановка при норме поправки ниже 10⁻⁹.' fig ...
mdtable('N|η∞|Шаги Пикара|q|Шаги Ньютона|p|s',stats) ...
'Пикар сходится линейно. При фиксированной границе q практически не зависит от сетки. Ньютон вблизи корня сходится квадратично. Трение вычислено как (4u₁−u₂)/(2h) и сопоставлено с пристрелкой на том же отрезке.' newline newline ...
tbl mdtable('β|η∞|Шаги Ньютона|s',data) ...
sprintf('При β = −0.12 отклонение от пристрелки равно %.4g. При β = 1 глобальный метод сохраняет сходимость даже на длинном интервале, так как оба граничных условия входят в систему сразу.',abs(data(1,4) - sv)) tables];
end