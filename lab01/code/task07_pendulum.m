% Раздел 8. Нелинейный маятник.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
a = [1e-5 linspace(0.05,2.99,60) 2.8]; exact = 2 * ellipke(sin(a / 2) .^ 2);
T = []; n = 40;
while true
    v = periods(a,pi / n); T = [T;n pi / n v(end)]; %#ok<AGROW>
    if n >= 160 && max(abs(v ./ old - 1)) < 5e-7, break; end
    old = v; n = 2 * n; assert(n <= 10240);
end
% Дополнительная проверка неявных стадий на нелинейном маятнике.
check = zeros(6,2);
for m = 1:6
    U = trajectory(m,[2.8;0],pi / 400,400,[]);
    check(m,:) = [m U(1,end)];
end
labfig(820,500); plot(a(1:end - 1),exact(1:end - 1),'-',a(1:2:end - 1),v(1:2:end - 1),'o');
hold on; yline(pi,'--'); xlabel('θ_0, рад'); ylabel('T'); legend('Эллиптический интеграл','РК4','Малые колебания','Location','northwest');
fig = finishfig('fig08_pendulum_period','Зависимость периода от амплитуды');
s = struct('T_pend_num',v(end),'T_pend_ell',exact(end));
txt = ['## 7. Маятник' newline newline ...
'Из v²/2 = ω₀²(cos θ−cos θ₀) на четверти периода получаем dt = dθ/(2ω₀√(m−sin²(θ/2))), m = sin²(θ₀/2). Замена sin(θ/2) = √m sin φ даёт T = (4/ω₀)∫₀^{π/2}(1−m sin²φ)^(−1/2)dφ = 4K(m)/ω₀. При m → 0 получаем 2π/ω₀ = π.' fig ...
'Методом РК4 находим два последовательных изменения знака v после старта. Нули уточняем линейной интерполяцией и удваиваем расстояние между ними. Сходимость для θ₀ = 2.8 рад показана ниже.' ...
mdtable('T₀/τ|τ|Период',T) sprintf('При θ₀ = 10⁻⁵ рад получены %.9g и %.9g. С ростом амплитуды движение вблизи точки поворота замедляется и период растёт.',v(1),exact(1)) ...
' Дополнительно сравним координаты при t = π и τ = π/400. Методы перечислены в порядке раздела 6 методички. Для неявных шагов Ньютон начинает с явного прогноза и останавливается по норме поправки ниже 10⁻¹², максимум 50 итераций.' ...
mdtable('Метод №|Угол, рад',check)];
end

function T = periods(a,h)
u = [a;zeros(size(a))]; first = nan(size(a)); T = first;
for k = 1:ceil(12 / h)
    w = advance(3,u,h,[]);
    cross = u(2,:) .* w(2,:) <= 0 & u(2,:) ~= 0 & isnan(T);
    t = h * (k - 1 + u(2,:) ./ (u(2,:) - w(2,:)));
    done = cross & isfinite(first); T(done) = 2 * (t(done) - first(done));
    first(cross) = t(cross); u = w;
    if all(isfinite(T)), return; end
end
error('Не найден второй поворот');
end