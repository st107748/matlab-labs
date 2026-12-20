% Раздел 6. Порядок методов задачи Коши.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
N = 10 * 2 .^ (0:5)'; h = 1 ./ N; names = odeNames(); E = zeros(6); B = zeros(6,2);
for j = 1:6
    n = N(j);
    for m = 1:5
        y = trajectory(m,1,1 / n,n,-4);
        E(j,m) = abs(y(end) - exp(-4));
        if m <= 2
            y = trajectory(m,1,4 * pi / (5 * n),n,5i); B(j,m) = abs(y(end));
        end
    end
    U = trajectory(6,[1;0],pi / n,n,[0 1;-4 0]);
    E(j,6) = max(abs(U(1,:) - cos(2 * pi * (0:n) / n)));
end
[p,t1] = orders(h,E(:,1:5),names,{4:6});
[p6,t2] = orders(pi * h,E(:,6),names(6),{4:6});
hf = h(end) * 2 .^ (-(0:8)'); ef = zeros(size(hf));
for j = 1:numel(hf)
    y = trajectory(3,1,hf(j),round(1 / hf(j)),-4);
    ef(j) = abs(y(end) - exp(-4));
end
idx = find(ef(2:end) > ef(1:end - 1) / 8,1);
labfig(1120,480); tiledlayout(1,2); nexttile
loglog(h,E(:,1:5),'o-'); hold on; loglog(pi * h,E(:,6),'s-');
xlabel('τ'); ylabel('E'); legend(names,'Location','southeast'); title('Затухание и осциллятор');
nexttile; loglog(hf,ef,'o-',hf,ef(1) * (hf / hf(1)) .^ 4,'--');
xlabel('τ'); ylabel('E'); legend('РК4','Наклон 4','Location','northwest'); title('Предел точности');
fig = finishfig('fig04_ode_order','Порядки методов ОДУ');
s = struct('p_euler_expl',p(1),'p_heun',p(2),'p_rk4',p(3),'p_euler_impl',p(4), ...
'p_trapz',p(5),'p_sympl',p6,'tau_rk4_plateau',hf(idx));
txt = ['## 4. Задача Коши' newline newline ...
'Для пяти методов сравниваем y(1) с exp(−4). Для симплектического Эйлера берём максимум ошибки координаты за период π, поскольку в конце периода касание орбит скрывает ошибку.' fig ...
sprintf('При τ ≈ %.6g у РК4 начинается потеря четвёртого порядка (при следующем делении шага ошибка уменьшается менее чем в 8 раз). Округление накапливается с числом шагов.\n\n',hf(idx)) ...
t1 t2 mdtable('τ РК4|Ошибка',[hf ef]) ...
'Для y′ = iωy подстановка в явные стадии даёт G₁ = 1+z и G₂ = 1+z+z²/2. При z = ib квадраты модулей равны 1+b² и 1+b⁴/4. При любом ненулевом шаге оба больше единицы. В таблице приведены модули после двух оборотов.' ...
mdtable('τ|Явный Эйлер|Модифицированный Эйлер',[4 * pi * h / 5 B])];
end