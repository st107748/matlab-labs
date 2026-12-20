% Раздел 8. Гармонический осциллятор.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
A = [0 1;-4 0]; h = pi / 20; t = (0:400) * h; names = odeNames();
labfig(1140,700); tiledlayout(2,3); E = zeros(401,6);
for m = 1:6
    U = trajectory(m,[1;0],h,400,A); q = U(1,:); v = U(2,:);
    E(:,m) = (v .^ 2 + 4 * q .^ 2)' / 2; nexttile
    plot(q(1:101),v(1:101),'.-',cos(2 * t(1:101)),-2 * sin(2 * t(1:101)),'--');
    xlabel('q'); ylabel('p'); title(names{m}); legend('Метод','Точно','Location','best');
end
f1 = finishfig('fig06_phase_portraits','Первые пять периодов');
Em = E(:,6) - 2 * h * (q .* v)'; drift = abs(E(end,:) ./ E(1,:) - 1);
dm = abs(Em(end) / Em(1) - 1);
labfig; tiledlayout(1,2); nexttile; semilogy(t / pi,E);
xlabel('t/T_0'); ylabel('E'); legend(names,'Location','southwest');
nexttile; plot(t / pi,E(:,6),t / pi,Em,'--'); xlabel('t/T_0'); ylabel('Энергия'); legend('E','Модифицированная');
f2 = finishfig('fig07_energy','Энергия за двадцать периодов');
w = [1.99;2;2.01];
for j = 1:3
    U = trajectory(6,[1;0],w(j) / 2,400,A); amp(j) = max(abs(U(1,:)));
end
s = struct('E_drift_euler_expl',drift(1),'E_drift_trapz',drift(5),'E_drift_sympl',drift(6),'Emod_drift_sympl',dm);
txt = ['## 6. Осциллятор' newline newline ...
'Проверяем фазу и энергию при τ = T₀/20. Явный и модифицированный Эйлер раскручивают спираль, неявный гасит её. РК4 слабо уменьшает радиус. Трапеции сохраняют энергию, а симплектический Эйлер ограничивает её колебания.' f1 f2 ...
'При b = ω₀τ матрица шага имеет строки (1−b², τ) и (−τω₀², 1). Определитель равен 1, след равен 2−b². Условие abs(след) ≤ 2 даёт b ≤ 2. При b = 2 есть кратный корень −1 и жорданов блок, поэтому спектральное условие на границе не гарантирует ограниченности. При b < 2 движение ограничено, при b > 2 рост экспоненциальный.' ...
mdtable('ω₀τ|max abs(q), 400 шагов',[w amp']) ...
'Подставим Q = q+τP в 2Ẽ. Получим P²+ω₀²(q²+τqP). Так как P = p−τω₀²q, это равно Pp+ω₀²q² = p²+ω₀²q²−τω₀²qp. Инвариант сохраняется точно в вещественной арифметике. Дрейф в сводке определён как модуль относительного изменения между началом и концом.' ...
sprintf(' Максимальное относительное отклонение Ẽ равно %.3g.',max(abs(Em / Em(1) - 1)))];
end