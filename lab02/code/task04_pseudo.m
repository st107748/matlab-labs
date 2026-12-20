% Раздел 6. Установление.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
N = 88; h = 10 / N; x = (1:N - 1)' * h; u0 = tanh(x); ns = [50 100 200 400 N];
labfig(930,480);
for j = 1:5
    n = ns(j); [u,H] = wallSolve(n,10,.5,0,false); ref = u(2:end - 1);
    [~,J] = pseudoRhs(ref,10 / n); lam = eig(J);
    spec(j,:) = [n min(real(lam)) max(real(lam)) max(abs(lam)) / min(abs(lam)) -4 * (n / 10) ^ 2 max(abs(imag(lam)))];
    plot(real(lam),j * ones(size(lam)),'.','DisplayName',sprintf('N = %d',n)); hold on
end
yticks(1:5); yticklabels(string(ns)); ylim([0 6]); xlabel('Re λ'); ylabel('N'); legend('Location','southwest');
f7 = finishfig('fig07_spectrum','Спектры на разных сетках');
tc = 2 / abs(spec(end,2)); I = eye(N - 1); labfig(1160,510); tiledlayout(1,2); nexttile
steps = [.98 * tc 1.02 * tc 1 10 100 10]; labels = {'ЯЭ 0.98τкр','ЯЭ 1.02τкр','НЭ 1','НЭ 10','НЭ 100','Трапеции 10'};
for j = 1:6
    dt = steps(j); u = u0; G = pseudoRhs(u,h); res = norm(G,inf);
    for k = 1:100000
        prev = u;
        if j <= 2
            u = u + dt * G;
        else
            a = dt / (1 + (j == 6)); rhs = u + (dt - a) * G;
            for it = 1:50
                [g,J] = pseudoRhs(u,h); du = (I - a * J) \ (rhs + a * g - u); u = u + du;
                if norm(du,inf) < 1e-9, break; end
            end
            assert(it < 50);
        end
        G = pseudoRhs(u,h); res(end + 1) = norm(G,inf); %#ok<AGROW>
        if (j == 6 && k == 300) || (j ~= 6 && res(end) < 1e-6) || norm(u,inf) > 1e6, break; end
    end
    counts(j,:) = [dt k res(end)]; loglog(1:k + 1,res,'DisplayName',labels{j}); hold on
end
xlabel('n + 1'); ylabel('Норма G'); legend('Location','best');
e = prev - ref; e1 = u - ref; q = (e1' * e) / (e' * e);
nexttile; plot(x,e,x,e1,'--'); xlabel('η'); ylabel('Ошибка'); legend('n = 299','n = 300');
f8 = finishfig('fig08_pseudotime','Невязки и смена знака ошибки');
wall = @(w) (4 * w(1) - w(2)) / (2 * h);
u = u0; v = u0;
for k = 1:6
    [G,J] = pseudoRhs(u,h); u = u + (1e-12 * I - J) \ G;
    [G,J] = pseudoRhs(v,h); v = v - J \ G;
    trace(k,:) = [k wall(u) wall(v) abs(wall(u) - wall(v))];
    if k < size(H,2), assert(abs(wall(v) - wall(H(2:end - 1,k + 1))) < 1e-8); end
end
labfig(890,510); starts = [double(x >= 5) sin(pi * x / 20) .^ 8]; labels = {'Ньютон (а)','Установление (а)','Ньютон (б)','Установление (б)'};
for j = 1:4
    u = starts(:,ceil(j / 2)); dt = .1; res = norm(pseudoRhs(u,h),inf);
    maxSteps = 40;
    if mod(j,2) == 0, maxSteps = 2000; end
    for k = 1:maxSteps
        [G,J] = pseudoRhs(u,h);
        if mod(j,2) == 1, du = -J \ G; else, du = (I / dt - J) \ G; end
        u = u + du; res(end + 1) = norm(pseudoRhs(u,h),inf); %#ok<AGROW>
        if res(end) < 1e-6, break; end
        dt = dt * res(end - 1) / res(end);
    end
    if mod(j,2) == 0, assert(res(end) < 1e-6); end
    bad(j,:) = [k res(end)]; semilogy(0:k,res,'o-'); hold on
end
xlabel('Итерация'); ylabel('Норма G'); legend(labels,'Location','best');
f9 = finishfig('fig09_globalization','Два начальных профиля');
s = struct('lam_max',spec(end,2),'lam_min',spec(end,3),'n_explicit',counts(1,2), ...
'n_ie_1',counts(3,2),'n_ie_100',counts(5,2),'q_trapz',q,'n_ser_a',bad(2,1),'n_ser_b',bad(4,1));
txt = ['## 4. Метод установления' newline newline ...
'Ищем стационарное решение u̇ = G(u). Для внутренних неизвестных f = Hu, H имеет h под диагональю и h/2 на ней. Поэтому J = D₂ + diag(f)D₁/2 + diag(D₁u)H/2, где D₁ и D₂ — центральные разности. На рисунке спектры разнесены по строкам для сравнения.' f7 ...
mdtable('N|λmax|λmin|Жёсткость|−4/h²|max мнимой части по модулю',spec) ...
sprintf('Спектр отрицателен, быстрая мода растёт по модулю как h⁻². Для N = 88 предельный шаг равен %.8g. В таблице последовательно даны два явных расчёта, три неявных и трапеции. Порог невязки 10⁻⁶, разрушением считаем норму u выше 10⁶.',tc) ...
mdtable('τ|Шаги|Конечная невязка',counts) f8 ...
sprintf('При τ = 10 скалярная проекция соседних ошибок даёт q = %.9g. У трапеций G → −1, поэтому быстрые моды почти без затухания меняют знак. Неявный Эйлер подавляет их. Деление уравнения линеаризованного шага на τ даёт (I/τ−J)Δu = G. При τ = 10¹² остаётся малая поправка к шагу Ньютона.',q) ...
mdtable('k|s при τ = 10¹²|s Ньютона|Разность',trace) f9 ...
'Строки идут в порядке легенды. Ньютон из обоих профилей за 40 шагов не достигает порога. Установление продолжаем до невязки ниже 10⁻⁶. Начальные профили — скачок при η = 5 и sin⁸(πη/20). При старте с τ = 0.1 шаг изменяется обратно пропорционально норме невязки. Это ограничивает начальные поправки и позволяет перейти к быстрым итерациям около решения.' ...
mdtable('Шаги|Конечная невязка',bad)];
end