% Раздел 7. Диффузия с нулевыми граничными условиями.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
N = 160; h = 1 / N; x = (0:N)' * h; r = 10; tau = r * h ^ 2;
u = double(x > .25 & x < .75); u(x == .25 | x == .75) = .5;
labfig(1120,480); tiledlayout(1,2);
for a = [.49 .51]
    nexttile; v = u; n = 0; t = 0;
    while t < .1 - 1e-14 && max(abs(v)) <= 10
        dt = min(a * h ^ 2,.1 - t); t = t + dt; n = n + 1;
        v(2:N) = v(2:N) + dt / h ^ 2 * lap(v(2:N));
        if a < .5 && (ismember(n,[1 50 500 2000]) || t >= .1 - 1e-14)
            plot(x,v,'DisplayName',sprintf('t = %.3g',t)); hold on
        end
    end
    if a > .5, plot(x,v,'DisplayName',sprintf('n = %d',n)); end
    xlabel('x'); ylabel('u'); title(sprintf('r = %.2f',a)); legend('Location','best');
end
f9 = finishfig('fig09_ftcs','Явная схема');
labels = {'Неявный Эйлер','Кранк–Николсон','SDIRK2'}; g = 1 - 1 / sqrt(2);
V = repmat(u(2:N),1,3); TV = ones(21,3); K = 1:10 * N;
bk = 2 ./ (pi * K) .* (cos(pi * K / 4) - cos(3 * pi * K / 4));
labfig(1380,920); tiledlayout(2,3);
for k = 1:20
    V(:,1) = implicit(V(:,1),r);
    V(:,2) = implicit(V(:,2) + r / 2 * lap(V(:,2)),r / 2);
    w = implicit(V(:,3),g * r);
    V(:,3) = implicit(V(:,3) + (1 - g) * r * lap(w),g * r);
    U = [zeros(1,3);V;zeros(1,3)];
    TV(k + 1,:) = sum(abs(U(2:end,:) - U(1:end - 1,:))) / 2;
    if ismember(k,[1 2 5 20])
        exact = sin(x * (pi * K)) * (bk .* exp(-(pi * K) .^ 2 * k * tau))';
        nexttile; plot(x,[exact U]); title(sprintf('n = %d',k)); xlabel('x'); ylabel('u'); legend([{'Ряд Фурье'} labels],'FontSize',8,'Location','southoutside','NumColumns',2);
    end
end
nexttile([1 2]); plot(0:20,TV,'o-'); xlabel('Шаг'); ylabel('TV / TV_0'); legend(labels);
f10 = finishfig('fig10_implicit','Сравнение с рядом Фурье и вариация');
E = max(abs(U - exact)); z = -4 * r * cos(pi * h / 2) ^ 2;
for j = 1:3, G(j) = rstep(j + 3,z); end
s = struct('n_ftcs_051',n,'G_cn',G(2),'tvmax_cn',max(TV(2:end,2)),'err_ie_20',E(1),'err_cn_20',E(2),'err_sdirk2_20',E(3));
txt = ['## 5. Диффузия' newline newline ...
sprintf('Для прямоугольного импульса с половинными значениями на разрывах предельный параметр r = 1/(2cos²(πh/2)) ≈ %.7g. При r = 0.49 последний шаг укорочен до t = 0.1. При r = 0.51 порог 10 превышен на шаге %d. У старших гармоник множитель 1−4r sin²(kπh/2) меньше −1, поэтому возмущение чередует знак и растёт.',1 / (2 * cos(pi * h / 2) ^ 2),n) f9 ...
sprintf('Неявные стадии решаем прогонкой. Эталон — ряд Фурье с %d слагаемыми. При r = 10 и τ = %.8g быстрой моде соответствует z = %.8g. Порядок строк соответствует легенде без эталона.',10 * N,tau,z) f10 ...
mdtable('№|G|Ошибка ∞ на шаге 20|max TV/TV₀ за шаги 1–20',[(1:3)' G' E' max(TV(2:end,:))']) ...
'У схемы Кранка–Николсон множитель близок к −1. Коротковолновые компоненты скачка долго меняют знак и создают локальные осцилляции. Неявный Эйлер и SDIRK2 подавляют эти моды быстрее. Для явного переноса шаг пропорционален h, для явной диффузии — h².'];
end

function v = lap(u)
v = [0;u(1:end - 1)] - 2 * u + [u(2:end);0];
end

function v = implicit(rhs,r)
e = ones(size(rhs)); v = thomas(-r * e,(1 + 2 * r) * e,-r * e,rhs);
end