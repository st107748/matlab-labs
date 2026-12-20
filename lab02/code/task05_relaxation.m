% Раздел 7. Колебательная релаксация NO.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
R = 8.314462618 / .0300061; c = 2.5 * R; th = 2740; mu = 15.003;
A = 1.16e-3 * sqrt(mu) * th ^ (4 / 3); B = .015 * mu ^ .25;
ev = @(T) R * th ./ expm1(th ./ T); Tv = @(e) th ./ log1p(R * th ./ e);
cv = @(T) ev(T) .^ 2 .* exp(th ./ T) ./ (R * T .^ 2);
tau = @(T) exp(A * (T .^ (-1 / 3) - B) - 18.42) ./ (.5 * T / 3000);
y0 = [3000;ev(300)]; E = [c 1] * y0; Te = 3000;
for j = 1:30
    d = (E - c * Te - ev(Te)) / (c + cv(Te)); Te = Te + d;
    if abs(d) < 1e-10, break; end
end
te = tau(Te); le = -(1 + cv(Te) / c) / te;
F = @(y) rate(y,c,A,ev,cv,tau);
t = [0 te * logspace(-3,log10(20),200)]; labels = {'Неявный Эйлер','Трапеции','SDIRK2'};
for m = 1:3
    Y = integrate(F,y0,t,m);
    drift(m,1) = max(abs([c 1] * Y / E - 1));
end
for j = 1:numel(t), [~,J] = F(Y(:,j)); lam(j) = trace(J) * te; end
labfig; tiledlayout(1,2); nexttile
semilogx(t(2:end) / te,Y(1,2:end),t(2:end) / te,Tv(Y(2,2:end))); hold on; yline(Te,'--');
xlabel('t / τ_{eq}'); ylabel('Температура, К'); legend('T','T_v','T_{eq}','Location','best');
nexttile; semilogx(t(2:end) / te,lam(2:end)); xlabel('t / τ_{eq}'); ylabel('λ τ_{eq}'); legend('SDIRK2');
f10 = finishfig('fig10_relaxation','Температуры и собственное число');
x = -5:.01:3; y = -5:.01:5; z = x + 1i * y'; labfig(1050,490); tiledlayout(1,3);
for m = 1:3
    nexttile; V = abs(rstep(m + 3,z));
    imagesc(x,y,double(V <= 1)); axis xy equal tight; hold on; colormap([1 1 1;.8 .91 .98]);
    contour(x,y,V,[1 1],'Color',[0 .25 .5]); xlabel('Re z'); ylabel('Im z'); title(labels{m}); legend('|G| = 1','Location','south');
    limit(m,1) = abs(rstep(m + 3,-1e16));
end
f11 = finishfig('fig11_sdirk2_region','Устойчивость неявных схем');
ee = ev(Te) * (1 + 1e-6); init = [(E - ee) / c;ee]; labfig(850,460);
for m = 1:3
    Y = integrate(F,init,(0:40) * 100 / abs(le),m);
    w = Tv(Y(2,:)) - Te; plot(0:40,w / w(1),'o-'); hold on
    ratio(m,1) = w(2) / w(1);
end
xlabel('Шаг n'); ylabel('ΔT_v(n) / ΔT_v(0)'); legend(labels);
f12 = finishfig('fig12_lt_sawtooth','Затухание малой добавки к энергии');
s = struct('T_eq',Te,'tau_eq',te,'lam_eq',le);
txt = ['## 5. Релаксация NO' newline newline ...
'Плотность постоянна, поэтому давление в атмосферах равно 0.5T/3000. Уравнение cT+ε(T)−E = 0 решаем методом Ньютона с производной c+cᵥ. Для Q получаем Qₜ = cᵥ/τVT + Q(1/T+A/(3T^(4/3))), Qₑ = −1/τVT. Строки якобиана пропорциональны, его ненулевое собственное число равно следу.' f10 ...
sprintf('Равновесие достигается при %.7g К. На геометрической сетке из 200 шагов λτeq меняется от %.6g до %.6g. Сохранение энергии следует из (c,1)F = 0. В таблице приведены неявный Эйлер, трапеции и SDIRK2.',Te,lam(1),lam(end)) ...
mdtable('Макс. относительный дрейф E|Модуль G(−10¹⁶)|Отношение отклонений на шаге 1',[drift limit ratio]) ...
f11 'Из двух стадий SDIRK2 получаем G = (1+(1−2γ)z)/(1−γz)². При z → −∞ предел равен нулю. На рисунке голубым отмечена область устойчивости.' f12 ...
'При τ = 100/abs(λeq) трапеции дают множитель около −0.961, поэтому температурная поправка меняет знак. Обе L-устойчивые схемы быстро подавляют отклонение.'];
end

function [f,J] = rate(y,c,A,ev,cv,tau)
T = y(1); t = tau(T); Q = (ev(T) - y(2)) / t;
f = [-1 / c;1] * Q;
J = [-1 / c;1] * [cv(T) / t + Q * (1 / T + A / (3 * T ^ (4 / 3))) -1 / t];
end

function Y = integrate(F,u,t,m)
Y = zeros(2,numel(t)); Y(:,1) = u; g = 1 - 1 / sqrt(2);
for i = 2:numel(t)
    h = t(i) - t(i - 1);
    switch m
        case 1, v = stage(F,u,u,h);
        case 2, v = stage(F,u,u + h * F(u) / 2,h / 2);
        case 3
            w = stage(F,u,u,g * h);
            v = stage(F,u,u + (1 - g) * h * F(w),g * h);
    end
    u = v; Y(:,i) = u;
end
end

function v = stage(F,v,rhs,h)
for i = 1:50
    [f,J] = F(v); d = (eye(2) - h * J) \ (rhs + h * f - v); v = v + d;
    if max(abs(d) ./ max(1,abs(v))) < 1e-13, return; end
end
error('Не сошлась неявная стадия');
end