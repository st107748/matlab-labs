% Раздел 3. Пристрелка для уравнения Блазиуса.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
[a,H{1}] = shootNewton(1,0,10,.01,.5);
[~,H{2}] = secants(@(x) shoot(x,0,10,.01,.5),1,.9);
delta = [.1 .01 sqrt(eps)];
for j = 1:3, [~,H{j + 2}] = shootNewton(1,0,10,.01,.5,delta(j)); end
labels = {'Ньютон','Секущие','δ = 0.1','δ = 0.01','δ = √ε'};
labfig(860,520); tableText = '';
for j = 1:5
    [tab,p,q,e] = iterstats(H{j},a);
    semilogy(0:numel(e) - 1,e,'o-'); hold on
    tableText = [tableText '**' labels{j} '**' newline tab]; %#ok<AGROW>
    if j == 2, ps = p(end); end
    if j == 3 || j == 4, qa(j - 2) = q(end); end
end
xlabel('Итерация k'); ylabel('|s_k − s_*|'); legend(labels,'Location','northeast');
f2 = finishfig('fig02_shooting_iterations','Сходимость пристрелки');
F = shoot(1,0,10,.01,.5) + 1; invs = F ^ (-1.5); crit = (3 / F) ^ 1.5;
start = [crit - .01;crit + .01;2];
for j = 1:3
    [r,d] = shoot(start(j),0,10,.01,.5); v(j,1) = start(j) - r / d;
end
[~,~,~,stop] = shoot(v(3),0,10,.01,.5);
L = (4:10)'; ref = shootNewton(.33,0,14,.005,.5);
for j = 1:7, sL(j,1) = shootNewton(.33,0,L(j),.005,.5); end
h = .2 * 2 .^ (-(0:4)'); refh = shootNewton(.33,0,10,.2 / 128,.5);
for j = 1:5, sh(j,1) = shootNewton(.33,0,10,h(j),.5); end
err = abs(sh - refh); [ph,th] = orders(h,err,{'Пристрелка РК4'},{2:5});
labfig; tiledlayout(1,2); nexttile; semilogy(L,abs(sL - ref),'o-');
xlabel('η_∞'); ylabel('Ошибка s'); legend('h = 0.005');
nexttile; loglog(h,err,'o-'); xlabel('h'); ylabel('Ошибка s'); legend('η_∞ = 10');
f3 = finishfig('fig03_shooting_errors','Две составляющие ошибки');
[~,~,U] = shoot(a,0,10,.01,.5); x = 0:.01:10; u = U(2,:);
labfig(850,480); plot(x,U(1:3,:)); xlabel('η'); ylabel('Значение'); legend('f','f′','f″','Location','northwest');
f1 = finishfig('fig01_blasius_profiles','Профили Блазиуса');
quad = @(y) .01 * (sum(y(2:end - 1)) + (y(1) + y(end)) / 2);
ds = 10 - U(1,end); k = find(u >= .99,1);
eta = x(k - 1) + .01 * (.99 - u(k - 1)) / (u(k) - u(k - 1));
s = struct('s_newton',a,'p_secant',ps,'q_fd_1',qa(1),'s_invariance',invs, ...
's0_crit',crit,'p_rk4_h',ph,'delta_star',ds,'eta_99',eta);
txt = ['## 1. Задача Блазиуса' newline newline ...
'Подбираем s из условия u(10) = 1. Для (f,u,v,g,w,z) производные равны (u,v,−fv/2,w,z,−(fz+vg)/2), начальные данные (0,0,s,0,0,1). Тогда φ = u(10)−1 и φ′ = w(10). Шаг РК4 равен 0.01, порог приращения равен 10⁻⁹. Разностная производная имеет ошибку O(δ+ε/δ), откуда δopt ≈ √ε.' f1 ...
sprintf('Толщина вытеснения по разности равна %.9g, по трапециям %.9g. Толщина потери импульса по трапециям %.9g, по 2s %.9g. Получены η₉₉ = %.8g и cf√Re = %.8g.\n\n',ds,quad(1 - u),quad(u .* (1 - u)),2 * a,eta,2 * a) ...
f2 'Для ошибок всех итераций использован корень Ньютона на той же сетке. Порядок и множитель оцениваются только до зоны округления. Последняя оценка секущих приближается к золотому сечению. Фиксированная разность приводит к линейной сходимости.' ...
mdtable('δ|q измеренный|δ/(6s)',[delta(1:2)' qa' delta(1:2)' / (6 * a)]) tableText ...
sprintf('Растяжение f(η) = aF(aη) даёт s = F′(10)^(−3/2) = %.10g, отличие от пристрелки %.3g. Из первой итерации s₁ = −s₀/2+3s₀^(1/3)/(2F′) следует sкр = %.9g. При старте 2 следующий расчёт разрушается при η ≈ %.3g (порог abs(u) > 10¹⁰).',invs,abs(invs - a),crit,stop) ...
mdtable('s₀|s₁',[start v]) f3 mdtable('η∞|s|Ошибка относительно 14',[L sL abs(sL - ref)]) th ...
sprintf('При η∞ = 10 и h = 0.005 отклонение от расчёта на [0,14] равно %.3g. Уточнение по h подтверждает четвёртый порядок, а расширение области устраняет ошибку замены условия на бесконечности.',abs(sL(end) - ref))];
end