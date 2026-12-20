% Раздел 7. Множители перехода.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
x = -5:0.01:3; y = -5:0.01:5; z = x + 1i * y'; names = odeNames();
labfig(1100,780); tiledlayout(2,3,'TileSpacing','compact');
for m = 1:5
    R = abs(rstep(m,z)); nexttile
    imagesc(x,y,double(R <= 1)); axis xy equal tight; hold on
    colormap([1 1 1;0.80 0.91 0.98]); contour(x,y,R,[1 1],'Color',[0 0.27 0.55]);
    xlabel('Re z'); ylabel('Im z'); title(names{m}); legend('Граница','Location','south');
    if m <= 3
        zr(m) = -stableLimit(@(v) abs(rstep(m,-v)) <= 1,1,4);
    else
        left(m - 3) = max(R(:,x <= 0),[],'all');
    end
end
zi = stableLimit(@(v) abs(rstep(3,1i * v)) <= 1,1,4);
tm = stableLimit(@(h) max(abs(eig(advance(3,eye(2),h,[0 1;-4 0])))) <= 1,1,2);
q = 10 .^ (0:2:16)'; lim = abs([rstep(4,-q) rstep(5,-q)]);
nexttile; loglog(q,lim,'o-'); xlabel('−Re z'); ylabel('|G|'); title('Жёсткая мода'); legend(names(4:5),'Location','southwest');
fig = finishfig('fig05_stability_regions','Голубая заливка соответствует устойчивости');
s = struct('z_real_euler',zr(1),'z_real_heun',zr(2),'z_real_rk4',zr(3),'z_imag_rk4',zi, ...
'limG_euler_impl',lim(end,1),'limG_trapz',lim(end,2),'tau_max_rk4_osc',tm);
txt = ['## 5. Устойчивость' newline newline ...
'На сетке с шагом 0.01 применяем один шаг к единичному начальному значению. Голубая область отвечает ограниченному решению. Пересечения на осях уточняем делением отрезка пополам.' fig ...
'А-устойчивость означает, что вся левая полуплоскость включена в область устойчивости. Из уравнения неявного Эйлера (1−z)yₙ₊₁ = yₙ получаем G = 1/(1−z). При Re z ≤ 0 модуль знаменателя не меньше 1. Для трапеций G = (1+z/2)/(1−z/2), разность квадратов модулей знаменателя и числителя равна −2Re z ≥ 0. Пределы при z → −∞ равны 0 и −1. L-устойчивость требует дополнительно нулевого предела, поэтому ей обладает только неявный Эйлер.' newline newline ...
sprintf('Максимумы в левой полуплоскости на сетке равны %.8g и %.8g. Вещественные границы явных методов равны %.7g, %.7g и %.7g, мнимая граница РК4 равна %.8g i. По спектральному радиусу шага на двух базисных векторах τmax = %.9g, относительное отличие от √2 равно %.3g.',left,zr,zi,tm,abs(tm / sqrt(2) - 1)) ...
mdtable('−z|Неявный Эйлер|Трапеции',[q lim])];
end