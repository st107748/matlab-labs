% Раздел 3. Баланс потоков.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
[x,u,C,names] = advectionData(); n = numel(x); g = [abs(C) / 2 .5 C ^ 2 / 2 0];
R = u([2:end 1]); L = u([end 1:end - 1]);
for m = 1:4
    check(m) = norm(fluxStep(u,C,m) - (u - C / 2 * (R - L) + g(m) * (R - 2 * u + L)),inf);
end
[p,tbl,h,E] = smoothTest();
labfig(1310,520); tiledlayout(1,3);
for k = [1 10]
    nexttile; profiles(x,u,C,k,names);
end
nexttile; loglog(h,E,'o-'); xlabel('h'); ylabel('Ошибка ∞'); legend(names,'Location','northwest'); title('Синус, t = T');
f1 = finishfig('fig01_profiles','Перенос и порядок сходимости');
labfig(1320,890); tiledlayout(2,3);
for c = [.5 .8 1], nexttile; profiles(x,u,-c,1,names); end
nexttile
for m = 1:3
    [~,a] = transport(u,-1.25,m,round(n / 1.25));
    semilogy((0:numel(a) - 1) * 1.25 / n,a); hold on
    one(m,1) = norm(transport(u,-1,m,10 * n) - u,inf);
end
xlabel('t/T'); ylabel('max |u|'); legend(names,'Location','northwest'); title('|C| = 1.25');
nexttile([1 2]); j = 0;
for c = [.1 .5 .9]
    j = j + 1; [~,a] = transport(u,-c,4,floor(10 * n / c),10);
    t = (0:numel(a) - 1) * c / n; info(j,:) = [c t(end) a(end)];
    semilogy(t,a,'DisplayName',sprintf('|C| = %.1f',c)); hold on
end
xlabel('t/T'); ylabel('max |u|'); legend('Location','best'); title('Центральная схема');
f2 = finishfig('fig02_courant','Число Куранта и рост возмущений');
s = struct('p_upwind',p(1),'p_lf',p(2),'p_lw',p(3));
txt = ['## 1. Баланс потоков' newline newline ...
sprintf('Сравниваем разность потоков через грани и трёхточечную запись. Максимальное расхождение шага по четырём схемам %.3g. При модуле C = 1.25 все три схемы теряют устойчивость. Две схемы первого порядка размывают пик, а у Лакса–Вендроффа характер ошибки дисперсионный.',max(check)) f1 tbl f2 ...
'При C = −1 во всех трёх схемах γ = 1/2, остаётся только сосед справа. За период совершается N сдвигов. Ошибки после 10 периодов приведены в порядке легенды.' ...
mdtable('Схема №|Норма ошибки',[(1:3)' one]) ...
'Для центральной схемы квадрат модуля множителя равен 1+C²sin²φ. Даже при малом шаге возмущения растут, но порог может не достигаться к концу расчёта.' ...
mdtable('Модуль C|Последнее t/T|max abs(u)',info)];
end

function profiles(x,u,C,k,names)
plot(x,u,'k--'); hold on
for m = 1:3
    v = transport(u,C,m,round(k * numel(u) / abs(C))); plot(x,v);
end
xlabel('x'); ylabel('u'); title(sprintf('t = %dT, C = %g',k,C)); legend([{'Точно'} names],'Location','southoutside','NumColumns',2,'FontSize',8);
end