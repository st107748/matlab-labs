% Раздел 3. Дифференцирование и округление.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
f = @(x) 1 ./ (1 + 4 * x .^ 2); x = 0.6; h = 10 .^ (-(0:40)' / 4);
d = 1 + 4 * x ^ 2; df = -8 * x / d ^ 2; d3 = 384 * x * (1 - 4 * x ^ 2) / d ^ 4;
D = [(f(x + h) - f(x)) ./ h, (f(x + h) - f(x - h)) ./ (2 * h), ...
   (f(x - 2 * h) - 8 * f(x - h) + 8 * f(x + h) - f(x + 2 * h)) ./ (12 * h)];
E = abs(D - df); names = {'Правая','Центральная','Пятиточечная'};
windows = {10:23,8:17,6:10};
[p,tbl] = orders(h,E,names,windows);
labfig(960,600); col = lines(3); hold on
for j = 1:3
    I = windows{j}; fit = polyfit(log(h(I)),log(E(I,j)),1);
    J = 36:41; B = exp(mean(log(E(J,j) .* h(J))));
    opt(j) = exp((log(B) - fit(2)) / (1 + p(j))); %#ok<AGROW>
    loglog(h,E(:,j),'o-','Color',col(j,:),'DisplayName',names{j},'MarkerSize',4);
    H = logspace(log10(opt(j) / 3),-0.5);
    loglog(H,exp(fit(2)) * H .^ p(j),'--','Color',col(j,:),'HandleVisibility','off');
    H = logspace(-10,log10(3 * opt(j)));
    loglog(H,B ./ H,':','Color',col(j,:),'LineWidth',2,'HandleVisibility','off');
end
set(gca,'XScale','log','YScale','log'); xlabel('h'); ylabel('|D f − f''|');
title('Штриховая линия — аппроксимация, пунктир — округление'); legend('Location','northwest');
fig = finishfig('fig01_deriv_error','Ошибки дифференцирования');
theory = (3 * eps * abs(f(x)) / abs(d3)) ^ (1 / 3);
s = struct('p_forward',p(1),'p_central',p(2),'p_five',p(3), ...
'h_opt_central_meas',opt(2),'h_opt_central_theory',theory,'eps_min_central',min(E(:,2)));
txt = ['## 1. Первая производная' newline newline ...
'Сравним три разности с точной производной f′ = −8x/(1+4x²)². При вычитании рядов Тейлора для f(x±h) чётные степени исчезают, разность равна 2hf′+h³f‴/3+O(h⁵). Поэтому D₂−f′ = h²f‴/6+O(h⁴), где f‴ = 384x(1−4x²)/(1+4x²)⁴.' newline newline ...
'При δ = εмаш abs(f(x₀)) две ошибки значений дают не более δ/h. Для модели Ahᵖ+B/h минимум достигается при h = (B/(pA))^(1/(p+1)), εmin = (p+1)Ahᵖ. Для D₂ имеем A = abs(f‴)/6, B = δ, hopt = (3δ/abs(f‴))^(1/3). Для D₁ главный член hf″/2 и B = 2δ, для D₄ он равен −h⁴f⁽⁵⁾/30 и B = 3δ/2. Степени εмаш для шага и ошибки соответственно (1/2,1/2), (1/3,2/3), (1/5,4/5).' fig ...
'Измеренный шаг даёт пересечение регрессии на ветви аппроксимации с прямой наклона −1 по последним шести точкам. Минимум ошибки взят отдельно.' ...
mdtable('Формальный порядок|hopt|Минимум ошибки',[[1;2;4] opt(:) min(E)']) ...
sprintf('Для D₂ модель даёт hopt = %.6g, εmin ≈ %.6g. При меньших шагах вычитание близких значений усиливает влияние округления.\n\n',theory,abs(d3) * theory ^ 2 / 2) tbl];
end