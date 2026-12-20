% Раздел 4. Гармоники и метод прямых.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
[x,u,C,names] = advectionData(); N = numel(x); phi = (1:N / 2) * 2 * pi / N;
W = exp(1i * (1:N)' * phi); gamma = [abs(C) / 2 .5 C ^ 2 / 2 0];
labfig(1120,510); tiledlayout(1,2); ax1 = nexttile; ax2 = nexttile; co = lines(3);
for m = 1:3
    U = fluxStep(W,C,m); measured = U(1,:) ./ W(1,:);
    G = 1 - 1i * C * sin(phi) - 4 * gamma(m) * sin(phi / 2) .^ 2;
    err(m,1) = max(abs(measured - G));
    for j = 1:2
        if j == 1
            ax = ax1; v = abs(G); a = abs(measured);
        else
            ax = ax2; v = -angle(G) ./ (C * phi); a = -angle(measured) ./ (C * phi);
            v(abs(G) < 1e-12) = NaN; a(abs(measured) < 1e-12) = NaN;
        end
        plot(ax,phi,v,'Color',co(m,:),'DisplayName',names{m}); hold(ax,'on');
        plot(ax,phi(1:4:end),a(1:4:end),'o','Color',co(m,:),'HandleVisibility','off');
    end
end
plot(ax2,phi,1 - (1 - C ^ 2) * phi .^ 2 / 6,'k--','DisplayName','Разложение ЛВ');
for ax = [ax1 ax2], xlabel(ax,'φ, рад'); legend(ax,'Location','best'); end
ylabel(ax1,'|G|'); ylabel(ax2,'ψ'); title(ax1,'Линии — теория, точки — шаг'); title(ax2,'Фазовая скорость');
f3 = finishfig('fig03_amplification','Диссипация и дисперсия');
% По s = sin²(φ/2) квадрат модуля является квадратичной функцией.
[c,g] = meshgrid(0:.005:1.2,0:.005:.7); A = 16 * g .^ 2 - 4 * c .^ 2; B = 4 * c .^ 2 - 8 * g;
M = max(1,1 + A + B); z = -B ./ (2 * A); k = A < 0 & z > 0 & z < 1;
M(k) = 1 + A(k) .* z(k) .^ 2 + B(k) .* z(k);
labfig(890,560); imagesc(c(1,:),g(:,1),sqrt(M)); axis xy; cb = colorbar; ylabel(cb,'max |G|'); hold on
v = 0:.005:1; fill([v fliplr(v)],[v / 2 .5 * ones(size(v))],[.4 1 .65],'FaceAlpha',.36,'DisplayName','Монотонность');
plot(v,v .^ 2 / 2,'k-','DisplayName','γ = C²/2'); yline(.5,'k--','DisplayName','γ = 1/2');
tags = [names {'Центральная'}];
for m = 1:4, plot(.5,gamma(m),'o','MarkerFaceColor',co(mod(m - 1,3) + 1,:),'MarkerSize',8,'DisplayName',tags{m}); end
xlabel('|C|'); ylabel('γ'); legend('Location','eastoutside'); ylim([-.015 .7]);
f4 = finishfig('fig04_stability_map','Максимальный модуль и полоса монотонности');
phi = linspace(0,2 * pi,4097); up = exp(1i * phi) - 1; central = 1i * sin(phi);
labfig(1300,810); tiledlayout(2,3); titles = {'Эйлер','Модифицированный Эйлер','РК4'};
X = -4:.01:1; Y = -3.5:.01:3.5;
for m = 1:3
    lim(m) = stableLimit(@(v) max(abs(rstep(m,v * up))) <= 1 + 1e-13,.1,3);
    nexttile; R = abs(rstep(m,X + 1i * Y')); imagesc(X,Y,double(R <= 1)); axis xy equal tight; hold on
    colormap([1 1 1;.83 .92 1]); contour(X,Y,R,[1 1],'k','HandleVisibility','off');
    for c = [.5 1 1.4]
        plot(real(c * up),imag(c * up),'DisplayName',sprintf('ПП %.1f',c));
    end
    for c = [3 2 1]
        plot([0 0],[-c c],'LineWidth',2,'DisplayName',sprintf('Ц %.0f',c));
    end
    xlabel('Re z'); ylabel('Im z'); title(titles{m}); legend('Location','southwest','FontSize',7,'NumColumns',2);
end
lc = stableLimit(@(v) max(abs(rstep(3,v * central))) <= 1 + 1e-13,1,4);
limits = [lim(3) lc]; nexttile; j = 0;
for m = 1:2
    for ratio = [.98 1.02]
        j = j + 1; c = ratio * limits(m); w = u; a = zeros(4001,1); a(1) = max(abs(w));
        F = @(v) spaceRhs(v,m);
        for k = 1:4000
            w = rkstep(F,w,c); a(k + 1) = max(abs(w));
        end
        direct(j,:) = [m c a(end)]; semilogy(0:4000,a,'DisplayName',sprintf('%d, %.2f',m,ratio)); hold on
    end
end
xlabel('Шаг'); ylabel('max |u|'); title('РК4, доля предела'); legend('Location','best');
nexttile; plot(x,u,'k--','DisplayName','Точно'); hold on
I = speye(N); D = I([2:end 1],:) - I([end 1:end - 1],:);
cs = [-.5 -5];
for j = 1:2
    c = cs(j); A = I + c / 4 * D; B = I - c / 4 * D;
    V = A \ (B * W); amps(j,:) = abs(V(1,:) ./ W(1,:));
    w = u;
    for k = 1:round(N / abs(c)), w = A \ (B * w); end
    cn(j,1) = max(abs(w - u)); plot(x,w,'DisplayName',sprintf('C = %g',c));
end
xlabel('x'); ylabel('u'); title('Кранк–Николсон, t = T'); legend('Location','best');
nexttile; plot((1:N / 2) * 2 * pi / N,amps'); ylim([.99 1.01]); xlabel('φ, рад'); ylabel('|G|'); legend('C = −0.5','C = −5');
f5 = finishfig('fig05_mol','Спектры и прямой расчёт');
phi = (0:N - 1)' * 2 * pi / N; G = 1 - 1i * C * sin(phi) - 2 * C ^ 2 * sin(phi / 2) .^ 2;
n = round(10 * N / abs(C)); fourier = ifft(G .^ n .* fft(u));
s = struct('Cmax_up_rk4',lim(3),'Cmax_c_rk4',lc,'err_cn_05',cn(1),'err_cn_5',cn(2));
txt = ['## 2. Устойчивость и метод прямых' newline newline ...
'Применяем один шаг к каждой дискретной гармонике и сравниваем отношение значений с формулой множителя. При нулевом модуле фаза не определена. На графике измерения показаны через четыре гармоники.' f3 ...
mdtable('Схема №|Макс. отклонение G',[(1:3)' err]) f4 ...
'Для s = sin²(φ/2) имеем abs(G)² = 1+(4C²−8γ)s+(16γ²−4C²)s². Максимум ищем по концам и внутренней вершине параболы. Условия при s → 0 и s = 1 требуют C²/2 ≤ γ ≤ 1/2, что невозможно при модуле C выше единицы.' f5 ...
sprintf('Для потока против течения (ПП) предельные модули C равны %.7g, %.7g, %.7g. Для центрального (Ц) с РК4 предел %.7g. На мнимой оси при z = ib квадраты модулей двух методов Эйлера равны 1+b² и 1+b⁴/4. При sin φ ≠ 0 мода растёт при любом шаге. В прямом расчёте для каждого потока взяты 0.98 и 1.02 от предельного значения.',lim,lc) ...
mdtable('Поток (1 ПП, 2 Ц)|Модуль C|max abs(u) после 4000 шагов',direct) ...
'Множитель Кранка–Николсон есть отношение сопряжённых чисел. Амплитуда сохраняется, но фаза равна −2 arctan(C sin φ/2). Большой шаг смещает гармоники на разные расстояния и искажает профиль.' ...
mdtable('C|Ошибка ∞|Макс. отклонение модуля G от 1',[cs' cn max(abs(amps - 1),[],2)]) ...
sprintf('Для Лакса–Вендроффа после 10 периодов разность между обратным БПФ и прямым счётом в норме ∞ равна %.4g.',norm(fourier - transport(u,C,3,n),inf))];
end

function w = spaceRhs(v,m)
right = v([2:end 1]);
if m == 1, F = -right; else, F = -(right + v) / 2; end
w = F([end 1:end - 1]) - F;
end