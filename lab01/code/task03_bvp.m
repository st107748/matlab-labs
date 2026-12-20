% Раздел 5. Метод искусственных решений.
[numbers,section] = solvePart();

function [s,txt] = solvePart()
u = @(x) (1 + x .^ 2) .* sin(3 * x);
f = @(x) (-6 - 8 * x .^ 2) .* sin(3 * x) + 12 * x .* cos(3 * x);
gamma = 2 * sin(3) + 6 * cos(3);
N = 20 * 2 .^ (0:6); h = 1 ./ N; E = zeros(7,4);
for k = 1:7
    n = N(k) + 1; dx = h(k); x = (0:n - 1)' * dx;
    A = spdiags(ones(n,1) * [1 -2 1],-1:1,n,n) / dx ^ 2 + speye(n);
    A(1,:) = 0; A(1,1) = 1; A(n,n - 2:n) = [1 -4 3] / (2 * dx);
    b = f(x); b([1 n]) = [0;gamma];
    e = A \ b - u(x); r = A * u(x) - b;
    E(k,:) = [max(abs(e)),sqrt(dx * sum(e .^ 2)),max(abs(r(2:n - 1))),abs(r(n))];
end
names = {'Ошибка ∞','Ошибка L_2','Невязка внутри','Невязка на границе'};
[p,tbl] = orders(h,E,names,{3:7,3:7,2:6,3:7});
labfig; loglog(h,E,'o-'); xlabel('h'); ylabel('Норма'); legend(names,'Location','northwest');
fig = finishfig('fig03_mms_bvp','Проверка краевой задачи');
s = struct('p_bvp_inf',p(1),'p_bvp_l2',p(2),'p_resid_interior',p(3),'p_resid_boundary',p(4));
txt = ['## 3. Искусственное решение' newline newline ...
'Проверим u″+u = f. Из u′ = 2x sin(3x)+3(1+x²)cos(3x) получаем f = (−6−8x²)sin(3x)+12x cos(3x), α = 0, γ = 2sin(3)+6cos(3). На правом конце используем (3uₙ−4uₙ₋₁+uₙ₋₂)/(2h). Для кубического многочлена и всех меньших степеней четвёртая производная нулевая, поэтому внутренняя разность для u″ точна.' fig ...
'Невязка r = Auточн−b проверяет каждую формулу отдельно. Ошибка e = −A⁻¹r характеризует всю задачу, включая влияние границы и устойчивость обращения. Обе нормы решения, в том числе √(hΣe²), показывают второй порядок.' newline newline tbl];
end