% Полный расчёт. Каждый скрипт можно также вызвать отдельно.
root = fileparts(fileparts(mfilename('fullpath')));
body = ['# Лабораторная работа 1. Порядок аппроксимации и устойчивость' newline newline '**Вариант 4.** f(x) = 1/(1+4x²), [a,b] = [0,2], x₀ = 0.6. Искусственное решение u = (1+x²)sin(3x). Параметры λ₁ = −4, ω = 5, ω₀ = 2, θ₀ = 2.8 рад. Аналитические выводы приведены в соответствующих разделах.' newline newline];
s = struct('variant',4);
tasks = {'task01_derivative','task02_quadrature','task03_bvp','task04_ode','task05_stability','task06_oscillator','task07_pendulum'};
for part = 1:numel(tasks)
    fprintf('Расчёт %s\n',tasks{part});
    run(fullfile(root,'code',[tasks{part} '.m']));
    body = [body section newline newline]; %#ok<AGROW>
    keys = fieldnames(numbers);
    for j = 1:numel(keys), s.(keys{j}) = numbers.(keys{j}); end
end
labreport(root,body,s);
disp(s)