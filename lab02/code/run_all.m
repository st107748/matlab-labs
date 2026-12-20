% Полный расчёт. Каждый скрипт можно также вызвать отдельно.
root = fileparts(fileparts(mfilename('fullpath')));
body = ['# Лабораторная работа 2. Нелинейная краевая задача и жёсткие системы' newline newline '**Вариант 4.** β = −0.12, N = 88 для установления, газ NO, T₀ = 3000 К, Tᵥ₀ = 300 К, p₀ = 0.5 атм. Использованы θᵥ = 2740 К, M = 30.0061 г/моль, μ = 15.0030 а.е.м., R = 8.314462618 Дж/(моль·К).' newline newline];
s = struct('variant',4);
tasks = {'task01_blasius','task02_falkner','task03_fd','task04_pseudo','task05_relaxation'};
for part = 1:numel(tasks)
    fprintf('Расчёт %s\n',tasks{part});
    run(fullfile(root,'code',[tasks{part} '.m']));
    body = [body section newline newline]; %#ok<AGROW>
    keys = fieldnames(numbers);
    for j = 1:numel(keys), s.(keys{j}) = numbers.(keys{j}); end
end
labreport(root,body,s);
disp(s)