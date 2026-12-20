% Полный расчёт. Каждый скрипт можно также вызвать отдельно.
root = fileparts(fileparts(mfilename('fullpath')));
body = ['# Лабораторная работа 3. Уравнения переноса и диффузии' newline newline '**Вариант 4.** a = −1, C = −0.5, N = 160, σ = 0.03, r = 10. Для переноса T = 1, координаты заданы в центрах ячеек. Для диффузии ν = 1, используются узлы с нулевыми граничными значениями.' newline newline];
s = struct('variant',4);
tasks = {'task01_transport','task02_stability','task03_modified','task04_composite','task05_diffusion'};
for part = 1:numel(tasks)
    fprintf('Расчёт %s\n',tasks{part});
    run(fullfile(root,'code',[tasks{part} '.m']));
    body = [body section newline newline]; %#ok<AGROW>
    keys = fieldnames(numbers);
    for j = 1:numel(keys), s.(keys{j}) = numbers.(keys{j}); end
end
labreport(root,body,s);
disp(s)