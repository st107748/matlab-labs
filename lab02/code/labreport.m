function labreport(root,body,s)
if ~isfolder(fullfile(root,'results')), mkdir(root,'results'); end
fp = fopen(fullfile(root,'results','summary.txt'),'w','n','UTF-8');
fields = fieldnames(s);
tail = sprintf('\n## Контрольные числа\n\n|Ключ|Значение|\n|---|---:|\n');
for j = 1:numel(fields)
    k = fields{j}; v = s.(k); assert(isscalar(v) && isfinite(v),k);
    fprintf(fp,'%s = %.6g\n',k,v);
    tail = [tail sprintf('|`%s`|%.6g|\n',k,v)]; %#ok<AGROW>
end
fclose(fp);
fp = fopen(fullfile(root,'README.md'),'w','n','UTF-8');
fprintf(fp,'%s%s',body,tail);
fprintf(fp,'\n## Запуск\n\nВ MATLAB R2023a из папки работы выполните\n\n```matlab\nrun(''code/run_all.m'')\n```\n\nКаждый скрипт task*.m также запускается отдельно из code/. Он строит свои рисунки и возвращает текст раздела в section и числа в numbers. Полный запуск обновляет отчёт и summary.txt. В таблицах прочерк означает, что оценка не определена. Безразмерные величины на графиках приведены в единицах задачи.\n');
fclose(fp);
end