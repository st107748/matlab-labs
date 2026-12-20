function out = mdtable(head,A)
% Заголовки столбцов разделены вертикальной чертой.
assert(count(head,'|') + 1 == size(A,2),head);
out = sprintf('\n\n|%s|\n%s|\n',head,repmat('|---',1,size(A,2)));
for k = 1:size(A,1)
    row = sprintf('|%.8g',A(k,:));
    out = [out strrep(row,'NaN','—') sprintf('|\n')]; %#ok<AGROW>
end
out = [out newline];
end