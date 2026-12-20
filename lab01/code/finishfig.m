function md = finishfig(name,caption)
root = fileparts(fileparts(mfilename('fullpath')));
if ~isfolder(fullfile(root,'figs')), mkdir(root,'figs'); end
fig = gcf;
for ax = reshape(findall(fig,'Type','axes'),1,[])
    grid(ax,'on'); box(ax,'on');
    if strcmp(ax.XScale,'log'), ax.XLabel.String = [ax.XLabel.String ' (лог.)']; end
    if strcmp(ax.YScale,'log'), ax.YLabel.String = [ax.YLabel.String ' (лог.)']; end
end
set(fig,'PaperPositionMode','auto');
print(fig,fullfile(root,'figs',[name '.png']),'-dpng','-r180');
close(fig);
md = sprintf('\n\n![%s](figs/%s.png)\n\n',caption,name);
end