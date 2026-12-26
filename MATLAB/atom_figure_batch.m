function atom_figure_batch(mode,axesList,dest,fmt,info,kind,stop,owner)
% Standalone output figures preserve the live window's selection and scale.
fmt=validatestring(fmt,{'png','pdf','svg','tif'});
sz=atom_plot_tools_size(axesList(1));dpi=sz(3);
if strcmp(mode,'combine')
    count=numel(axesList);cols=1+double(count==4);rows=ceil(count/cols);
    dims=[sz(1)*cols sz(2)*rows];
    [tmp,cleanup]=canvas(dims);
    for j=1:count
        a=axesList(j);obj=a;
        if ~isempty(a.Legend),obj=[obj a.Legend];end
        if ~isempty(a.Colorbar),obj=[obj a.Colorbar];end
        dup=copyobj(obj,tmp);ax=dup(1);ax.Toolbar.Visible='off';
        ax.Units='normalized';colormap(ax,colormap(a));
        w=1;if ~isempty(ax.Colorbar),w=.84;end
        ax.OuterPosition=[mod(j-1,cols)/cols 1-ceil(j/cols)/rows w/cols 1/rows];
    end
    render(tmp,fullfile(dest,['combined.' fmt]),fmt,dpi);return
end
ids=1:size(info.Y,2);per=9;
if kind==3,ids=0;per=1;end
fileName=regexprep(char(info.Name),'[^a-zA-Z0-9_\-\x{4e00}-\x{9fff}]','_');
fileName=fileName(1:min(70,end));
for start=1:per:numel(ids)
    if stop(),break;end
    list=ids(start:min(numel(ids),start+per-1));
    cols=ceil(sqrt(numel(list)));rows=ceil(numel(list)/cols);
    dims=sz(1:2);
    if per>1,dims=[min(30,9*cols) min(30,7*rows)];end
    [tmp,cleanup]=canvas(dims);
    tiledlayout(tmp,rows,cols,'TileSpacing','compact','Padding','compact')
    for id=list
        ax=nexttile;hold(ax,'on');col=id;
        if id==0
            v=mean(info.Y,2,'omitnan');col=size(info.Y,2)+1;label='Mean';
        else
            v=info.Y(:,id);label=sprintf('ID %d',info.ID(id));
        end
        plot(ax,info.X,v,'o','Color',[0 .32 .68],'MarkerSize',4)
        if ~isempty(info.Fit)
            plot(ax,info.Fit.FitX,info.Fit.FitY(:,col),'-','LineWidth',1.4,'Color',[.87 .26 .07])
        end
        ax.FontSize=axesList(1).FontSize;ax.FontName=axesList(1).FontName;
        ax.XGrid=axesList(1).XGrid;ax.YGrid=axesList(1).YGrid;ax.Box='on';
        title(ax,[char(info.Name) '  /  ' label],'Interpreter','none')
        xlabel(ax,info.XLabel,'Interpreter','none');ylabel(ax,info.YLabel,'Interpreter','none')
    end
    render(tmp,fullfile(dest,sprintf('%02d_%s_%03d.%s',info.Group,fileName,ceil(start/per),fmt)),fmt,dpi)
    clear cleanup
    if ~isgraphics(owner),return;end
end
end
function sz=atom_plot_tools_size(ax)
sz=[16 10 300];key=getappdata(ax,'PlotKey');
if isempty(key),return;end
s=getappdata(ancestor(ax,'figure'),key);
if isfield(s,'Paper'),sz=s.Paper;end
end
function [f,clean]=canvas(dims)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 dims],...
    'MenuBar','none','ToolBar','none','PaperUnits','centimeters','PaperSize',dims,'PaperPosition',[0 0 dims]);
clean=onCleanup(@()delete(f));
end
function render(f,path,fmt,dpi)
switch fmt
    case 'pdf',print(f,path,'-dpdf','-painters')
    case 'svg',print(f,path,'-dsvg','-painters')
    case 'tif',print(f,path,'-dtiff',sprintf('-r%d',round(dpi)))
    otherwise,print(f,path,'-dpng',sprintf('-r%d',round(dpi)))
end
end
