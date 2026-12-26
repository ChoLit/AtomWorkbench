function atom_plot_tools(action,ax,varargin)
% Per-panel settings, stored on the workbench figure. No mutation of raw data.
assert(isgraphics(ax,'axes'),'请先选择有数据的图。')
fig=ancestor(ax,'figure');
switch action
    case 'release'
        % R2023a can retain the old toolbar on the figure after a reset.
        tb=getappdata(ax,'AtomToolbar');
        if ~isempty(tb) && isvalid(tb),delete(tb);end
        if isappdata(ax,'AtomToolbar'),rmappdata(ax,'AtomToolbar');end
    case 'attach'
        key=varargin{1};
        setappdata(ax,'PlotKey',key)
        enableDefaultInteractivity(ax);
        ax.Interactions=[zoomInteraction panInteraction dataTipInteraction];
        tb=getappdata(ax,'AtomToolbar');
        if isempty(tb) || ~isvalid(tb) || ~isequal(tb,ax.Toolbar)
            atom_plot_tools('release',ax);
            tb=axtoolbar(ax,{'datacursor','pan','zoomin','zoomout','restoreview'});
            setappdata(ax,'AtomToolbar',tb)
        end
        cm=getappdata(ax,'PlotMenu');
        if isempty(cm) || ~isgraphics(cm)
            cm=uicontextmenu(fig);
            setappdata(ax,'PlotMenu',cm)
            addlistener(ax,'ObjectBeingDestroyed',@(~,~)destroyMenu(cm));
            labels={'图片样式与标签…','曲线与图例…','恢复默认样式','复位缩放','复制图片','导出图片…'};
            actions={'edit','series','clear','reset','copy','save'};
            for k=1:numel(actions)
                cmd=actions{k};
                uimenu(cm,'Label',labels{k},'Callback',@(~,~)safe(cmd,ax));
            end
            if ~isdeployed
                uimenu(cm,'Label','导出绘图代码和数据到 MATLAB…','Tag','AtomExportPlot',...
                    'Separator','on','Callback',@(~,~)safe('code',ax));
            end
        end
        ax.UIContextMenu=cm;
        for obj=reshape(allchild(ax),1,[])
            if isprop(obj,'UIContextMenu') && isprop(obj,'Type'),obj.UIContextMenu=cm;end
        end
        setappdata(ax,'PlotLimits',[ax.XLim;ax.YLim;ax.CLim]);
        initial=getAppearance(ax);
        setappdata(ax,'OriginalStyle',initial);
        setappdata(ax,'OriginalSeries',readSeries(ax));
        applySaved(ax)
    case 'edit'
        panel=stylePanel(ax);uiwait(panel)
    case 'panel'
        stylePanel(ax);
    case 'series'
        editSeries(ax)
    case 'style'
        storeStyle(ax,varargin{1})
    case 'clear'
        data=struct();data.Series=struct([]);
        setappdata(fig,getappdata(ax,'PlotKey'),data)
        applyAppearance(ax,getappdata(ax,'OriginalStyle'))
        applySeries(ax,getappdata(ax,'OriginalSeries'))
    case 'reset'
        v=getappdata(ax,'PlotLimits');ax.XLim=v(1,:);ax.YLim=v(2,:);applySaved(ax)
    case 'copy'
        copygraphics(ax,'ContentType','image','Resolution',300,'BackgroundColor','white')
    case 'save'
        exportPlot(ax,varargin{:})
    case 'code'
        atom_export_plot(ax,varargin{:});
end
end

function destroyMenu(cm)
if isgraphics(cm),delete(cm);end
end

function safe(cmd,ax)
try
    atom_plot_tools(cmd,ax)
catch err
    errordlg(err.message,'图表工具','modal')
end
end

function s=getAppearance(ax)
s=struct;
s.Title=ax.Title.String;s.X=ax.XLabel.String;s.Y=ax.YLabel.String;
s.Font=ax.FontName;s.Size=ax.FontSize;s.Grid=ax.XGrid;s.Box=ax.Box;
s.TickDir=ax.TickDir;s.LineWidth=ax.LineWidth;
s.Interpreter=ax.XLabel.Interpreter;
s.XLim=[];s.YLim=[];s.CLim=[];s.Colorbar='';
if ~isempty(ax.Colorbar),s.Colorbar=ax.Colorbar.Label.String;end
s.Legend='off';
if ~isempty(ax.Legend) && strcmp(ax.Legend.Visible,'on'),s.Legend=ax.Legend.Location;end
end

function panel=stylePanel(ax)
fig=ancestor(ax,'figure');key=getappdata(ax,'PlotKey');
before=getappdata(fig,key);base=getAppearance(ax);series=readSeries(ax);
base.XLim=ax.XLim;base.YLim=ax.YLim;base.CLim=ax.CLim;
panel=figure('Name','科研绘图设置','NumberTitle','off','MenuBar','none','ToolBar','none',...
    'Units','pixels','Position',[40 50 570 540],'Resize','off','WindowStyle','modal','Color',[.95 .96 .98],...
    'DefaultUicontrolFontName','Microsoft YaHei UI','DefaultUicontrolFontSize',9,...
    'CloseRequestFcn',@restore,'Visible','off');
movegui(panel,'center')
labels={'标题','横轴标签','纵轴标签','色条标签','字体','字号 pt','轴线宽 pt','刻度方向','网格','边框','图例位置','文本解释器','横轴范围','纵轴范围','色条范围','宽 cm','高 cm','DPI'};
h=gobjects(1,18);
uicontrol(panel,'Style','text','String','出图预设','Position',[15 493 80 23],'HorizontalAlignment','left')
preset=uicontrol(panel,'Style','popupmenu','String',{'当前图','论文单栏  8.5 cm','论文双栏  17.8 cm'},...
    'Position',[98 493 174 27],'Callback',@usePreset);
button('曲线与图例',290,494,122,@seriesDialog)
button('恢复默认样式',422,494,132,@reset)
for k=1:18
    left=15+275*floor((k-1)/9);bottom=450-40*mod(k-1,9);
    uicontrol(panel,'Style','text','Position',[left bottom 82 23],'HorizontalAlignment','left','String',labels{k})
    h(k)=uicontrol(panel,'Style','edit','Position',[left+83 bottom 174 27],...
        'HorizontalAlignment','left','BackgroundColor','white','Callback',@preview);
end
for k=[8 9 10 12]
    switch k
        case 8,items={'in','out','both'};
        case 12,items={'none','tex','latex'};
        otherwise,items={'on','off'};
    end
    set(h(k),'Style','popupmenu','String',items)
end
msg=uicontrol(panel,'Style','text','HorizontalAlignment','left','Position',[15 71 540 44]);
button('加载样式',15,26,90,@loadStyle)
button('另存样式',112,26,90,@saveStyle)
button('导出图片',209,26,90,@exportNow)
button('取消',360,26,90,@restore)
button('确定',460,26,90,@accept)
populate();panel.Visible='on';
    function button(txt,x,y,w,cb)
        uicontrol(panel,'Style','pushbutton','String',txt,'Position',[x y w 30],'Callback',cb);
    end
    function populate()
        s=getAppearance(ax);sz=paperSize(ax);stored=getappdata(fig,key);
        if isfield(stored,'Appearance')
            for a={'XLim','YLim','CLim'},s.(a{1})=stored.Appearance.(a{1});end
        end
        v={s.Title,s.X,s.Y,s.Colorbar,s.Font,num2str(s.Size),num2str(s.LineWidth),char(s.TickDir),char(s.Grid),...
            char(s.Box),char(s.Legend),s.Interpreter,num2str(s.XLim),num2str(s.YLim),num2str(s.CLim),...
            num2str(sz(1)),num2str(sz(2)),num2str(sz(3))};
        for a=1:18
            if strcmp(h(a).Style,'popupmenu')
                hit=find(strcmp(h(a).String,v{a}),1);if ~isempty(hit),h(a).Value=hit;end
            else,h(a).String=char(join(string(v{a}),' '));end
        end
        msg.String='按 Enter 或移出输入框即可预览。范围填写下限和上限，留空自动。图例位置可填 best 或 off。';
    end
    function usePreset(~,~)
        if preset.Value==1,restoreData();populate();return;end
        v=[8.5 6 8;17.8 10 9];p=v(preset.Value-1,:);
        h(16).String=num2str(p(1));h(17).String=num2str(p(2));h(18).String='600';
        h(6).String=num2str(p(3));h(7).String='0.8';h(8).Value=2;h(9).Value=2;h(10).Value=1;preview()
    end
    function success=preview(varargin)
        success=false;
        try
            v=cell(1,18);
            for j=1:18
                if strcmp(h(j).Style,'popupmenu'),v{j}=h(j).String{h(j).Value};else,v{j}=h(j).String;end
            end
            s=getAppearance(ax);s.Title=v{1};s.X=v{2};s.Y=v{3};s.Colorbar=v{4};s.Font=v{5};
            s.Size=nums(v{6},1);s.LineWidth=nums(v{7},1);
            assert(s.Size>0 && s.LineWidth>0,'字号和轴线宽必须为正。')
            s.TickDir=v{8};s.Grid=v{9};s.Box=v{10};s.Legend=lower(strtrim(v{11}));s.Interpreter=v{12};
            s.XLim=limits(v{13});s.YLim=limits(v{14});s.CLim=limits(v{15});
            sz=[nums(v{16},1) nums(v{17},1) nums(v{18},1)];
            assert(all(sz>0) && sz(3)<=2400,'请检查尺寸和分辨率。')
            storeStyle(ax,s,sz);success=true;msg.String='预览已更新。取消可撤回本次修改。';
        catch err,msg.String=err.message;end
    end
    function seriesDialog(~,~)
        if preview(),safe('series',ax);end
    end
    function saveStyle(~,~)
        if ~preview(),return;end
        [f,d]=uiputfile('*.mat','保存绘图样式','plot_style.mat');
        if isequal(f,0),return;end
        plotStyle=getappdata(fig,key);save(fullfile(d,f),'plotStyle')
    end
    function loadStyle(~,~)
        [f,d]=uigetfile('*.mat','加载绘图样式');if isequal(f,0),return;end
        try
            data=load(fullfile(d,f),'plotStyle');assert(isfield(data,'plotStyle'),'请选择绘图样式。')
            setappdata(fig,key,data.plotStyle);applySaved(ax);populate()
        catch err,restoreData();populate();msg.String=err.message;end
    end
    function exportNow(~,~)
        if preview(),safe('save',ax);end
    end
    function reset(~,~)
        atom_plot_tools('clear',ax);populate()
    end
    function restoreData()
        if isgraphics(ax),setappdata(fig,key,before);applyAppearance(ax,base);applySeries(ax,series);end
    end
    function restore(~,~)
        restoreData();delete(panel)
    end
    function accept(~,~)
        if preview(),delete(panel);end
    end
end

function x=nums(s,n)
x=str2double(regexp(strtrim(s),'[,， ]+','split'));
assert(numel(x)==n && all(isfinite(x)),'数值数量或格式不正确。')
end

function v=limits(s)
v=[];if isempty(strtrim(s)),return;end
v=nums(s,2);assert(diff(v)>0,'坐标上限必须大于下限。')
end

function storeStyle(ax,changes,sz)
fig=ancestor(ax,'figure');key=getappdata(ax,'PlotKey');
saved=getappdata(fig,key);s=getAppearance(ax);
fields=fieldnames(changes);
for k=1:numel(fields),s.(fields{k})=changes.(fields{k});end
original=getappdata(ax,'OriginalStyle');
applyAppearance(ax,s)
saved.Appearance=s;saved.UseDefaultLabels=false(1,4);
names={'Title','X','Y','Colorbar'};
for k=1:4
    saved.UseDefaultLabels(k)=isequal(s.(names{k}),original.(names{k}));
end
if nargin==3,saved.Paper=sz;end
setappdata(fig,key,saved)
end

function applySaved(ax)
saved=getappdata(ancestor(ax,'figure'),getappdata(ax,'PlotKey'));
if isfield(saved,'Appearance')
    s=saved.Appearance;current=getAppearance(ax);
    names={'Title','X','Y','Colorbar'};
    for k=find(saved.UseDefaultLabels),s.(names{k})=current.(names{k});end
    applyAppearance(ax,s)
end
if isfield(saved,'Series'),applySeries(ax,saved.Series);end
end

function applyAppearance(ax,s)
if ~isempty(ax.Legend)
    if strcmp(s.Legend,'off'),ax.Legend.Visible='off';
    else,ax.Legend.Location=s.Legend;ax.Legend.Visible='on';end
end
ax.FontName=s.Font;ax.FontSize=s.Size;ax.LineWidth=s.LineWidth;
ax.XGrid=s.Grid;ax.YGrid=s.Grid;ax.Box=s.Box;ax.TickDir=s.TickDir;
title(ax,s.Title,'Interpreter',s.Interpreter);
xlabel(ax,s.X,'Interpreter',s.Interpreter);ylabel(ax,s.Y,'Interpreter',s.Interpreter);
if ~isempty(ax.Colorbar)
    ax.Colorbar.Label.String=s.Colorbar;ax.Colorbar.Label.Interpreter=s.Interpreter;
    ax.Colorbar.FontName=s.Font;ax.Colorbar.FontSize=s.Size;
end
orig=getappdata(ax,'PlotLimits');
if ~isempty(orig),ax.XLim=orig(1,:);ax.YLim=orig(2,:);ax.CLim=orig(3,:);end
if ~isempty(s.XLim),ax.XLim=s.XLim;end
if ~isempty(s.YLim),ax.YLim=s.YLim;end
if ~isempty(s.CLim),ax.CLim=s.CLim;end
end

function out=readSeries(ax)
out=struct([]);
objects=flipud(ax.Children);
for k=1:numel(objects)
    h=objects(k);
    if ~ismember(h.Type,{'line','errorbar','stair','scatter','histogram','bar'}),continue;end
    s=struct('Type',h.Type,'DisplayName',h.DisplayName,'Color',[],'Marker','','MarkerSize',[],...
        'LineWidth',[],'LineStyle','','FaceColor',[],'SizeData',[]);
    for f={'Color','Marker','MarkerSize','LineWidth','LineStyle','FaceColor','SizeData'}
        if isprop(h,f{1}),s.(f{1})=h.(f{1});end
    end
    if isempty(out),out=s;else,out(end+1)=s;end
end
end

function editSeries(ax)
series=readSeries(ax);
assert(~isempty(series),'当前图没有可单独设置的曲线。')
labels=cell(1,numel(series));
for k=1:numel(series),labels{k}=sprintf('%d  %s  %s',k,series(k).Type,series(k).DisplayName);end
[j,ok]=listdlg('PromptString','选择曲线或数据层','ListString',labels,'SelectionMode','single');
if ~ok,return;end
s=series(j);
rgb=s.Color;if isempty(rgb),rgb=s.FaceColor;end
if ~isnumeric(rgb),rgb=[];end
ms=s.MarkerSize;if isempty(ms) && ~isempty(s.SizeData),ms=sqrt(s.SizeData(1));end
v=inputdlg({'图例文字','RGB (0–1，留空保持原色)','线型 (- / -- / : / -. / none)','线宽 pt','点型 (o / s / ^ / . / none 等)','点大小 pt'},...
    '设置选定数据层',1,{char(s.DisplayName),num2str(rgb),char(s.LineStyle),num2str(s.LineWidth),char(s.Marker),num2str(ms)});
if isempty(v),return;end
s.DisplayName=v{1};
if ~isempty(strtrim(v{2}))
    c=nums(v{2},3);assert(all(c>=0 & c<=1),'RGB 分量应在 0 到 1 之间。')
    if ~isempty(s.Color),s.Color=c;else,s.FaceColor=c;end
end
s.LineStyle=v{3};s.Marker=v{5};
if ~isempty(v{4}),s.LineWidth=nums(v{4},1);end
if ~isempty(v{6}),s.MarkerSize=nums(v{6},1);s.SizeData=s.MarkerSize^2;end
fig=ancestor(ax,'figure');key=getappdata(ax,'PlotKey');
saved=getappdata(fig,key);
if isfield(saved,'Series'),styles=saved.Series;else,styles=struct([]);end
if isempty(styles),styles=series;for k=1:numel(styles),styles(k).Type='';end,end
styles(j)=s;applySeries(ax,styles);saved.Series=styles;setappdata(fig,key,saved)
end

function applySeries(ax,styles)
objects=flipud(ax.Children);j=0;
for k=1:numel(objects)
    h=objects(k);
    if ~ismember(h.Type,{'line','errorbar','stair','scatter','histogram','bar'}),continue;end
    j=j+1;
    if j>numel(styles) || ~strcmp(styles(j).Type,h.Type),continue;end
    for f={'DisplayName','Color','Marker','MarkerSize','LineWidth','LineStyle','FaceColor','SizeData'}
        name=f{1};val=styles(j).(name);
        if isprop(h,name) && (~isempty(val) || strcmp(name,'DisplayName')),h.(name)=val;end
    end
end
end

function sz=paperSize(ax)
sz=[16 10 300];style=getappdata(ancestor(ax,'figure'),getappdata(ax,'PlotKey'));
if isfield(style,'Paper'),sz=style.Paper;end
end

function exportPlot(ax,target)
sz=paperSize(ax);
if nargin<2
    [file,d,idx]=uiputfile({'*.png','PNG';'*.pdf','PDF';'*.svg','SVG';'*.tif','TIFF'},'保存图片');
    if isequal(file,0),return;end
    [~,~,ext]=fileparts(file);
    if isempty(ext),exts={'.png','.pdf','.svg','.tif'};file=[file exts{idx}];end
    target=fullfile(d,file);
end
tmp=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 sz(1:2)],...
    'MenuBar','none','ToolBar','none','PaperUnits','centimeters','PaperSize',sz(1:2),'PaperPosition',[0 0 sz(1:2)]);
clean=onCleanup(@()delete(tmp));
handles=ax;
if ~isempty(ax.Legend),handles=[handles ax.Legend];end
if ~isempty(ax.Colorbar),handles=[handles ax.Colorbar];end
out=copyobj(handles,tmp);a=out(1);a.Units='normalized';a.Toolbar.Visible='off';
a.OuterPosition=[0 0 1 1];colormap(a,colormap(ax))
if ~isempty(a.Colorbar),a.OuterPosition=[0 0 .83 1];a.Colorbar.Location='eastoutside';end
[~,~,ext]=fileparts(target);
switch lower(ext)
    case '.svg',print(tmp,target,'-dsvg','-painters')
    case '.pdf',print(tmp,target,'-dpdf','-painters')
    case {'.tif','.tiff'},print(tmp,target,'-dtiff',sprintf('-r%d',round(sz(3))))
    case '.png',print(tmp,target,'-dpng',sprintf('-r%d',round(sz(3))))
    otherwise,error('支持 PNG、TIFF、PDF 和 SVG。')
end
end
