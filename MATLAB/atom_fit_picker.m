function points=atom_fit_picker(x,y,n,xLabel,interact)
% Choose a range (n=0), or one centre/half-height pair per peak.
x=x(:);y=y(:);valid=isfinite(x) & isfinite(y);x=x(valid);y=y(valid);
assert(numel(unique(x))>1,'至少需要两个有效扫描值。')
[x,ord]=sort(x);y=y(ord);points=[];clicks=[];drag=[];
f=figure('Tag','AtomFitPicker','Name','图上选择拟合参数','NumberTitle','off','MenuBar','none','ToolBar','none',...
    'WindowStyle','modal','Color',[.95 .96 .98],'Units','pixels','Position',[80 80 800 490],...
    'DefaultUicontrolFontName','Microsoft YaHei UI','DefaultUicontrolFontSize',10,...
    'WindowButtonDownFcn',@down,'WindowButtonUpFcn',@up,'WindowKeyPressFcn',@key,...
    'CloseRequestFcn',@cancel,'Visible','off');
clean=onCleanup(@()deleteIfOpen(f));
movegui(f,'center')
ax=axes('Parent',f,'Position',[.09 .265 .86 .595],'Box','on');
plot(ax,x,y,'o-','Color',[.02 .34 .68],'MarkerFaceColor','w');grid(ax,'on');hold(ax,'on')
if ~isdeployed
    cm=uicontextmenu(f);
    uimenu(cm,'Label','导出绘图代码和数据到 MATLAB…','Tag','AtomExportPlot','Callback',@exportPicker)
    ax.UIContextMenu=cm;ax.Children(1).UIContextMenu=cm;
end
xlim(ax,[x(1) x(end)]+[-1 1]*.035*(x(end)-x(1)));xlabel(ax,xLabel,'Interpreter','none')
help=uicontrol(f,'Style','text','Units','normalized','Position',[.04 .9 .92 .068],...
    'HorizontalAlignment','left','BackgroundColor',f.Color);
entry=uicontrol(f,'Style','edit','Units','normalized','Position',[.035 .104 .157 .055],...
    'BackgroundColor','white','Tag','pickerX','Callback',@enterX,'TooltipString','输精确横坐标后按 Enter');
uicontrol(f,'Style','text','Units','normalized','Position',[.20 .098 .22 .052],'String','输入横坐标后按 Enter');
readout=uicontrol(f,'Style','text','Units','normalized','Position',[.035 .027 .54 .064],...
    'HorizontalAlignment','left','BackgroundColor',f.Color);
uicontrol(f,'Style','pushbutton','String','撤销','Units','normalized','Position',[.59 .03 .11 .07],'Callback',@undo);
uicontrol(f,'Style','pushbutton','String','取消','Units','normalized','Position',[.72 .03 .11 .07],'Callback',@cancel);
apply=uicontrol(f,'Style','pushbutton','String','应用','Units','normalized','Position',[.85 .03 .11 .07],...
    'BackgroundColor',[.02 .34 .68],'ForegroundColor','w','Callback',@accept);
refreshPicker();f.Visible='on';
if nargin<5,uiwait(f);else,interact(f);end
deleteIfOpen(f)

    function exportPicker(~,~)
        try
            atom_export_plot(ax);
        catch err
            errordlg(err.message,'导出绘图','modal')
        end
    end
    function enterX(~,~)
        v=str2double(entry.String);
        if ~isfinite(v) || v<ax.XLim(1) || v>ax.XLim(2)
            readout.String='请输入图内的有效横坐标。';return
        end
        if numel(clicks)<2*max(1,n)
            clicks(end+1)=v;entry.String='';refreshPicker()
        end
    end
    function down(~,~)
        drag=[];
        if ~strcmp(f.SelectionType,'normal') || numel(clicks)>=2*max(1,n),return;end
        p=ax.CurrentPoint;
        if p(1,1)<ax.XLim(1) || p(1,1)>ax.XLim(2) || p(1,2)<ax.YLim(1) || p(1,2)>ax.YLim(2),return;end
        drag=p(1,1);
    end
    function up(~,~)
        if isempty(drag),return;end
        p=ax.CurrentPoint;v=p(1,1);
        if n==0 && isempty(clicks) && abs(v-drag)>.01*diff(ax.XLim)
            clicks=sort([drag max(ax.XLim(1),min(ax.XLim(2),v))]);
        else
            clicks(end+1)=drag;
        end
        drag=[];refreshPicker()
    end
    function refreshPicker()
        delete(findobj(ax,'Tag','choice'))
        apply.Enable='off';m=numel(clicks);
        if n==0
            help.String='横向拖动选择范围，或依次单击两个端点。按 Enter 应用，Esc 取消。';
        else
            help.String=sprintf('共 %d 个峰。依次单击每个峰的中心和任一侧的半高位置。已选 %d 个峰。',n,floor(m/2));
        end
        readout.String='等待选择';
        for j=1:m
            style='-';if n>0 && mod(j,2)==0,style='--';end
            xline(ax,clicks(j),style,'Color',[.83 .32 .07],'Tag','choice','UIContextMenu',ax.UIContextMenu);
        end
        if m>0,readout.String=sprintf('x = %.8g',clicks(end));end
        if m>=2 && mod(m,2)==0
            if n==0
                readout.String=sprintf('区间 [%.8g, %.8g]',sort(clicks));
            else
                readout.String=sprintf('中心 %.8g   半高全宽 %.8g',clicks(end-1),2*abs(diff(clicks(end-1:end))));
            end
            if any(clicks(1:2:end)==clicks(2:2:end)) || numel(unique(clicks(1:2:end)))<m/2
                readout.String='位置重复，请撤销后重选。';return
            end
            if m==2*max(n,1),apply.Enable='on';end
        end
    end
    function undo(~,~)
        if ~isempty(clicks),clicks(end)=[];refreshPicker();end
    end
    function key(~,ev)
        switch ev.Key
            case 'escape',cancel([],[])
            case 'return',if ~isequal(f.CurrentObject,entry),accept([],[]);end
            case 'backspace',if ~isequal(f.CurrentObject,entry),undo([],[]);end
        end
    end
    function accept(~,~)
        if strcmp(apply.Enable,'off'),return;end
        if n==0,points=sort(clicks);
        else,points=[clicks(1:2:end).' 2*abs(clicks(1:2:end)-clicks(2:2:end)).'];end
        uiresume(f)
    end
    function cancel(~,~)
        points=[];uiresume(f)
    end
end
function deleteIfOpen(f)
if isgraphics(f),delete(f);end
end
