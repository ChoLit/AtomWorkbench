function D=atom_detection_view(item)
F=item.Fit;R=item.R;
assert(~isempty(F) && (~isfield(item,'Stale') || ~item.Stale),'请先拟合最新的计数直方图。')
T=atom_detection(F,R.ID);n=height(T);
fig=figure('Name',['探测质量  |  ' char(item.Name)],'NumberTitle','off','MenuBar','none','ToolBar','none',...
    'Position',[80 80 1060 685],'Color',[.95 .96 .98],'DefaultUicontrolFontName','Microsoft YaHei UI',...
    'DefaultUicontrolUnits','normalized','DefaultUicontrolFontSize',10);
movegui(fig,'center')
sel=uicontrol(fig,'Style','popupmenu','String',cellstr(compose("ID %d",T.ID)),'Position',[.02 .925 .12 .05],'Callback',@draw);
uicontrol(fig,'Style','text','String','整数阈值','Position',[.15 .925 .08 .04]);
edit=uicontrol(fig,'Style','edit','Position',[.23 .93 .10 .045],'BackgroundColor','white','Callback',@change);
btn(.34,.13,'恢复建议值',@reset)
btn(.62,.16,'导出质量表',@saveStats)
btn(.79,.19,'导出 PyBSI 标定',@saveLimits)
ax=axes('Parent',fig,'Position',[.07 .47 .42 .40]);dist=axes('Parent',fig,'Position',[.565 .47 .40 .40]);
status=uicontrol(fig,'Style','text','HorizontalAlignment','left','Position',[.025 .355 .95 .05]);
tab=uitable(fig,'Units','normalized','Position',[.02 .02 .96 .33],'RowName',[],...
    'ColumnName',T.Properties.VariableNames,'CellSelectionCallback',@clickRow);
lineObj=[];draw()
D=struct('Figure',fig,'table',@getTable,'set',@update,'export',@writeLimits,'axes',[ax dist]);
    function out=getTable()
        out=T;
    end
    function btn(x,w,label,fn)
        uicontrol(fig,'Style','pushbutton','String',label,'Position',[x .93 w .045],'Callback',fn);
    end
    function clickRow(~,ev)
        if isempty(ev.Indices),return;end
        sel.Value=ev.Indices(1);draw()
    end
    function draw(varargin)
        i=sel.Value;cla(ax);cla(dist);hold(ax,'on')
        bar(ax,F.X,F.Y(:,i),1,'EdgeColor','none','FaceColor',[.73 .82 .9])
        plot(ax,F.X,F.FitY(:,i),'-','Color',[0 .35 .65],'LineWidth',1.7)
        plot(ax,F.X,[F.Component1(:,i) F.Component2(:,i)],'--')
        title(ax,sprintf('F%d   ·   ID %d   ·   拖动橙线调整阈值',F.Frame,T.ID(i)))
        xlabel(ax,'ROI count');ylabel(ax,'事件数')
        lineObj=[];edit.Enable='off';edit.String='';status.String=char(T.Status(i));
        if T.Valid(i)
            edit.Enable='on';
            lineObj=xline(ax,T.Threshold(i),'-','Color',[.86 .27 .04],'LineWidth',2.4,'ButtonDownFcn',@drag);
        end
        plot(dist,T.ID,T.Threshold,'o-','Color',[0 .32 .7]);grid(dist,'on')
        xlabel(dist,'Atom site ID');ylabel(dist,'阈值');title(dist,'逐点判别阈值')
        atom_plot_tools('attach',ax,'DetectionHistogram')
        atom_plot_tools('attach',dist,'DetectionThresholds')
        displayStats()
    end
    function displayStats()
        i=sel.Value;
        if T.Valid(i)
            edit.String=num2str(T.Threshold(i));lineObj.Value=T.Threshold(i);
            status.String=sprintf('模型估计    误报 %.4g%%     漏报 %.4g%%     平衡保真度 %.5g%%     装载率 %.4g%%     ·     count > %d 判为有原子',...
                100*T.FalsePositive(i),100*T.FalseNegative(i),100*T.Fidelity(i),100*T.Loading(i),T.Threshold(i));
        end
        tab.Data=[num2cell(T{:,1:11}) num2cell(T.Valid) cellstr(T.Status)];
    end
    function drag(~,~)
        if ~strcmp(fig.SelectionType,'normal'),return;end
        fig.WindowButtonMotionFcn=@moving;fig.WindowButtonUpFcn=@release;
    end
    function moving(~,~)
        p=ax.CurrentPoint;update(sel.Value,max(0,min(2147483647,round(p(1,1)))));
    end
    function release(~,~)
        fig.WindowButtonMotionFcn=[];fig.WindowButtonUpFcn=[];draw()
    end
    function change(~,~)
        v=str2double(edit.String);
        if ~isfinite(v) || v<0 || v>2147483647 || v~=fix(v),displayStats();return;end
        update(sel.Value,v)
    end
    function reset(~,~)
        update(sel.Value,T.Suggested(sel.Value))
    end
    function update(i,v)
        if ~T.Valid(i),return;end
        values=T.Threshold;values(i)=v;T=atom_detection(F,R.ID,values);
        dist.Children(1).YData=T.Threshold;displayStats()
    end
    function saveStats(~,~)
        [f,d]=uiputfile('*.csv','导出模型估计','Detection.csv');
        if ~isequal(f,0),writetable(T,fullfile(d,f),'Encoding','UTF-8');end
    end
    function saveLimits(~,~)
        [f,d]=uiputfile('*.csv','导出标定文件','PyBSI_Calibration.csv');
        if isequal(f,0),return;end
        try,writeLimits(fullfile(d,f));catch err,errordlg(err.message);end
    end
    function writeLimits(path)
        assert(all(T.Valid) && isequal(sort(double(T.ID(:))),(0:n-1)'),'缺少有效点位，不能导出完整阈值。')
        assert(isfield(R,'ROI0') && isequal(size(R.ROI0),[n 2]) && all(isfinite(R.ROI0(:))) && ...
            isfield(R,'Width') && isscalar(R.Width) && R.Width>0 && mod(R.Width,2)==1,'缺少原始 ROI 坐标或有效积分边长。')
        out=table(T.ID,T.Threshold,R.ROI0(:,1),R.ROI0(:,2),repmat(R.Width,n,1),repmat(F.Frame,n,1),...
            'VariableNames',{'id','threshold','x','y','width_px','frame'});
        writetable(out,path,'Encoding','UTF-8')
    end
end
