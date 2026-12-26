function D=atom_distribution(items,metric,parent,settings,notify)
% Spatial view and per-dataset summary of a common fitted quantity.
assert(~isempty(items),'请先选择数据集。')
keys={};perItem=cell(size(items));
for j=1:numel(items)
    s=items{j};
    assert(~isempty(s.Fit) && s.FitMetric==metric,'请先用相同指标拟合每组数据。')
    perItem{j}=atom_parameter_keys(s.Fit.Sites);
    keys=unique([keys perItem{j}],'stable');
end
assert(~isempty(keys),'没有可比较的参数。')
embedded=nargin>=3 && ~isempty(parent);
if embedded
    fig=parent;
else
    settings=struct('key','Center','group',1,'reference',1,'mode',1);
fig=figure('Name','参数分布与迭代趋势','NumberTitle','off','MenuBar','none','ToolBar','none',...
    'Color',[.95 .96 .98],'Position',[60 70 1160 730],'DefaultUicontrolFontName','Microsoft YaHei UI',...
    'DefaultAxesFontName','Microsoft YaHei UI','DefaultUicontrolFontSize',10,'Visible','off');
movegui(fig,'center')
end
names=cell(size(items));for j=1:numel(items),names{j}=sprintf('%d  %s',j,items{j}.Name);end
model=pop(.02,.19,keys);
idx=find(strcmp(keys,settings.key),1);if ~isempty(idx),model.Value=idx;end
group=pop(.225,.24,names);
mode=pop(.48,.17,{'原始参数','相对均值偏差','相对参考组差值','相对参考组变化 (%)','相对均值偏差 (%)'});
trend=pop(.66,.17,{'均值','标准差','相对标准差 (%)'});
trend.TooltipString='右下图统计量，对应汇总表 Mean、Std 和 RSD_pct。';
lastMode=settings.mode;
if isfield(settings,'trend') && ismember(settings.trend,1:3),trend.Value=settings.trend;end
reference=pop(.66,.17,names);reference.TooltipString='差值参考组，按 ID 配对';
uicontrol(fig,'Style','pushbutton','String','导出汇总 CSV','Units','normalized',...
    'Position',[.84 .936 .14 .047],'Callback',@write);
group.Value=min(numel(items),settings.group);
reference.Value=min(numel(items),settings.reference);
mode.Value=settings.mode;
for j=1:4
    a(j)=axes('Parent',fig,'Units','normalized','Position',[.087+.49*mod(j-1,2) .657-.36*floor((j-1)/2) .378 .205]); %#ok<AGROW>
end
tab=uitable(fig,'Units','normalized','Position',[.02 .02 .96 .16],'RowName',[],'FontSize',10);
stats=table();fig.Visible='on';draw();
D=struct('Figure',ancestor(fig,'figure'),'Axes',a,'group',group,'mode',mode,'parameter',model,'reference',reference,'trend',trend,'draw',@draw,'table',@summary);
    function h=pop(left,width,values)
        h=uicontrol(fig,'Style','popupmenu','String',values,'BackgroundColor','w','Units','normalized',...
            'Position',[left .932 width .05],'Callback',@(~,~)draw());
    end
    function out=summary()
        out=stats;
    end
    function write(~,~)
        [f,d]=uiputfile('*.csv','保存统计','summary.csv');
        if ~isequal(f,0),writetable(stats,fullfile(d,f),'Encoding','UTF-8');end
    end
    function y=values(s,key)
        q=s.Fit.Sites;y=nan(height(q),1);
        if ismember(key,q.Properties.VariableNames),y=double(q.(key));end
        y(q.Status~="ok" | ~isfinite(y))=NaN;
    end
    function draw()
        key=keys{model.Value};sel=group.Value;
        have=cellfun(@(c)ismember(key,c),perItem);
        labels=names;
        for jj=find(~have(:)).',labels{jj}=[labels{jj} ' [缺少参数]'];end
        group.String=labels;reference.String=labels;
        phase=strcmp(key,'Phase');
        if phase && mode.Value>3,mode.Value=3;end
        for ax=a,colorbar(ax,'off');atom_plot_tools('release',ax);cla(ax,'reset');axis(ax,'normal');grid(ax,'on');ax.FontSize=8;end
        ref=items{reference.Value};rv=values(ref,key);
        if mode.Value==1
            if lastMode~=1,trend.Value=1;end
            if phase
                if trend.Value>2,trend.Value=1;end
                trend.String={'圆均值','圆标准差'};
            else
                trend.String={'均值','标准差','相对标准差 (%)'};
            end
            reference.Visible='off';reference.Enable='off';trend.Visible='on';
        else
            trend.Visible='off';reference.Visible='on';reference.Enable='off';
            if ismember(mode.Value,[3 4]),reference.Enable='on';end
        end
        lastMode=mode.Value;
        stats=table();
        for ii=1:numel(items)
            cur=items{ii};r=cur.R;id=r.ID(:);
            y=values(cur,key);e=nan(size(y));
            if ismember([key 'SE'],cur.Fit.Sites.Properties.VariableNames),e=cur.Fit.Sites.([key 'SE']);end
            if mode.Value==4
                [ok,loc]=ismember(id,ref.R.ID);
                base=nan(size(id));base(ok)=rv(loc(ok));base(base==0)=NaN;
                er=nan(size(id));
                if ismember([key 'SE'],ref.Fit.Sites.Properties.VariableNames)
                    er(ok)=ref.Fit.Sites.([key 'SE'])(loc(ok));
                end
                e=100*hypot(e./base,(y./base).*(er./base));
                if ii==reference.Value,e(:)=0;end
                y=100*(y./base-1);
            elseif mode.Value==5
                base=mean(y,'omitnan');if base==0,base=NaN;end
                y=100*(y./base-1);e(:)=NaN;
            elseif mode.Value==3
                [ok,loc]=ismember(id,ref.R.ID);
                y(~ok)=NaN;y(ok)=y(ok)-rv(loc(ok));
                if ii==reference.Value,e(:)=0;
                elseif ismember([key 'SE'],ref.Fit.Sites.Properties.VariableNames)
                    e(ok)=hypot(e(ok),ref.Fit.Sites.([key 'SE'])(loc(ok)));
                else,e(:)=NaN;end
            elseif mode.Value==2
                if phase,y=y-angle(mean(exp(1i*y),'omitnan'));else,y=y-mean(y,'omitnan');end
                e(:)=NaN;
            end
            if phase,y=angle(exp(1i*y));end
            good=isfinite(y);n=nnz(good);mu=mean(y,'omitnan');sd=std(y,0,'omitnan');cv=NaN;
            if phase && n
                z=mean(exp(1i*y(good)));mu=angle(z);sd=sqrt(max(0,-2*log(abs(z))));
            elseif n>1 && abs(mu)>eps && mode.Value==1
                cv=100*sd/abs(mu);
            end
            if n<2,sd=NaN;end
            review=NaN;
            if ismember('Quality',cur.Fit.Sites.Properties.VariableNames),review=nnz(cur.Fit.Sites.Quality=="复核");end
            usable=good & isfinite(e) & e>0;
            wm=NaN;we=NaN;
            if any(usable) && ~phase && ~isfield(cur.Fit,'Joint')
                wt=1./e(usable).^2;wm=sum(wt.*y(usable))/sum(wt);we=1/sqrt(sum(wt));
            end
            stats=[stats;table(string(names{ii}),string(key),string(mode.String{mode.Value}),mu,sd,cv,n,numel(y),review,string(r.Root),wm,we,...
                'VariableNames',{'Experiment','Parameter','Mode','Mean','Std','RSD_pct','Valid','Total','Review','Folder','WeightedMean','WeightedSE'})];
            if isfield(cur,'Stale') && cur.Stale,names{ii}=char(erase(string(names{ii})," [待拟合]")+" [待拟合]");end
            if ii~=sel,continue;end
            if ~have(ii) || (ismember(mode.Value,[3 4]) && ~have(reference.Value))
                txt=['当前组缺少 ' key];
                if have(ii),txt=['参考组缺少 ' key];end
                for missingAxis=a(1:3)
                    text(missingAxis,.5,.5,txt,'Units','normalized','HorizontalAlignment','center','Interpreter','none')
                end
                continue
            end
            axisName=key;if mode.Value>=4,axisName=[key ' (%)'];end
            e(~isfinite(e))=0;
            errorbar(a(1),id,y,e,'o-','Color',[0 .39 .73],'LineWidth',1.2);
            title(a(1),names{ii},'Interpreter','none');ylabel(a(1),axisName);xlabel(a(1),'Atom site ID')
            if n,histogram(a(3),y(good),'FaceColor',[0 .51 .52]);end
            title(a(3),'参数直方图');xlabel(a(3),axisName);ylabel(a(3),'点位数')
            if isfield(r,'ROI') && size(r.ROI,1)==numel(y) && size(r.ROI,2)==2
                xy=r.ROI;span=max(xy,[],1)-min(xy,[],1);
                pad=.09*max([span 1]);
                pixels=getpixelposition(a(2));ratio=min(.77*pixels(3)/max(1,span(1)+2*pad),pixels(4)/max(1,span(2)+2*pad));
                nearest=Inf;
                for kk=1:size(xy,1)
                    gaps=hypot(xy(:,1)-xy(kk,1),xy(:,2)-xy(kk,2));gaps(kk)=Inf;
                    nearest=min(nearest,min(gaps));
                end
                marker=min(160,max(6,(.60*ratio*nearest)^2));
                scatter(a(2),xy(:,1),xy(:,2),marker,y,'filled');
                axis(a(2),'equal');a(2).YDir='reverse';
                xlim(a(2),[min(xy(:,1))-pad max(xy(:,1))+pad])
                ylim(a(2),[min(xy(:,2))-pad max(xy(:,2))+pad])
                colorbar(a(2));title(a(2),'ROI 空间分布 · 图像坐标')
            else
                title(a(2),'没有 ROI 坐标')
            end
        end
        % Use the exact summary column for each point; do not refit the mean trace.
        stat='Std';name='标准差';
        if mode.Value==1
            fields={'Mean','Std','RSD_pct'};stat=fields{trend.Value};name=trend.String{trend.Value};
        elseif mode.Value>=4
            name='标准差 (百分点)';
        elseif phase
            name='圆标准差';
        end
        values4=stats.(stat);
        plot(a(4),1:height(stats),values4,'o-','Color',[.85 .33 .09],'LineWidth',1.4);
        a(4).XTick=unique(round(linspace(1,height(stats),min(10,height(stats)))));
        xlim(a(4),[.8 height(stats)+.2])
        title(a(4),[key '  ·  各组' name],'Interpreter','none')
        xlabel(a(4),'数据集序号');ylabel(a(4),name)
        if ~any(isfinite(values4))
            msg='无有效统计值';
            if strcmp(stat,'RSD_pct'),msg='需要至少两个有效点位且均值非零';end
            text(a(4),.5,.5,msg,'Units','normalized','HorizontalAlignment','center','FontSize',8)
        end
        stats.FitStale=reshape(cellfun(@(it)isfield(it,'Stale') && it.Stale,items),[],1);
        stats.HasParameter=have(:);
        stats.Note=strings(height(stats),1);
        for k=1:numel(items),if isfield(items{k},'Note'),stats.Note(k)=items{k}.Note;end,end
        tab.ColumnName=stats.Properties.VariableNames;
        tab.Data=[cellstr(stats.Experiment),cellstr(stats.Parameter),cellstr(stats.Mode),num2cell(stats{:,4:9}),cellstr(stats.Folder),num2cell(stats.WeightedMean),num2cell(stats.WeightedSE),num2cell(stats.FitStale),num2cell(stats.HasParameter),cellstr(regexprep(stats.Note,'[\r\n]+',' '))];
        tab.ColumnWidth={118,86,120,83,78,75,58,55,60,240,112,112,74,104,180};
        for k=1:4
            styleKey=sprintf('Distribution%d',k);
            if k==4,styleKey=sprintf('Distribution4_%s_%d',stat,mode.Value);end
            if ~isempty(a(k).Children),atom_plot_tools('attach',a(k),styleKey);end
        end
        if embedded
            notify(stats,struct('key',key,'group',sel,'reference',reference.Value,'mode',mode.Value,'trend',trend.Value));
        end
    end
end
