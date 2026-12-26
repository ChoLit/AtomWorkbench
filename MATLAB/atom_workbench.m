function W = atom_workbench(folder,workspaceFile)
%ATOM_WORKBENCH Interactive offline viewer for PyBSI data and saved results.
%   atom_workbench
%   W = atom_workbench('D:\Data\experiment');
%   W.open(path); W.toggle(1); W.open(otherPath); W.toggle(2);
%   W.fitSelected(); W.view(5); W.export(pathToNewCSV);
% Requires batch_atom_count and fit_atom_count on the MATLAB path.
scanCache=[];
A=[]; lastKey='Center'; currentTable=table(); busy=false; closing=false; refreshing=false; lastYield=tic;
paper=[1 1 1]; bg=[.94 .957 .973]; ink=[.08 .16 .25];
muted=[.29 .38 .46]; blue=[.02 .34 .68]; teal=[0 .46 .43]; orange=[.82 .34 .09];
font='Microsoft YaHei UI';
fig=figure('Tag','AtomWorkbenchMain','Name','Atom Counter  |  原子数据分析','NumberTitle','off','Color',bg,...
    'MenuBar','none','ToolBar','none','Units','pixels','Position',[20 60 1380 785],...
    'DefaultUicontrolFontName',font,'DefaultUicontrolFontSize',10,...
    'DefaultAxesFontName',font,'DefaultAxesFontSize',9,'Visible','off');
movegui(fig,'center')
head=panel(fig,paper); side=panel(fig,paper); page=panel(fig,paper);
pendingRead=false;tracking=false(0,1);signatures=strings(0,1);states=strings(0,1);stamps=states;imported=states;baseDetail='';paths=strings(0,1); names=strings(0,1); cache={}; refs={}; marked=false(0,1); activeIdx=0;
library=panel(fig,paper);
stream=containers.Map('KeyType','char','ValueType','any');
options=struct('weighted',false,'seed',false,'quality',[.7 .5 0],'limits',struct(),'range',[]);

archives={};savedActive=0;sessionPrefs={};notes=strings(0,1);visibleRows=[];selected=1;collapsed=strings(0,1);
autoRestore=nargout==0 && nargin==0;
sessionFile=fullfile(prefdir,'atom_workbench_session_v2.mat');
if nargin>=2,sessionFile=char(workspaceFile);end
focused=false; showSettings=true;
searchLab=label(library,'搜索',9,muted);
search=editbox(library,'',@refreshLibrary);search.TooltipString='按实验名、路径、备注或状态搜索，回车确认';
ordering=pop(library,{'原顺序','名称','目录树','状态'},@refreshLibrary);
selectVisible=button(library,'全选可见',@markVisible,bg);
annotate=button(library,'备注',@editNote,bg);
labelMode=1;noteKnown=false(0,1);
projectMenu=uimenu(fig,'Label','项目');
uimenu(projectMenu,'Label','保存项目…','Callback',@(~,~)guard(@()saveProject('',false)));
uimenu(projectMenu,'Label','读取全部并保存项目…','Callback',@(~,~)guard(@()saveProject('',true)));
uimenu(projectMenu,'Label','打开项目（先显示列表）…','Separator','on','Callback',@(~,~)guard(@()projectDialog(false)));
uimenu(projectMenu,'Label','导入其他项目的数据用于比较…','Callback',@(~,~)guard(@()projectDialog(true)));
uimenu(projectMenu,'Label','恢复项目上次视图','Callback',@(~,~)guard(@restoreProjectView));
uimenu(projectMenu,'Label','读取选中目录','Separator','on','Callback',@(~,~)guard(@readSelected));
canExport=~isdeployed && ~isappdata(groot,'AtomWorkbenchIsolated');
if canExport
    uimenu(projectMenu,'Label','导出选中实验和拟合到工作区','Separator','on','Callback',@(~,~)guard(@()toWorkspace()));
    uimenu(projectMenu,'Label','仅导出当前实验和拟合到工作区','Callback',@(~,~)guard(@()toWorkspace('AW','current')));
end
noteMenu=uimenu(fig,'Label','数据集备注');
uimenu(noteMenu,'Label','编辑备注','Callback',@(~,~)guard(@editNote));
uimenu(noteMenu,'Label','另存备注到实验目录','Callback',@(~,~)guard(@writeNote));
labelOptions={'图例用实验名','图例用备注','图例用实验名和备注'};
labelMenus=gobjects(1,3);
for li=1:3
    labelMenus(li)=uimenu(noteMenu,'Label',labelOptions{li},'Callback',@(~,~)guard(@()setLabelMode(li)));
end
labelMenus(1).Separator='on';labelMenus(1).Checked='on';
deriveExpr='';deriveIds=[];omitReview=false;
sharedFields=struct();
background=[];bgTimer=[];exportStop=false;
bgMenu=uimenu(fig,'Label','后台任务');
uimenu(bgMenu,'Label','后台拟合当前实验','Callback',@(~,~)guard(@()startFit(false)))
uimenu(bgMenu,'Label','后台拟合已选组','Callback',@(~,~)guard(@()startFit(true)))
stopBtn=uimenu(bgMenu,'Label','取消后台拟合','Enable','off','Callback',@(~,~)cancelFit());
uimenu(bgMenu,'Label','批量导出图片','Separator','on','Callback',@(~,~)guard(@batchDialog))
uimenu(bgMenu,'Label','停止批量导出','Callback',@(~,~)stopExport())
heatScale='linear';
heatMenu=uimenu(fig,'Label','热力图横轴');
linMenu=uimenu(heatMenu,'Label','线性','Checked','on','Callback',@(~,~)guard(@()heatMode('linear')));
logMenu=uimenu(heatMenu,'Label','对数','Callback',@(~,~)guard(@()heatMode('log')));
toolsMenu=uimenu(fig,'Label','分析工具');
for entry={'拟合设置',@editOptions;'联合拟合参数',@sharedDialog;'探测质量与阈值',@detectionView;'派生参数与筛选',@derivedDialog;'筛选数据',@filterDialog;'参数分布与汇总',@distribution;'导出当前图',@exportPlot;...
        '选择多个点位',@chooseSites;'保存分析模板',@saveTemplate;'应用分析模板',@loadTemplate;...
        '保存工作区',@saveSession;'恢复工作区',@restoreSession;'显示或隐藏设置栏',@foldSide}.'
    uimenu(toolsMenu,'Label',entry{1},'Callback',@(~,~)guard(entry{2}));
end
liveBox=uicontrol(library,'Style','checkbox','String','实时刷新','Value',0,...
    'BackgroundColor',paper,'ForegroundColor',blue,'FontSize',9,'Callback',@(~,~)liveChanged());
liveBox.TooltipString='每 3 秒检查当前及加入比较的运行中实验，文件更新后刷新图表';
libTitle=label(library,'数据集',11,ink);libTitle.FontWeight='bold';
addOne=button(library,'添加数据集',@()choose(false),blue);
scanRoot=button(library,'扫描目录',@browseRoot,bg);
scanRoot.TooltipString='递归查找所有 images 文件夹。首次选中时才读取实验。';
datasets=uicontrol(library,'Style','listbox','BackgroundColor',paper,'ForegroundColor',ink,...
    'FontSize',9,'String',{},'Callback',@(~,~)guard(@listClick));
libDetail=label(library,'点击目录查看详情',9,muted);
noteText=uicontrol(library,'Style','edit','Min',0,'Max',10,'HorizontalAlignment','left',...
    'FontSize',9,'ForegroundColor',ink,'BackgroundColor',bg,'Enable','inactive','String','暂无备注');
toggleBtn=button(library,'加入比较',@toggleSelected,bg);
resetBtn=button(library,'清空选择',@unmark,bg);
compareBtn=button(library,'比较所选',@compareMarked,blue);
dropBtn=button(library,'从列表移除',@dropData,bg);
dropBtn.TooltipString='仅从内存移除，保留实验文件';
banner=label(head,'Atom Counter',15,ink); banner.FontWeight='bold';
sub=label(head,'原子数据分析工作台',10,muted);
openBtn=button(head,'打开实验',@()choose(false),blue);
loadBtn=button(head,'打开快照',@()choose(true),bg);
saveBtn=button(head,'保存快照',@()saveDialog(),bg);
csvBtn=button(head,'导出表格',@()exportDialog(),bg);
styleBtn=button(head,'图片样式',@()plotAction('edit'),bg);
imageBtn=button(head,'导出图片',@exportPlot,blue);
scanCsv=button(head,'导出扫描',@exportScan,bg);
workspaceBtn=gobjects(0);
if canExport
    workspaceBtn=button(head,'工作区',@()toWorkspace(),teal);
    workspaceBtn.TooltipString='导出勾选的实验与拟合到 MATLAB 工作区，无勾选时导出当前实验';
end
multiBtn=button(head,'多组比较',@multiWindow,blue);
focusBtn=button(head,'专注图表',@toggleFocus,bg);
focusBtn.TooltipString='F11 切换图表布局，Esc 恢复';
status=label(fig,'选择实验根目录或 images 文件夹，也可以打开之前保存的快照。',9,muted);
leftTitle=label(side,'读取设置',11,ink); leftTitle.FontWeight='bold';
source=pop(side,{'自动 · 优先占据','占据 0/1','ROI 积分','原图 TIFF','积分 · 自动阈值'},[]);
srcs=["auto","occupancy","counts","images","counts"];
source.TooltipString='修改读取设置后点“重新读取”。自动模式优先读取占据。';
cycleLab=label(side,'周期',9,muted); pairLab=label(side,'帧对',9,muted);
cycle=editbox(side,'',[]); pair=editbox(side,'',[]);
cycle.TooltipString='留空读取实验周期，每 shot 任意正整数帧';
pair.TooltipString='例 1 2 或 2 5。留空采用实验默认值';
reloadBtn=button(side,'重新读取',@reload,blue);
countBtn=button(side,'原子数筛选',@countDialog,bg);
countBtn.TooltipString='按基准帧原子总数筛选 shot，可用固定值或每组的 VarList 值。';
dispTitle=label(side,'查看数据',11,ink); dispTitle.FontWeight='bold';
metric=pop(side,{'条件存活率','第一选定帧占据率','第二选定帧占据率','第一选定帧平均 count','第二选定帧平均 count','占据率差 (后−前)','平均积分差 (后−前)','平均积分比 (后/前)'},@metricChanged);
site=pop(side,{'全部点位'},@siteChanged);
scopeBtn=button(side,'分析点位',@siteScopeDialog,bg);
scopeBtn.TooltipString='按原始 ID 限定统计、拟合、比较和导出的点位。可恢复全部。';
picked=[];anchor=[];resultCols=[];
site.TooltipString='点击热图选择，Ctrl 增删，Shift 连选，双击恢复平均';
group=pop(side,{'变量组'},@redraw);
arrRules={'varlist','fixed','filled','strict'};arrConfigured=false;
arrRule=pop(page,{'全阵列总数 = VarList','全阵列总数 = 固定值','指定点位全满','指定点位全满且外围为空'},@arrChanged);
arrRule.Value=3;
arrCount=editbox(page,'5',@arrChanged);
arrCount.TooltipString='固定的 F2 全阵列原子数';
laterFrame=pop(page,{'F3'},@arrChanged);
arrRare=uicontrol(page,'Style','checkbox','Units','pixels','String','含单次点位','BackgroundColor',paper,...
    'TooltipString','显示仅有一次有效 F2 占据的点位，完整结果始终包含在导出表中。','Callback',@(~,~)guard(@arrChanged));
arrLabel=label(page,'F2 成功判据',9,ink);
arrControls=[arrLabel arrRule arrCount laterFrame arrRare];
xlab=editbox(side,'VarList',@redraw);
xlab.TooltipString='输入横轴标题及单位，如 Detuning (MHz)';
palette=pop(side,{'viridis','parula','turbo','gray','hot'},@redraw);
fitTitle=label(side,'拟合',11,ink); fitTitle.FontWeight='bold';
models={'gaussian','lorentzian','dampedcos','gausscos','raman','expdecay','exprise','expgrowth','doublegaussian','doublepoisson','multigaussian','multilorentzian'};
models=[models {'poisson','doublegaussian_scan','doublelorentzian','poisson_scan','doublepoisson_scan'}];
modelLabels=models;
modelLabels(9:17)={'直方图 · 双高斯','直方图 · 双泊松','multigaussian','multilorentzian',...
    '直方图 · 单泊松','扫描 · 双高斯','扫描 · 双洛伦兹','扫描 · 单泊松','扫描 · 双泊松'};
histModels=[9 10 13];variablePeaks=[11 12];twoPeaks=[14 15];poisScans=[16 17];
model=pop(side,modelLabels,@modelChanged);
histMode=pop(side,{'事件数','概率','PDF · 概率密度'},@redraw);
histMode.Visible='off';histMode.TooltipString='仅改变显示单位，拟合使用原始频数';
layerNames={'背景散点','平均数据','平均拟合','目标数据','目标拟合'};
layerColors=[muted;blue;blue;orange;orange];
scanLayers=gobjects(1,5);
for li=1:5
    scanLayers(li)=uicontrol(page,'Style','checkbox','String',layerNames{li},...
        'Value',1,'FontSize',9,'BackgroundColor',paper,'ForegroundColor',layerColors(li,:),...
        'Visible','off','Callback',@(~,~)guard(@redraw));
end
set(scanLayers(4:5),'TooltipString','在左侧选择 ID 或单击上方热图的目标点位')
errorBox=uicontrol(page,'Style','checkbox','String','误差棒','FontSize',9,'BackgroundColor',paper,...
    'TooltipString','平均值为跨点位 SEM。单点占据率和存活率按有效 shot 数估算，单帧积分为 shot 间 SEM。',...
    'Callback',@(~,~)guard(@redraw));
resBox=uicontrol(page,'Style','checkbox','String','残差','FontSize',9,'BackgroundColor',paper,...
    'TooltipString','显示拟合区间内的观测值减去拟合值','Callback',@(~,~)guard(@redraw));
actions=pop(page,{'扫描工具','选择多个点位','选择拟合范围','设置峰初值','清除范围','清除峰初值','保存分析模板','应用分析模板','联合拟合参数','派生参数与筛选'},@scanAction);
fitDetails=uitable(page,'Units','pixels','Visible','off','FontName',font,'FontSize',9,...
    'CellSelectionCallback',@(~,ev)guard(@()focusResult(ev.Indices)),'RowName',{},'ColumnName',{},'ColumnWidth','auto','BackgroundColor',[1 1 1;.94 .97 1]);
formula=label(side,'',8,blue); formula.BackgroundColor=[.93 .96 1];formula.HorizontalAlignment='center';
autoFit=uicontrol(side,'Style','checkbox','String','自动拟合','BackgroundColor',paper,...
    'ForegroundColor',ink,'FontSize',9,'TooltipString','自动拟合当前缓存。实时刷新时也跟踪勾选的运行中实验。',...
    'Callback',@(~,~)guard(@autoChanged));
tLab=label(side,'脉冲 T',9,muted); duration=editbox(side,'',@autoChanged);
peakCount=editbox(side,'2',@autoChanged);peakCount.Visible='off';
peakCount.TooltipString='峰数 K ≥ 2，至少需要 3K + 2 个不同扫描值';
fitBtn=button(side,'拟合当前数据',@fitNow,teal);
batchTitle=label(side,'多组分析',11,ink);batchTitle.FontWeight='bold';
batchFit=button(side,'拟合所选',@fitMarked,teal);
batchSummary=button(side,'参数分布',@distribution,bg);
batchOptions=button(side,'拟合设置',@editOptions,bg);
batchFilter=button(side,'筛选数据',@filterDialog,bg);
batchInfo=label(side,'',9,muted);refreshLibrary()

nameLab=label(page,'打开一组实验数据',13,ink); nameLab.FontWeight='bold';
details=label(page,'可直接读取新版变量目录、旧版整表及分析快照',9,muted);
tabs=gobjects(1,8);
tabNames={'扫描与拟合','逐帧占据','计数直方图','多组曲线','参数比较','参数分布','逐帧留存','重排列'};
view=1;
for k=1:numel(tabs)
    tabs(k)=button(page,tabNames{k},@()changeView(k),blue);
end
paramSelect=pop(page,{'拟合后选择参数'},@chooseParameter);
unit=editbox(page,'',@redraw); unit.TooltipString='填写参数单位，仅改变图轴文字，不换算数值';
unitLab=label(page,'单位',9,muted);
paramFit=button(page,'拟合所选',@fitMarked,teal);
paramInfo=label(page,'',9,muted);
ax1=axes('Parent',page,'Units','pixels'); ax2=axes('Parent',page,'Units','pixels');
axRes=axes('Parent',page,'Units','pixels','Visible','off');
gridTable=uitable(page,'Units','pixels','Data',{},'RowName',[],...
    'FontName',font,'FontSize',9,'BackgroundColor',[1 1 1;.95 .97 .99]);
hint=label(page,'',9,muted);
emptyLab=label(page,sprintf(['先打开一个 PyBSI 实验目录\n\n' ...
    '01    查看变量扫描、逐帧占据和积分分布\n\n' ...
    '02    将需要对比的实验依次加入比较\n\n' ...
    '03    拟合所选实验，查看多组参数并导出']),12,muted);
emptyLab.HorizontalAlignment='center';
distPanel=panel(page,paper);distPanel.Visible='off';
distState=struct('key','Center','group',1,'reference',1,'mode',1);
distHandle=[];distOverride={};
fig.SizeChangedFcn=@(~,~)layout();
fig.WindowKeyPressFcn=@handleLayoutKey;
layout(); redraw();
poller=timer('Tag','AtomWorkbenchLive','ExecutionMode','fixedSpacing','Period',3,'BusyMode','drop','TimerFcn',@(~,~)liveTick());
fig.DeleteFcn=@(~,~)stopPolling();
start(poller)
fig.CloseRequestFcn=@(~,~)closeWorkspace();
fig.Visible='on';
if autoRestore
    try
        restoreSession()
    catch startupError
        autoRestore=false;
        message("工作区恢复失败，已暂停自动保存以保护原文件。"+string(startupError.message),true)
    end
end
W=struct('Figure',fig,'open',@(f)loadData(f),...
    'analysisSites',@analysisSites,...
    'atomCount',@atomCount,...
    'rearrangement',@()arrResults(capture()),'laterFrame',laterFrame,'arrRule',arrRule,'arrCount',arrCount,'arrRare',arrRare,...
    'setNote',@setNote,'writeNote',@writeNote,'noteBox',noteText,'legendMode',@setLabelMode,'projectSave',@saveProject,'projectOpen',@openProject,'projectRestore',@restoreProjectView,'sessionSave',@saveSession,'sessionRestore',@restoreSession,'axes',[ax1 ax2],'figureExport',@(p)saveAxes(ax1,p),'configure',@configureFit,'search',search,'ordering',ordering,'filter',@applyFilter,'distribution',@distribution,'formula',formula,'autoFit',autoFit,'live',liveBox,'poll',@liveTick,'scan',@scanTree,'list',datasets,'select',@selectData,'toggle',@toggleData,'compare',@compareMarked,...
    'reload',@reload,'exportScan',@exportScan,'toWorkspace',@toWorkspace,'multi',@multiWindow,'save',@saveTo,'export',@exportTo,'view',@changeView,...
    'background',@startFit,'cancel',@cancelFit,'pending',@pendingFit,'duration',duration,'batch',@batchFigures,'shared',@configureShared,'derived',@configureDerived,'detection',@detectionView,'pick',@pickSite,'residual',axRes,'showResidual',resBox,'errors',errorBox,'scanTools',actions,...
    'saveTemplate',@saveTemplate,'loadTemplate',@loadTemplate,'setRange',@setRange,'setPeaks',@setPeaks,...
    'fit',@fitNow,'result',@result,'table',@tableNow,'source',source,'model',model,'histMode',histMode,'fitDetails',fitDetails,'scanLayers',scanLayers,'peakCount',peakCount,...
    'site',site,'metric',metric,'group',group,'cycle',cycle,'pair',pair,'xlabel',xlab,'parameter',paramSelect,'unit',unit,'fitSelected',@fitMarked,'parameterKey',@chooseParameter);
if nargin>0 && strlength(string(folder))>0, guard(@()loadData(folder)); end


    function h=panel(parent,c)
        h=uipanel('Parent',parent,'Units','pixels','BorderType','none','BackgroundColor',c);
    end
    function h=label(parent,txt,sz,c)
        back=bg; if ~isgraphics(parent,'figure'),back=parent.BackgroundColor;end
        h=uicontrol(parent,'Style','text','Units','pixels','String',txt,'FontSize',sz,...
            'HorizontalAlignment','left','ForegroundColor',c,'BackgroundColor',back);
    end
    function h=button(parent,txt,cb,c)
        fg=paper; if isequal(c,bg),fg=ink;end
        h=uicontrol(parent,'Style','pushbutton','Units','pixels','String',txt,...
            'ForegroundColor',fg,'BackgroundColor',c,'Callback',@(~,~)guard(cb));
    end
    function h=pop(parent,items,cb)
        h=uicontrol(parent,'Style','popupmenu','Units','pixels','String',items,...
            'BackgroundColor',paper,'ForegroundColor',ink);
        if ~isempty(cb), h.Callback=@(~,~)guard(cb); end
    end
    function h=editbox(parent,txt,cb)
        h=uicontrol(parent,'Style','edit','String',txt,'BackgroundColor',paper,'Units','pixels',...
            'HorizontalAlignment','left','ForegroundColor',ink);
        if ~isempty(cb), h.Callback=@(~,~)guard(cb); end
    end
    function foldSide()
        showSettings=~showSettings;
        focused=false;layout()
    end
    function handleLayoutKey(~,event)
        if strcmp(event.Key,'f11') || (focused && strcmp(event.Key,'escape'))
            toggleFocus()
        end
    end
    function toggleFocus()
        focused=~focused;
        layout()
    end
    function listClick()
        if isempty(visibleRows) || ~isscalar(datasets.Value) || datasets.Value<1 || datasets.Value>numel(visibleRows),return;end
        row=visibleRows(datasets.Value);
        if row<0
            parent=fileparts(paths(-row));
            if any(collapsed==parent),collapsed(collapsed==parent)=[];else,collapsed(end+1)=parent;end
            refreshLibrary()
        else
            selectData(row)
        end
    end
    function markVisible()
        for ix=reshape(visibleRows(visibleRows>0),1,[])
            try
                fetch(ix);marked(ix)=true;
            catch err
                message("跳过 "+paths(ix)+" "+string(err.message),true)
            end
        end
        refreshLibrary();if view>=4,redraw();end
    end
    function editNote()
        if isempty(paths) || ~ismember(selected,visibleRows),return;end
        val=inputdlg('实验备注（可多行）','编辑备注',[5 56],{char(notes(selected))});
        if ~isempty(val),setNote(strjoin(cellstr(val{1}),newline));end
    end
    function setNote(txt)
        assert(~isempty(paths),'请先选中数据集。')
        val=string(txt);assert(isscalar(val),'请输入一条备注。')
        notes(selected)=strip(val);noteKnown(selected)=true;
        if ~isempty(cache{selected}),cache{selected}.Note=notes(selected);end
        if activeIdx==selected && ~isempty(A),A.Note=notes(selected);end
        refreshLibrary();redraw();refreshNoteWindows()
        message('备注已更新。可从“数据集备注”菜单另存到实验目录。',false)
    end
    function refreshNoteWindows()
        for h=reshape(findall(groot,'Type','figure','Tag','AtomMany'),1,[])
            if isequal(getappdata(h,'LiveOwner'),fig),fn=getappdata(h,'UpdateLabels');if ~isempty(fn),fn();end,end
        end
    end
    function setLabelMode(id)
        labelMode=id;set(labelMenus,'Checked','off');labelMenus(id).Checked='on';
        redraw();refreshNoteWindows()
    end
    function path=noteFile(root)
        path="";
        if ~isfolder(root),return;end
        [base,leaf]=fileparts(root);
        if strcmpi(leaf,'images'),root=base;end
        path=fullfile(root,'AtomWorkbench.note.txt');
    end
    function writeNote()
        assert(~isempty(paths) && ismember(selected,visibleRows),'请先选中实验目录。')
        path=noteFile(paths(selected));
        assert(strlength(path)>0,'快照的备注随另存快照保存。写入目录请选原实验。')
        if isfile(path)
            answ=questdlg(char("覆盖已有备注文件？"+newline+path),'保存备注','覆盖','取消','取消');
            if ~strcmp(answ,'覆盖'),return;end
        end
        tmp=tempname(fileparts(char(path)));
        fid=fopen(tmp,'w','n','UTF-8');assert(fid>=0,'无法创建备注文件。')
        result=fprintf(fid,'%s',char(notes(selected)));rc=fclose(fid);
        assert(result>=0 && rc==0,'写入备注失败。')
        movefile(tmp,path,'f');message("已保存 "+path,false)
    end
    function str=brief(txt)
        str=regexprep(string(txt),'[\r\n\t]+','  ');
    end
    function txt=noteFor(it)
        txt="";
        if isfield(it,'Note'),txt=string(it.Note);end
        if isfield(it,'LibraryPath')
            ix=find(strcmpi(paths,it.LibraryPath),1);
            if ~isempty(ix) && noteKnown(ix),txt=notes(ix);end
        end
    end
    function txt=displayName(it)
        txt=string(it.Name);val=brief(noteFor(it));
        if strlength(val)>0
            if labelMode==2,txt=val;elseif labelMode==3,txt=txt+" · "+val;end
        end
        txt=char(txt);
    end
    function importNote(ix,it)
        if ~noteKnown(ix) && isfield(it,'Note')
            notes(ix)=string(it.Note);noteKnown(ix)=true;
        end
    end
    function readSelected()
        pos=datasets.Value;
        assert(isscalar(pos) && pos>=1 && pos<=numel(visibleRows) && visibleRows(pos)>0,'请先选择一个数据集。')
        selectData(visibleRows(pos))
    end
    function saveProject(dest,includeAll)
        if nargin<2,includeAll=false;end
        assert(~isempty(paths),'请先添加数据集。')
        assert(isempty(background),'请等待后台拟合完成或取消后再保存。')
        if nargin<1 || isempty(dest)
            [file,folder2]=uiputfile('*.mat','保存项目',[datestr(now,'yyyymmdd_HHMMSS') '_project.mat']);
            if isequal(file,0),return;end
            dest=fullfile(folder2,file);
        end
        dest=char(dest);
        if ~endsWith(lower(dest),'.mat'),dest=[dest '.mat'];end
        assert(~any(strcmpi(regexprep(paths,'#\d+[.]mat$',''),canonical(dest))),'请另选项目文件名，避免覆盖列表中的来源。')
        remember()
        if includeAll
            for ix=1:numel(paths)
                checkpoint()
                if isempty(cache{ix}) && isempty(archives{ix})
                    try,fetch(ix);catch err,error('无法归档 %s，原项目未更改。%s',char(paths(ix)),err.message);end
                end
            end
        end
        checkpoint()
        entries=cell(size(cache));blankRefs=cell(size(cache));
        for ix=1:numel(paths)
            if ~isempty(cache{ix}) || ~isempty(archives{ix}),entries{ix}=sprintf('dataset_%06d',ix);end
        end
        current=activeIdx;if current==0,current=savedActive;end
        archiveID=char(java.util.UUID.randomUUID());
        project=struct('Version',2,'ArchiveID',archiveID,'HeatScale',heatScale,'Created',datestr(now,31),'Paths',paths,'Names',names,...
            'Items',{entries},'Refs',{blankRefs},'Prefs',{sessionPrefs},'Notes',notes,'Known',noteKnown,...
            'Marked',marked,'Active',current,'Selected',selected,'Order',ordering.Value,...
            'LabelMode',labelMode,'Options',options,'Shared',sharedFields,'Derived',deriveExpr,...
            'DerivedIDs',deriveIds,'OmitReview',omitReview,'Layers',[scanLayers.Value],...
            'Errors',errorBox.Value,'Residual',resBox.Value,'Histogram',histMode.Value);
        project.Arrangement={arrRule.Value,arrCount.String,laterFrame.Value,arrRare.Value,arrConfigured};
        tmp=[tempname(fileparts(dest)) '.mat'];
        cleanupFile=onCleanup(@()removeTemporary(tmp));
        save(tmp,'project','-v7.3')
        for ix=1:numel(entries)
            if isempty(entries{ix}),continue;end
            checkpoint()
            if isempty(cache{ix})
                [savedItem,savedRefs]=readArchive(archives{ix},paths(ix));
            else
                savedItem=cache{ix};savedRefs=refs{ix};
            end
            writeArchive(tmp,entries{ix},savedItem,savedRefs,archiveID)
            savedItem=[];savedRefs=[];
        end
        checkpoint()
        movefile(tmp,dest,'f')
        for ix=1:numel(entries)
            if ~isempty(archives{ix})
                archives{ix}=struct('id',archiveID,'file',canonical(dest),'key',entries{ix},'prefix',"");
            end
        end
        message(sprintf('项目已保存，含 %d 组分析数据，%d 组仅保存路径。  %s',nnz(~cellfun(@isempty,entries)),nnz(cellfun(@isempty,entries)),dest),false)
    end
    function removeTemporary(tmp)
        if isfile(tmp),delete(tmp);end
    end
    function projectDialog(merge)
        [file,folder2]=uigetfile('*.mat','选择工作台项目');
        if isequal(file,0),return;end
        srcFile=fullfile(folder2,file);
        if merge
            openProject(srcFile,true)
        else
            projectTrace('create window',0)
            child=atom_workbench();
            try,child.projectOpen(srcFile,false,true);catch err,if isgraphics(child.Figure),delete(child.Figure);end;rethrow(err);end
        end
    end
    function restoreProjectView()
        assert(savedActive>0,'该项目未记录当前实验。')
        rec=fetch(savedActive);view=rec.Mode;
        if isfield(rec,'DistState'),distState=rec.DistState;end
        if view>=4 && any(marked(:) & cellfun(@isempty,cache(:)) & cellfun(@isempty,archives(:))),view=1;end
        projectTrace('restore view',view)
        displayItem(rec,savedActive,false)
    end
    function openProject(srcFile,merge,listOnly)
        if nargin<2,merge=false;end
        if nargin<3,listOnly=false;end
        if ~busy
            busy=true;openCleanup=onCleanup(@unlockRefresh);
        end
        message('正在读取项目目录…',false)
        projectTrace('open header',0)
        assert(merge || isempty(paths),'请在空工作台中打开项目。')
        srcFile=canonical(srcFile);
        assert(isfile(srcFile) && ismember('project',who('-file',char(srcFile))),'请选择工作台项目 MAT 文件。')
        loaded=load(srcFile,'project');prj=loaded.project;
        projectTrace('header loaded',0)
        checkpoint()
        assert(isstruct(prj) && isscalar(prj) && isscalar(prj.Version) && ismember(prj.Version,[1 2]),'项目格式不支持。')
        total=numel(prj.Paths);
        for fld={'Names','Items','Refs','Prefs','Notes','Known','Marked'}
            assert(numel(prj.(fld{1}))==total,'项目数据集数量不一致。')
        end
        assert(total>0 && prj.Active>=0 && prj.Active<=total && prj.Selected>=1 && prj.Selected<=total && ...
            (prj.Active==0 || ~isempty(prj.Items{prj.Active})),'项目索引无效。')
        assert(numel(unique(lower(prj.Paths)))==total && iscell(prj.Items),'项目目录重复或格式错误。')
        if prj.Version==2
            for ix=1:total
                assert(isempty(prj.Items{ix}) || isequal(prj.Items{ix},sprintf('dataset_%06d',ix)),'项目分组索引错误。')
            end
        end
        [~,projectName]=fileparts(srcFile);
        if merge
            remember()
            before=numel(paths);
            for ix=1:total
                if mod(ix,100)==0,checkpoint();end
                if isempty(prj.Items{ix}),continue;end
                virtual=srcFile+"#"+ix+".mat";
                if any(strcmpi(paths,virtual)),continue;end
                id=register(virtual,true);
                if prj.Version==2
                    archives{id}=struct('id',prj.ArchiveID,'file',srcFile,'key',prj.Items{ix},'prefix',projectName+" / ");
                    names(id)=projectName+" / "+prj.Names(ix);states(id)="项目待加载";
                else
                    rec=prj.Items{ix};rec.LibraryPath=virtual;
                    rec.Name=char(projectName+" / "+string(rec.Name));
                    names(id)=string(rec.Name)+"    / 项目";cache{id}=rec;states(id)="项目缓存";
                end
                notes(id)=prj.Notes(ix);noteKnown(id)=prj.Known(ix);
            end
            refreshLibrary()
            message(sprintf('新增 %d 组项目数据，选择需要的组加入比较。未读取的目录已跳过。',numel(paths)-before),false)
            return
        end
        liveBox.Value=0;autoFit.Value=0;
        for ix=1:total
            if mod(ix,100)==0,checkpoint();end
            id=register(prj.Paths(ix),true);
            names(id)=prj.Names(ix);
            if prj.Version==2 && ~isempty(prj.Items{ix})
                archives{id}=struct('id',prj.ArchiveID,'file',srcFile,'key',prj.Items{ix},'prefix',"");
                states(id)="项目待加载";
            elseif prj.Version==1
                cache{id}=prj.Items{ix};refs{id}=prj.Refs{ix};
                if ~isempty(cache{id}),states(id)="项目缓存";end
            end
        end
        sessionPrefs=prj.Prefs;notes=prj.Notes;noteKnown=prj.Known;marked=prj.Marked;
        selected=prj.Selected;ordering.Value=prj.Order;labelMode=prj.LabelMode;
        set(labelMenus,'Checked','off');labelMenus(labelMode).Checked='on';
        options=prj.Options;sharedFields=prj.Shared;deriveExpr=prj.Derived;
        deriveIds=prj.DerivedIDs;omitReview=prj.OmitReview;
        for ix=1:numel(scanLayers),scanLayers(ix).Value=prj.Layers(ix);end
        errorBox.Value=prj.Errors;resBox.Value=prj.Residual;histMode.Value=prj.Histogram;
        if isfield(prj,'Arrangement')
            cfg=prj.Arrangement;
            arrRule.Value=cfg{1};arrCount.String=cfg{2};arrRare.Value=cfg{4};arrConfigured=cfg{5};
            laterFrame.String=cellstr(compose("F%d",(3:cfg{3}+2)'));laterFrame.Value=cfg{3};
        end
        fig.Name=char("Atom Counter  |  "+projectName);
        if isfield(prj,'HeatScale'),heatMode(prj.HeatScale);end
        savedActive=prj.Active;
        if ~listOnly && savedActive>0,restoreProjectView();end
        selected=prj.Selected;refreshLibrary()
        projectTrace('list ready',total)
        message(sprintf('项目已打开，共 %d 组。点击目录查看，或从项目菜单恢复上次视图。',total),false)
    end
    function saveSession()
        remember()
        prefs=sessionPrefs;
        for ix=1:numel(cache)
            if ~isempty(cache{ix})
                prefs{ix}=rmfield(cache{ix},intersect(fieldnames(cache{ix}),{'R','Fit','Original'}));
            end
        end
        lastIdx=activeIdx;if lastIdx==0 && ~isempty(paths),lastIdx=selected;end
        sortId=ordering.Value;
        tmp=[tempname(fileparts(sessionFile)) '.mat'];
        save(tmp,'paths','notes','noteKnown','labelMode','prefs','marked','lastIdx','sortId','options')
        movefile(tmp,sessionFile,'f');
        message('已保存工作区目录与设置。完整数据及拟合请用“项目 → 保存项目”。',false)
    end
    function restoreSession()
        if ~isfile(sessionFile),return;end
        saved=load(sessionFile);
        assert(all(isfield(saved,{'paths','prefs','notes','marked','options','sortId','lastIdx'})),...
            '工作区文件缺少必要字段。')
        countPaths=numel(saved.paths);
        assert(isstring(saved.paths) && iscell(saved.prefs) && numel(saved.prefs)==countPaths && ...
            numel(saved.notes)==countPaths && numel(saved.marked)==countPaths && ...
            (~isfield(saved,'noteKnown') || numel(saved.noteKnown)==countPaths) && ...
            isscalar(saved.sortId) && ismember(saved.sortId,1:4) && isscalar(saved.lastIdx) && ...
            ismember(saved.lastIdx,0:countPaths),'工作区索引损坏。')
        options=saved.options;ordering.Value=saved.sortId;
        if isfield(saved,'labelMode'),labelMode=saved.labelMode;set(labelMenus,'Checked','off');labelMenus(labelMode).Checked='on';end
        for ix=1:numel(saved.paths)
            id=register(saved.paths(ix),true);
            if (isfield(saved,'noteKnown') && saved.noteKnown(ix)) || strlength(saved.notes(ix))>0
                notes(id)=saved.notes(ix);noteKnown(id)=true;
            end
            marked(id)=saved.marked(ix);
            if isempty(cache{id}),sessionPrefs{id}=saved.prefs{ix};end
        end
        if activeIdx==0
            liveBox.Value=0;autoFit.Value=0;
            if saved.lastIdx>0 && saved.lastIdx<=numel(saved.paths)
                selected=find(strcmpi(paths,saved.paths(saved.lastIdx)),1);
            end
        end
        refreshLibrary()
        message('已恢复目录列表。单击目录或使用“项目 → 读取选中目录”手动读取。',false)
    end
    function closeWorkspace()
        if closing || ~isgraphics(fig),return;end
        closing=true;exportStop=true;
        fig.Visible='off';
        % A nested close must let the active callback unwind before deletion.
        if ~busy,finishClose();end
    end
    function finishClose()
        if ~isgraphics(fig) || strcmp(fig.BeingDeleted,'on'),return;end
        stopPolling()
        if autoRestore
            try,saveSession();catch err,warning('%s',err.message);end
        end
        delete(fig)
    end
    function item=applyPrefs(item,pr)
        if isempty(pr),return;end
        for field={'Metric','Mode','Palette','Model','PeakCount','Duration','Label'}
            if isfield(pr,field{1}),item.(field{1})=pr.(field{1});end
        end
        if isfield(pr,'TargetIDs'),item.TargetIDs=pr.TargetIDs;end
        item.Site=min(pr.Site,numel(item.R.ID)+1);
        item.Group=min(pr.Group,numel(item.R.Groups));
        if isfield(pr,'Filter'),item=filterItem(item,pr.Filter);end
    end
    function ids=currentSites()
        ids=picked;
        if site.Value==1,ids=[];elseif isempty(ids) || ids(1)~=site.Value-1,ids=site.Value-1;end
    end
    function siteChanged()
        pickSite(site.Value-1,'single')
    end
    function chooseSites()
        requireData()
        ids=currentSites();
        [ids,ok]=listdlg('PromptString','选择原子 ID，Ctrl 或 Shift 多选','ListString',site.String(2:end),...
            'SelectionMode','multiple','InitialValue',ids,'ListSize',[230 360]);
        if ok,view=1;pickSite(ids,'single');end
    end
    function pickSite(ix,mode)
        requireData()
        ids=currentSites();
        if isempty(ix) || isequal(ix,0)
            picked=[];anchor=[];
        else
            assert(all(ismember(ix,1:numel(A.R.ID))),'无效的点位序号')
            switch mode
                case 'toggle'
                    if ismember(ix,ids),picked=ids(ids~=ix);else,picked=[ix ids];end
                    anchor=ix;
                case 'range'
                    if isempty(anchor),anchor=ix;end
                    picked=unique([ix min(anchor,ix):max(anchor,ix)],'stable');
                otherwise
                    picked=unique(ix(:).','stable');anchor=picked(1);
            end
        end
        if isempty(picked),site.Value=1;else,site.Value=picked(1)+1;end
        redraw()
    end
    function clickMap(ev)
        mods=fig.CurrentModifier;ctrl=any(strcmp(mods,'control'));
        if strcmp(fig.SelectionType,'alt') && ~ctrl,return;end
        point=ev.IntersectionPoint;
        [~,ix]=min(abs(mapRows(A.R.ID)-point(2)));
        mode='single';
        if view==1
            [~,nearest]=min(abs(double(A.R.X)-point(1)));group.Value=nearest;
            if strcmp(fig.SelectionType,'open'),ix=0;
            elseif ctrl,mode='toggle';
            elseif any(strcmp(mods,'shift')),mode='range';end
        end
        pickSite(ix,mode)
    end
    function focusResult(indices)
        if isempty(indices) || view~=1 || indices(1,1)>numel(resultCols),return;end
        col=resultCols(indices(1,1));
        if col>numel(A.R.ID),pickSite(0,'single');return;end
        ids=currentSites();
        pickSite([col ids(ids~=col)],'single')
    end
    function exportPlot()
        plotAction('save')
    end
    function plotAction(action)
        requireData()
        if view==6
            assert(~isempty(distHandle),'请先完成拟合。')
            candidates=distHandle.Axes;labels={'逐点参数','ROI 空间分布','参数直方图','各组趋势'};
        elseif view==8
            candidates=[ax1 ax2 axRes];labels={'重排列成功率','逐点留存热图','条件留存与端到端成功率'};
        elseif view<=2
            candidates=[ax1 ax2 axRes];labels={'曲线','热图','残差'};
        else
            candidates=ax1;labels={'当前图'};
        end
        keep=arrayfun(@(h)strcmp(h.Visible,'on') && ~isempty(h.Children),candidates);
        candidates=candidates(keep);labels=labels(keep);
        assert(~isempty(candidates),'当前页面没有可导出的图。')
        idx=1;
        if numel(candidates)>1
            [idx,ok]=listdlg('PromptString','选择图表','SelectionMode','single','ListString',labels,'ListSize',[200 100]);
            if ~ok,return;end
        end
        atom_plot_tools(action,candidates(idx))
    end
    function saveTemplate(path)
        if nargin==0
            [f,d]=uiputfile('*.mat','保存分析模板','analysis_template.mat');
            if isequal(f,0),return;end
            path=fullfile(d,f);
        end
        template=struct('Version',1,'Model',models{model.Value},'PeakCount',peakCount.String,...
            'Duration',duration.String,'Metric',metric.Value,'Label',xlab.String,'Palette',palette.Value,...
            'Layers',[scanLayers.Value],'Errors',errorBox.Value,'Residual',resBox.Value,...
            'Histogram',histMode.Value,'Options',options,'Shared',sharedFields,...
            'Derived',deriveExpr,'DerivedIDs',deriveIds,'OmitReview',omitReview);
        save(path,'template')
        message('分析模板已保存，不含实验数据。',false)
    end
    function loadTemplate(path)
        if nargin==0
            [f,d]=uigetfile('*.mat','应用分析模板');if isequal(f,0),return;end
            path=fullfile(d,f);
        end
        saved=load(path,'template');
        assert(isfield(saved,'template') && isstruct(saved.template) && isscalar(saved.template),'请选择分析模板文件。')
        t=saved.template;
        assert(all(isfield(t,{'Version','Model','PeakCount','Duration','Metric','Label','Palette','Layers','Errors','Residual','Histogram','Options'})) && t.Version==1,'模板版本不支持。')
        id=find(strcmp(models,t.Model),1);
        assert(~isempty(id) && ismember(t.Metric,1:numel(metric.String)) && ismember(t.Palette,1:numel(palette.String)) && ...
            ismember(t.Histogram,1:3) && numel(t.Layers)==5 && all(ismember([t.Layers(:);t.Errors;t.Residual],[0 1])) && ...
            all(isfield(t.Options,{'limits','weighted','range','seed','quality'})),'模板设置无效。')
        sharedFields=struct();deriveExpr='';deriveIds=[];omitReview=false;
        if isfield(t,'Shared'),sharedFields=t.Shared;deriveExpr=t.Derived;deriveIds=t.DerivedIDs;omitReview=t.OmitReview;end
        options=t.Options;metric.Value=t.Metric;palette.Value=t.Palette;model.Value=id;
        xlab.String=t.Label;duration.String=t.Duration;peakCount.String=t.PeakCount;
        histMode.Value=t.Histogram;errorBox.Value=t.Errors;resBox.Value=t.Residual;
        for ii=1:5,scanLayers(ii).Value=t.Layers(ii);end
        view=1+2*ismember(id,histModels);
        redraw()
        if autoFit.Value,autoChanged();return;end
        message('模板已应用，保留原有拟合。请点击拟合当前数据或拟合所选，使用新设置重算。',false)
    end
    function scanAction()
        action=actions.Value;actions.Value=1;
        switch action
            case 2,chooseSites()
            case {3,4}
                n=0;if action==4,n=manualCount();end
                y=measure(A.R,metric.Value);
                v=traceData(y,site.Value);
                pts=atom_fit_picker(A.R.X,v,n,xlab.String);
                if isempty(pts),return;end
                if action==3,setRange(pts);else,setPeaks(pts(:,1),pts(:,2));end
            case 5,setRange([])
            case 6
                n=manualCount();lk=limitKey(model.Value);
                if isfield(options.limits,lk)
                    lim=options.limits.(lk);
                    for ii=1:n
                        for base={'Center','FWHM'}
                            name=base{1};if n>1,name=[name num2str(ii)];end
                            if isfield(lim,name),lim.(name)(1)=NaN;end
                        end
                    end
                    options.limits.(lk)=lim;
                end
                message('已清除本模型的中心和峰宽初值，保留上下限。',false)
                if autoFit.Value,autoChanged();end
            case 7,saveTemplate()
            case 8,loadTemplate()
            case 9,sharedDialog()
            case 10,derivedDialog()
        end
    end
    function n=manualCount()
        idx=model.Value;
        if ismember(idx,[1 2]),n=1;
        elseif ismember(idx,twoPeaks),n=2;
        elseif ismember(idx,variablePeaks),n=readPeakCount();
        else,error('鼠标设置峰初值适用于高斯及洛伦兹单峰、双峰和多峰模型。');end
    end
    function setRange(lim)
        if ~isempty(lim)
            validateattributes(lim,{'numeric'},{'real','finite','vector','numel',2});
            lim=sort(lim(:).');
            assert(diff(lim)>0 && any(A.R.X>=lim(1) & A.R.X<=lim(2)),'所选范围内没有扫描值。')
        end
        options.range=lim;redraw()
        if autoFit.Value,autoChanged();return;end
        if isempty(lim),message('已恢复全部扫描范围，请重新拟合。',false);
        else,message(sprintf('拟合区间 [%.8g, %.8g]，请重新拟合。',lim),false);end
    end
    function setPeaks(c,w)
        n=manualCount();
        validateattributes(c,{'numeric'},{'real','finite','vector','numel',n})
        validateattributes(w,{'numeric'},{'real','finite','positive','vector','numel',n})
        [c,ord]=sort(c);w=w(ord);
        assert(all(diff(c)>0),'峰中心不能重复。')
        lk=limitKey(model.Value);lim=struct();
        if isfield(options.limits,lk),lim=options.limits.(lk);end
        for ii=1:n
            for base={'Center','FWHM'}
                name=base{1};v=c(ii);if strcmp(name,'FWHM'),v=w(ii);end
                if n>1,name=[name num2str(ii)];end
                t=nan(1,3);if isfield(lim,name),t=lim.(name);end
                assert(~(v<t(2) || v>t(3)),'初值超出已设约束，请检查拟合设置。')
                t(1)=v;lim.(name)=t;
            end
        end
        options.limits.(lk)=lim;
        if autoFit.Value,autoChanged();return;end
        message('峰初值已更新，可在拟合设置中查看。请重新拟合。',false)
    end
    function sharedDialog()
        fields=shareNames();key=models{model.Value};
        choices=[{'独立拟合（取消共享）'} fields];initial=1;
        if isfield(sharedFields,key) && ~isempty(sharedFields.(key))
            initial=find(ismember(fields,sharedFields.(key)))+1;
        end
        [sel,ok]=listdlg('ListString',choices,'ListSize',[300 210],'InitialValue',initial,...
            'PromptString','同一实验跨点位共享，Ctrl 多选。平均曲线独立拟合。');
        if ok,configureShared(fields(sel(sel>1)-1));end
    end
    function fields=shareNames()
        idx=model.Value;
        assert(idx<=8,'联合拟合适用于单峰、振荡、拉曼和指数模型。')
        fields={'Offset','Amplitude','Center','FWHM'};
        if idx>=6,fields={'Offset','Amplitude','Tau'};
        elseif idx==5,fields{4}='RabiFrequency';
        elseif idx>=3,fields={'Offset','Amplitude','Frequency','Tau','Phase'};end
    end
    function configureShared(names)
        assert(all(ismember(names,shareNames())),'共享参数不适用于当前模型。')
        sharedFields.(models{model.Value})=names;
        if autoFit.Value,autoChanged();return;end
        if isempty(names),message('已恢复独立拟合，请重新拟合。',false);
        else,message(['共享 ' strjoin(names,', ') '，请重新拟合。'],false);end
    end
    function D=detectionView()
        requireData()
        D=atom_detection_view(capture());
    end
    function derivedDialog()
        v=inputdlg({'公式，如 100*(Center-mean(Center))/mean(Center)，留空取消',...
            '参与比较和统计的点位 ID，留空全部','剔除复核结果，1 开 / 0 关'},...
            '派生参数与筛选',1,{deriveExpr,num2str(deriveIds),num2str(omitReview)});
        if isempty(v),return;end
        configureDerived(strtrim(v{1}),numberList(v{2}),str2double(v{3}))
    end
    function configureDerived(expr,ids,omit)
        assert(ismember(omit,[0 1]) && all(isfinite(ids) & ids==fix(ids)),'请检查点位和复核设置。')
        if ~isempty(expr)
            requireData();assert(~isempty(A.Fit),'请先拟合当前数据。')
            atom_derived(A.Fit.Sites,expr);
        end
        deriveExpr=expr;deriveIds=ids;omitReview=logical(omit);
        if ~isempty(expr),lastKey='Derived';unit.String='';end
        if view~=6,view=5;end
        redraw()
    end
    function sets=comparisonCopies(sets)
        for index=1:numel(sets)
            data=sets{index};
            if isempty(data.Fit) || data.FitMetric~=metric.Value,continue;end
            q=data.Fit.Sites;excluded=false(height(q),1);
            if ~isempty(deriveIds),excluded=~ismember(data.R.ID(:),deriveIds);end
            if omitReview && ismember('Quality',q.Properties.VariableNames),excluded=excluded | q.Quality=="复核";end
            q.Status(excluded)="已排除";
            if ~isempty(deriveExpr)
                try
                    q.Derived=atom_derived(q,deriveExpr);
                catch
                    q.Derived=nan(height(q),1);
                end
            end
            sets{index}.Fit.Sites=q;
        end
    end
    function configureFit(opt)
        options=opt;
        if autoFit.Value,autoChanged();end
    end
    function count=readPeakCount()
        count=str2double(peakCount.String);
        validateattributes(count,{'double'},{'real','scalar','finite','integer','>=',2,'<=',1000})
    end
    function k=limitKey(idx)
        k=models{idx};
        if ismember(idx,variablePeaks),k=[k '_' num2str(readPeakCount())];end
    end
    function editOptions()
        idx=model.Value;
        if ismember(idx,histModels),error('直方图模型不使用扫描拟合设置。');end
        params={'Offset','Amplitude','Center','FWHM'};
        grouped=ismember(idx,[variablePeaks twoPeaks poisScans]);
        if grouped
            count=2;
            if ismember(idx,variablePeaks),count=readPeakCount();end
            if ismember(idx,poisScans),params={'Offset','Amplitude','Mu'};count=idx-15;end
        elseif idx>=6,params={'Offset','Amplitude','Tau'};
        elseif idx==5,params{4}='RabiFrequency';
        elseif idx>=3,params={'Offset','Amplitude','Frequency','Tau','Phase'};end
        key=limitKey(idx);
        defs={num2str(options.quality),num2str([options.weighted options.seed]),num2str(options.range)};
        labels={'最低 R²、最大相对标准误、最少扫描值 (0 自动)','概率加权、平均曲线初值 (0 关 1 开)','拟合横轴下限 上限 (空为全部)'};
        for ix=1:numel(params)
            labels{end+1}=[params{ix} ' 初值 下限 上限 (NaN 自动，上下限相同为固定)'];
            defs{end+1}='';
            if grouped && ix>1
                labels{end}=[params{ix} ' 按峰序输入 ' num2str(count) ' 组 [初值 下限 上限]，空格隔开，NaN 自动'];
                vals=nan(3,count);
                for jj=1:count
                    field=[params{ix} num2str(jj)];
                    if isfield(options.limits,key) && isfield(options.limits.(key),field)
                        vals(:,jj)=options.limits.(key).(field)(:);
                    end
                end
                if any(isfinite(vals(:))),defs{end}=num2str(vals(:).');end
            elseif isfield(options.limits,key) && isfield(options.limits.(key),params{ix})
                defs{end}=num2str(options.limits.(key).(params{ix}));
            end
        end
        val=inputdlg(labels,['拟合设置  ' key],1,defs);if isempty(val),return;end
        q=numberList(val{1});sw=numberList(val{2});rng2=numberList(val{3});
        assert(numel(q)==3 && q(2)>0 && q(3)>=0 && numel(sw)==2 && all(ismember(sw,[0 1])) && ...
            (isempty(rng2) || (numel(rng2)==2 && diff(rng2)>0)),'请检查质量、加权和范围设置。')
        limits=struct();
        for ix=1:numel(params)
            if isempty(strtrim(val{ix+3})),continue;end
            v=numberList(val{ix+3},true);
            if grouped && ix>1
                assert(numel(v)==3*count,'每峰需要三个值，用 NaN 表示自动。')
                for jj=1:count
                    limits.([params{ix} num2str(jj)])=v(3*jj-2:3*jj);
                end
                continue
            end
            assert(numel(v)==3,'请填入三个值，用 NaN 表示自动。')
            limits.(params{ix})=v;
        end
        options=struct('quality',q,'weighted',logical(sw(1)),'seed',logical(sw(2)),'limits',options.limits,'range',rng2);
        options.limits.(key)=limits;
        if autoFit.Value,autoChanged();return;end
        message('设置已保存，请重新拟合。',false)
    end
    function siteScopeDialog()
        requireData()
        r=A.R;if isfield(A,'Original'),r=A.Original;end
        labels=cellstr(compose("ID %d",r.ID(:)));
        if size(r.ROI,1)==numel(r.ID) && size(r.ROI,2)==2
            labels=cellstr(compose("ID %d     ROI (%g, %g)",[r.ID(:) r.ROI]));
        end
        init=find(ismember(r.ID,A.R.ID));
        selectedSites=currentSites();
        if ~isempty(selectedSites) && numel(init)==numel(r.ID),init=find(ismember(r.ID,A.R.ID(selectedSites)));end
        [ix,ok]=listdlg('Name','分析点位','PromptString',{'Ctrl 或 Shift 多选，选全部恢复。','平均、拟合和导出仅使用所选点位。'},...
            'ListString',labels,'InitialValue',init,'ListSize',[310 360],'OKString','应用','CancelString','取消');
        if ~ok || isempty(ix),return;end
        ids=r.ID(ix);if numel(ix)==numel(r.ID),ids=[];end
        scope='current';
        if any(marked) && ~isequal(find(marked),activeIdx)
            answer=questdlg('将分析点位应用到哪些实验？','分析点位','当前实验','勾选实验','取消','当前实验');
            if strcmp(answer,'勾选实验'),scope='selected';elseif ~strcmp(answer,'当前实验'),return;end
        end
        analysisSites(ids,scope)
    end
    function analysisSites(ids,scope)
        requireData()
        if nargin<2,scope='current';end
        assert(ismember(string(scope),["current","selected"]),'请选择 current 或 selected。')
        assert(isnumeric(ids) && isreal(ids) && (isempty(ids) || isvector(ids)) && all(isfinite(ids) & ids==fix(ids)),'请输入原始点位 ID。')
        assert(isempty(background),'请等待当前拟合结束或取消拟合。')
        idx=activeIdx;
        if strcmp(scope,'selected'),idx=compareOrder();assert(~isempty(idx),'请先勾选实验。');end
        remember();pending=cell(1,numel(idx));
        for j=1:numel(idx)
            it=fetch(idx(j));r=it.R;if isfield(it,'Original'),r=it.Original;end
            missing=setdiff(ids,r.ID);
            assert(isempty(missing),'实验 %s 缺少 ID %s，未修改点位。',it.Name,num2str(missing(:).'))
            keep=r.ID(ismember(r.ID,ids));
            if isempty(ids),keep=r.ID;end
            if ~isequal(keep(:),it.R.ID(:))
                v={'','',''};if isfield(it,'Filter'),v=it.Filter;end
                v{4}='';if numel(keep)<numel(r.ID),v{4}=num2str(keep(:).');end
                it=filterItem(it,v);
            end
            pending{j}=it;
        end
        cache(idx)=pending;
        if ismember(activeIdx,idx),displayItem(cache{activeIdx},activeIdx,false);else,redraw();end
        syncLiveWindows(idx)
    end
    function countDialog()
        requireData()
        if A.R.Cycle<2,error('需要至少两帧才能分析留存。');end
        base=min(2,A.R.Cycle-1);target=base+1;mode=2;scope=1;fixed='1';
        if isfield(A.R,'AtomGate')
            cfg=A.R.AtomGate;base=cfg.Base;target=cfg.Target;
            scope=1+strcmp(cfg.Scope,'sites');
            if isnumeric(cfg.Count),mode=1;fixed=num2str(cfg.Count);
            elseif strcmp(cfg.Count,'filled'),mode=4;end
        end
        [mode,ok]=listdlg('Name','原子数筛选','PromptString','按基准帧原子总数保留整个 shot',...
            'ListString',{'等于固定数量','等于每组的 VarList 值','关闭原子数筛选','填满全部分析点位（允许其他位置有原子）'},'SelectionMode','single','InitialValue',mode,'ListSize',[330 110]);
        if ~ok,return;end
        if mode==3,atomCount([]);if view==7,changeView(1);end;return;end
        prompts={'基准帧（例如 2）','扫描与拟合使用的后续帧（例如 3）'};
        defs={num2str(base),num2str(target)};
        if mode==1,prompts{3}='原子总数（非负整数）';defs{3}=fixed;end
        v=inputdlg(prompts,'逐帧留存会同时计算所有后续帧',1,defs);
        if isempty(v),return;end
        if mode==4
            atomCount('filled',str2double(v{1}),str2double(v{2}),'sites')
            changeView(7);return
        end
        value='varlist';if mode==1,value=str2double(v{3});end
        [scope,ok]=listdlg('PromptString','统计基准帧总数的范围','ListString',{'全阵列','分析点位'},...
            'SelectionMode','single','InitialValue',scope,'ListSize',[240 70]);
        if ~ok,return;end
        ranges={'all','sites'};
        atomCount(value,str2double(v{1}),str2double(v{2}),ranges{scope})
        changeView(7)
    end
    function atomCount(value,base,target,scope)
        requireData()
        if nargin<2,base=min(2,A.R.Cycle-1);end
        if nargin<3,target=base+1;end
        if nargin<4,scope='all';end
        if strcmpi(string(value),"filled"),scope='sites';end
        v={'','','','',[]};
        if isfield(A,'Filter'),v(1:numel(A.Filter))=A.Filter;end
        v{5}=[];
        if ~isempty(value)
            v{5}=struct('Base',base,'Target',target,'Count',value,'Scope',scope);
        end
        assert(isempty(background),'请等待拟合完成或取消拟合。')
        item=filterItem(capture(),v);
        if ~isempty(value)
            item.Metric=1;
            if ismember(item.Model,histModels),item.Model=1;end
            if view==3,view=1;end
        end
        cache{activeIdx}=item;displayItem(item,activeIdx,false);syncLiveWindows(activeIdx)
    end
    function filterDialog()
        requireData()
        defs={'','',''};if isfield(A,'Filter'),defs=A.Filter(1:3);end
        v=inputdlg({'排除变量值 (空格分隔)','排除点位 ID (从 0 开始)','每组排除的 shot 编号 (从 1 开始)'},'筛选数据 · 留空恢复',1,defs);
        if ~isempty(v),applyFilter(v);end
    end
    function applyFilter(v)
        if numel(v)==3 && isfield(A,'Filter') && numel(A.Filter)>=4,v(4:numel(A.Filter))=A.Filter(4:end);end
        item=filterItem(capture(),v);
        cache{activeIdx}=item;displayItem(item,activeIdx,false)
    end
    function d=distribution()
        changeView(6);
        d=distHandle;
    end
    function renderDistribution()
        if ~isempty(distOverride)
            batch=distOverride;distOverride={};
            for jj=1:numel(batch)
                if ~isfield(batch{jj},'LibraryPath'),batch{jj}.LibraryPath=batch{jj}.R.Root;end
            end
        elseif any(marked)
            batch=chosen();
        else
            batch={capture()};
        end
        ready=cellfun(@(it)~isempty(it.Fit) && it.FitMetric==metric.Value,batch);
        nameLab.String=sprintf('参数分布   /   %d 组',nnz(ready));
        if ~any(ready)
            note(ax1,'请先点击“拟合所选”，完成后会在这里显示参数分布。')
            return
        end
        groupSet=comparisonCopies(batch(ready));
        for jj=1:numel(groupSet)
            groupSet{jj}.Note=noteFor(groupSet{jj});groupSet{jj}.Name=displayName(groupSet{jj});
        end
        details.String=sprintf('%s    ·    当前指标已拟合 %d / %d 组',metricName(groupSet{1}.R,metric.Value),nnz(ready),numel(batch));
        distState.key=lastKey;
        if isfield(distState,'selectedPath')
            ix=find(cellfun(@(it)strcmpi(it.LibraryPath,distState.selectedPath),groupSet),1);
            if ~isempty(ix),distState.group=ix;end
        end
        if isfield(distState,'referencePath')
            ix=find(cellfun(@(it)strcmpi(it.LibraryPath,distState.referencePath),groupSet),1);
            if ~isempty(ix),distState.reference=ix;end
        end
        try
            distHandle=atom_distribution(groupSet,metric.Value,distPanel,distState,@updateSummary);
        catch err
            distPanel.Visible='off';note(ax1,err.message);return
        end
        hint.String='参数列表包含当前指标的各组拟合结果。缺少该参数的组在趋势图中留空。';
        function updateSummary(data,settings)
            currentTable=data;
            distState=settings;
            distState.selectedPath=groupSet{settings.group}.LibraryPath;
            distState.referencePath=groupSet{settings.reference}.LibraryPath;
            if ~strcmp(lastKey,settings.key),unit.String='';end
            lastKey=settings.key;
        end
    end
    function guard(cb)
        if closing || busy,return;end
        busy=true; release=onCleanup(@unlockRefresh); fig.Pointer='watch'; drawnow nocallbacks
        try
            cb();
        catch err
            if ~closing && isgraphics(fig)
                message(err.message,true)
                errordlg(err.message,'原子数据分析','modal');
            end
        end
        if ~closing && isgraphics(fig),fig.Pointer='arrow';end
    end
    function message(txt,bad)
        if closing || ~isgraphics(fig),return;end
        status.String=char(txt); status.TooltipString=char(txt);
        if bad,status.ForegroundColor=[.74 .19 .1];else,status.ForegroundColor=muted;end
        drawnow nocallbacks
    end
    function layout()
        pos=fig.Position; w=max(pos(3),1110); h=max(pos(4),640);
        if w~=pos(3) || h~=pos(4),fig.Position=[pos(1:2) w h];end
        head.Position=[1 h-55 w 56]; banner.Position=[16 10 168 32];
        sub.Position=[188 14 166 23];
        btns=[openBtn loadBtn saveBtn multiBtn scanCsv csvBtn workspaceBtn styleBtn imageBtn focusBtn];
        bw=min(103,floor((w-270)/numel(btns)));
        startX=w-14-numel(btns)*bw-(numel(btns)-1)*5-3*11;
        sub.Visible=onoff(startX>=354);
        for i=1:numel(btns)
            gap=11*sum(i>[3 4 6]);
            btns(i).Position=[startX+(i-1)*(bw+5)+gap 11 bw 33];
        end
        library.Visible=onoff(~focused);
        side.Visible=onoff(~focused && showSettings);
        if focused,focusBtn.String='恢复布局';else,focusBtn.String='专注图表';end
        status.Position=[14 1 w-26 23];
        ph=h-94; pw=w-494;
        library.Position=[12 28 208 ph];
        libTitle.Position=[10 ph-37 105 26];liveBox.Position=[112 ph-34 92 25];
        addOne.Position=[8 ph-69 98 29];scanRoot.Position=[110 ph-69 90 29];
        searchLab.Position=[9 ph-103 34 24];search.Position=[43 ph-102 74 26];ordering.Position=[120 ph-104 80 28];
        selectVisible.Position=[8 ph-136 109 28];annotate.Position=[120 ph-136 80 28];
        datasets.Position=[8 227 192 ph-370];
        libDetail.Position=[10 184 188 39];noteText.Position=[8 118 192 62];
        toggleBtn.Position=[8 84 95 29];resetBtn.Position=[107 84 93 29];
        compareBtn.Position=[8 48 192 31];dropBtn.Position=[8 10 192 29];
        side.Position=[232 28 238 ph];
        if focused,pw=w-24;elseif ~showSettings,pw=w-244;end
        page.Position=[w-pw-12 28 pw ph];
        step=min(34,(ph-12)/19);
        function place(obj,row,col,width)
            ht=min(28,step-2);
            obj.Position=round([col ph-6-row*step width ht]);
        end
        place(leftTitle,1,13,210);place(source,2,12,214)
        place(cycleLab,3,12,35);place(cycle,3,49,54)
        place(pairLab,3,115,38);place(pair,3,152,74)
        place(reloadBtn,4,12,103);place(countBtn,4,122,104);place(dispTitle,5,13,105);place(scopeBtn,5,122,104)
        place(metric,6,12,214);place(site,7,12,214);place(group,8,12,214);histMode.Position=group.Position;
        arrLabel.Position=[16 ph-131 83 24];arrRule.Position=[103 ph-133 min(240,pw-390) 29];
        xRule=arrRule.Position(1)+arrRule.Position(3)+6;
        arrCount.Position=[xRule ph-131 48 26];laterFrame.Position=[xRule+54 ph-133 110 29];
        arrRare.Position=[xRule+173 ph-130 110 25];
        place(xlab,9,12,132);place(palette,9,148,78);xlab.FontSize=9;palette.FontSize=9;
        place(fitTitle,10,13,210);place(model,11,12,214)
        formula.Position=round([12 ph-6-12.5*step 214 1.46*step]);
        place(tLab,13.5,12,54);place(duration,13.5,66,52);peakCount.Position=duration.Position;place(fitBtn,13.5,122,104)
        place(batchTitle,14.5,13,84);place(autoFit,14.5,99,129)
        place(batchFit,15.5,12,103);place(batchSummary,15.5,122,104)
        place(batchOptions,16.5,12,103);place(batchFilter,16.5,122,104)
        batchInfo.Position=[12 max(4,ph-6-19*step) 214 2.3*step];
        nameLab.Position=[17 ph-37 pw-30 29];details.Position=[18 ph-60 pw-28 22];
        distPanel.Position=[6 26 pw-12 ph-125];
        tw=(pw-32)/numel(tabs);
        for i=1:numel(tabs),tabs(i).Position=[16+tw*(i-1) ph-94 tw-4 29];end
        stepLayer=min(102,(pw-32-111-111)/5);
        xCursor=18+stepLayer*5;
        errorBox.Position=[xCursor ph-123 61 25];resBox.Position=[xCursor+62 ph-123 52 25];
        actions.Position=[pw-124 ph-125 108 27];
        for jj=1:5,scanLayers(jj).Position=[18+(jj-1)*stepLayer ph-123 stepLayer-3 25];end
        hint.Position=[16 3 pw-28 22];
        emptyLab.Position=[10 ph/2-105 pw-20 180];
        paramSelect.Position=[16 ph-133 194 29];unitLab.Position=[215 ph-134 33 27];
        unit.Position=[252 ph-131 65 26];paramFit.Position=[328 ph-132 91 28];
        paramInfo.Position=[430 ph-133 max(20,pw-446) 24];
        ht=ph-114-40*(view==5);
        if view==8
            half=floor(pw/2);hcell=floor((ph-170)/2);
            ax1.Position=[64 28+hcell+50 half-86 hcell-82];
            ax2.Position=[half+62 28+hcell+50 pw-half-84 hcell-82];
            axRes.Position=[64 77 half-86 hcell-85];
            gridTable.Position=[half+14 34 pw-half-30 hcell-17];
            for cellLabel=reshape(findobj(ax2,'Tag','arrCell'),1,[])
                info=cellLabel.UserData;cellHeight=ax2.Position(4)/info{3};
                cellLabel.String=info{1+(cellHeight<31)};
                cellLabel.Visible=onoff(cellHeight>=15);
            end
            if gridTable.Position(3)<360
                gridTable.FontSize=8;
                gridTable.ColumnWidth={36 57 45 51 51 51};
            end
        elseif view<=2
            if view==1 && ~isempty(ax2.Children)
                drawMap=onoff(~strcmp(axRes.Visible,'on') || ph>=635);
                set(ax2,'Visible',drawMap)
                set(findall(ax2,'Type','image'),'Visible',drawMap)
                set(findall(ax2,'Type','patch'),'Visible',drawMap)
                set(findall(ax2,'Tag','sitePointer'),'Visible',drawMap)
                cb=findobj(page,'Type','colorbar');
                if ~isempty(cb),set(cb,'Visible',ax2.Visible);end
            end
            extra=0;
            if view==1 && strcmp(fitDetails.Visible,'on')
                extra=69+19*min(3,size(fitDetails.Data,1)-1);
                if ph<635,extra=min(extra,86);end
                fitDetails.Position=[16 27 pw-32 extra-3];
            end
            ax1.Position=[76 80+extra pw-135 max(60,(ht-150)*.51-extra)];
            ax2.Position=[76 88+(ht-112)*.55 pw-158 max(80,(ht-150)*.46-12*(view==1))];
            if view==1 && strcmp(axRes.Visible,'on')
                bot=80+extra;usable=ph-bot-150;
                rh=max(46,round(usable*.19));
                axRes.Position=[76 bot pw-135 rh];
                low=bot+rh+17;
                if ph>=635
                    mh=round(usable*.26);
                    ax2.Position=[76 ph-148-mh pw-158 mh];
                    top=ph-148-mh-38;
                else
                    top=ph-150;
                end
                ax1.Position=[76 low pw-135 max(55,top-low)];
            end
        else
            gh=round(ht*.34);
            gridTable.Position=[16 30 pw-32 gh];
            ax1.Position=[78 gh+95 pw-122 max(110,ht-gh-126)];
        end
    end

    function r=result()
        r=A;if ~isempty(A),r=capture();end
    end
    function t=tableNow()
        t=currentTable;
    end
    function choose(mat)
        if mat
            [f,d]=uigetfile('*.mat','选择工作台快照');
            if isequal(f,0),return;end
            path=fullfile(d,f);
        else
            path=uigetdir(pwd,'选择实验目录或 images');
            if isequal(path,0),return;end
        end
        loadData(path)
    end
    function [txt,stamp]=experimentStatus(p)
        stamp="";txt="未知";
        if endsWith(lower(p),'.mat'),txt="快照";return;end
        try
            file=fullfile(p,'experiment.json');
            runs=fullfile(p,'runs');
            if isfolder(runs)
                dd=dir(runs);
                nums=str2double(string({dd.name}));
                [~,order]=sort(nums,'descend');
                for jj=order
                    if ~dd(jj).isdir || ~isfinite(nums(jj)),continue;end
                    candidate=fullfile(runs,dd(jj).name,'experiment.json');
                    if ~isfile(candidate),continue;end
                    meta=jsondecode(fileread(candidate));
                    if isfield(meta,'images_relative') && strcmpi(canonical(fullfile(fileparts(candidate),meta.images_relative)),canonical(fullfile(p,'images')))
                        file=candidate;break
                    end
                end
            end
            if ~isfile(file),return;end
            meta=jsondecode(fileread(file));
            stamp=file+"|"+string(meta.status);
            if isfield(meta,'started'),stamp=stamp+"|"+string(meta.started);end
            switch lower(string(meta.status))
                case "running",txt="运行中";
                case "complete",txt="已完成";
                case "aborted",txt="已中止";
                case {"error","failed"},txt="失败";
            end
        catch
            txt="未知";
        end
    end
    function sig=dataSignature(idx)
        p=paths(idx);
        sig=stamps(idx);
        for filename=["ROI.csv","Threshold.csv","experiment.json","group.json","occupancy.csv","roi_counts.csv","frames.csv"]
            files=[dir(fullfile(p,filename));dir(fullfile(p,'images','*',filename))];
            if ~isempty(files)
                sig=sig+"|"+filename+"|"+join(string({files.folder}).'+":"+string([files.bytes].')+":"+compose("%.12f",[files.datenum].'),"|");
                if filename=="ROI.csv" || filename=="Threshold.csv"
                    % Small calibration tables may be rewritten within one timestamp tick.
                    for k=1:numel(files)
                        sig=sig+"|"+string(fileread(fullfile(files(k).folder,files(k).name)));
                    end
                end
            end
        end
    end
    function liveTick()
        if closing || busy || ~isgraphics(fig),return;end
        if autoRunning(),return;end
        if isempty(paths) || (~liveBox.Value && all(states=="待读取" | states=="项目缓存")),return;end
        busy=true;release=onCleanup(@unlockRefresh);
        try
            refreshing=true;
            pollStatus()
            if ~liveBox.Value || isempty(paths),return;end
            remember()
            queue=find(marked & tracking);
            if pendingRead
                queue=[selected;queue(:)];
            elseif activeIdx>0 && tracking(activeIdx)
                queue=[activeIdx;queue(:)];
            end
            changed=[];failed=strings(0,1);
            for ix=unique(queue(:).','stable')
                if endsWith(lower(paths(ix)),'.mat'),continue;end
                try
                    checkpoint()
                    sig=dataSignature(ix);
                    if signatures(ix)==sig && ~isempty(cache{ix}),continue;end
                    old=cache{ix};
                    if isempty(old)
                        item=readOne(paths(ix));
                    else
                        evalc('item=readOne(paths(ix),old);');
                        if isfield(old,'Filter'),item=filterItem(item,old.Filter);end
                        item.Site=min(old.Site,numel(item.R.ID)+1);
                        item.Group=min(old.Group,numel(item.R.Groups));
                        if old.Group==numel(old.R.Groups),item.Group=numel(item.R.Groups);end
                        for field={'Metric','Mode','Param','Unit','Label','Model','Palette','PeakCount','Duration','DistState','TargetIDs'}
                            if isfield(old,field{1}),item.(field{1})=old.(field{1});end
                        end
                        if ~isempty(old.Fit) && isequal(old.R.ID,item.R.ID) && isequal(old.R.FramePair,item.R.FramePair) && old.R.Cycle==item.R.Cycle && isequaln(old.R.ROI,item.R.ROI)
                            item.Fit=old.Fit;item.FitMetric=old.FitMetric;
                            item.Stale=outdated(old) || ~isequaln(old.R.Groups,item.R.Groups);
                        end
                        if isfield(old,'AutoInput'),item.AutoInput=old.AutoInput;end
                    end
                    checkpoint()
                    signatures(ix)=sig;imported(ix)=stamps(ix);cache{ix}=item;
                    tracking(ix)=states(ix)=="运行中";
                    if ~tracking(ix) && stream.Count>0,remove(stream,keys(stream));end
                    changed(end+1)=ix;
                catch err
                    if closing,return;end
                    failed(end+1)=names(ix)+" "+string(err.message);
                end
            end
            if ~isempty(changed)
                if pendingRead && ismember(selected,changed)
                    displayItem(cache{selected},selected,false)
                elseif activeIdx>0 && ismember(activeIdx,changed)
                    displayItem(cache{activeIdx},activeIdx,false)
                elseif activeIdx>0
                    refreshLibrary()
                    if view>=4,redraw();end
                end
                syncLiveWindows(changed)
                message(sprintf('实时更新 %d 组    %s',numel(changed),datestr(now,'HH:MM:SS')),false)
            end
            if autoFit.Value && (~isempty(changed) || (activeIdx>0 && ~isfield(A,'AutoInput')))
                autoChanged(changed)
            end
            if ~isempty(failed),message(strjoin(failed,"   ·   "),true);end
        catch err
            if isgraphics(fig),message("等待读取，稍后重试  "+string(err.message),true);end
        end
    end
    function updateFormula()
        eq={...
            {'y = b + A exp(−4 ln2 · z²)','z = (x − c) / w，w 为半高全宽'},...
            {'y = b + A / (1 + 4 z²)','z = (x − c) / w，w 为半高全宽'},...
            {'y = b + A exp(−t/τ) cos(2πft + φ)','τ 为衰减时间，f 为普通频率'},...
            {'y = b + A exp(−(t/τ)²) cos(2πft + φ)','τ 为衰减时间，f 为普通频率'},...
            {'y = b + A (fR/q)² sin²(πTq)','q² = fR² + (x − c)²，T 为脉宽'},...
            {'y = b + A exp(−u/τ)','u = x − min(x)，τ 为衰减时间'},...
            {'y = b + A [1 − exp(−u/τ)]','u = x − min(x)，τ 为上升时间'},...
            {'y = b + A exp(u/τ)','u = x − min(x)，τ 为增长时间'},...
            {'p(x) = a G₁(x) + (1 − a) G₂(x)','Gᵢ 为正态密度 N(μᵢ, σᵢ²)'},...
            {'p(k) = a P₁(k) + (1 − a) P₂(k)','Pᵢ(k) = exp(−μᵢ) μᵢᵏ / k!'},...
            {'y = b + Σ Aᵢ exp(−4 ln2 · zᵢ²)','zᵢ = (x − cᵢ) / wᵢ，wᵢ 为半高全宽'},...
            {'y = b + Σ Aᵢ / (1 + 4 zᵢ²)','zᵢ = (x − cᵢ) / wᵢ，wᵢ 为半高全宽'},...
            {'P(k) = exp(−μ) μᵏ / k!','μ 为平均计数，σ = √μ'}}; 
        eq{14}=eq{11};eq{15}=eq{12};
        eq{16}={'y = b + A₁ P₁(k)','Pᵢ(k) = exp(−μᵢ) μᵢᵏ / k!'};
        eq{17}={'y = b + A₁ P₁(k) + A₂ P₂(k)','Pᵢ(k) = exp(−μᵢ) μᵢᵏ / k!'};
        lines=eq{model.Value};formula.String=lines;
        info='b 为背景，A 为振幅，c 为中心，φ 为相位（弧度），fR 为 Rabi 频率。';
        if ismember(model.Value,histModels),info='a 为低峰权重，拟合值按每个直方图区间的概率质量归一化。';end
        if model.Value==13,info='单泊松分布，原始计数必须为非负整数。';end
        if ismember(model.Value,poisScans),info='横坐标 k 为非负整数，纵坐标可为任意实数。';end
        if ismember(model.Value,[variablePeaks twoPeaks]),info='共用背景 b，峰按中心从小到大编号。峰间距 Spacing1 = Center2 − Center1。';end
        formula.TooltipString=strjoin([lines {info}],newline);
    end
    function checkpoint()
        if ~closing && toc(lastYield)>.075
            lastYield=tic;
            drawnow limitrate
        end
        if closing || ~isgraphics(fig),error('AtomWorkbench:Closing','Closing workspace');end
    end
    function unlockRefresh()
        refreshing=false;busy=false;
        if closing,finishClose();end
    end
    function liveChanged()
        if closing || ~isgraphics(fig),return;end
        if activeIdx>0,showStatus();end
        if ~liveBox.Value && stream.Count>0,remove(stream,keys(stream));end
        if liveBox.Value
            message('实时刷新已开启，每 3 秒检查当前运行中的实验。',false)
        else
            message('实时刷新已暂停，保留当前数据。',false)
        end
        if autoFit.Value,autoChanged();end
    end
    function pollStatus()
        if ~isgraphics(fig) || isempty(paths),return;end
        changed=false;
        for ii=1:numel(paths)
            if ~isempty(archives{ii}) || states(ii)=="待读取" || (states(ii)=="项目缓存" && ~liveBox.Value),continue;end
            checkpoint()
            [txt,stamp]=experimentStatus(paths(ii));
            if txt=="运行中",tracking(ii)=true;end
            if stamps(ii)~=stamp || states(ii)~=txt
                states(ii)=txt;stamps(ii)=stamp;changed=true;
            end
        end
        if changed
            refreshLibrary()
            if activeIdx>0,showStatus();end
        end
    end
    function showStatus()
        suffix=states(activeIdx);
        if imported(activeIdx)~=stamps(activeIdx)
            suffix=suffix+" · 数据有更新，请重新读取";
        elseif suffix=="运行中"
            if liveBox.Value,suffix=suffix+" · 实时刷新";else,suffix=suffix+" · 刷新已暂停";end
        end
        details.String=char(string(baseDetail)+"   ·   "+suffix);
        details.TooltipString=details.String;
    end
    function stopPolling()
        closing=true;
        disposeTimer(poller)
        try,cancelFit();catch err,warning('%s',err.message);end
    end
    function disposeTimer(t)
        if isempty(t) || ~isvalid(t),return;end
        try,stop(t);catch err,warning('%s',err.message);end
        try,delete(t);catch err,warning('%s',err.message);end
    end
    function browseRoot()
        d=uigetdir(pwd,'选择根目录，递归查找 images');
        if ~isequal(d,0),scanTree(d);end
    end
    function p=canonical(p)
        p=string(char(java.io.File(char(p)).getCanonicalPath()));
        [base,leaf]=fileparts(p);
        if strcmpi(leaf,'images') && (isfile(fullfile(base,'experiment.json')) || ...
                isfile(fullfile(base,'frames.csv')) || isfile(fullfile(base,'occupancy.csv')) || ...
                isfile(fullfile(base,'roi_counts.csv')))
            p=base;
        end
    end
    function idx=register(p,lazy)
        if nargin<2,lazy=false;end
        if lazy,p=string(p);else,p=canonical(p);end
        idx=find(strcmpi(paths,p),1);
        if ~isempty(idx),return;end
        idx=numel(paths)+1;
        paths(idx,1)=p;notes(idx,1)="";noteKnown(idx,1)=false;sessionPrefs{idx}=[];archives{idx}=[];
        states(idx,1)="待读取";stamps(idx,1)="";imported(idx,1)="";signatures(idx,1)="";tracking(idx,1)=false;
        if ~lazy
            [states(idx),stamps(idx)]=experimentStatus(p);tracking(idx)=states(idx)=="运行中";
        end
        [base,leaf,ext]=fileparts(p);
        if strcmpi(leaf,'images'),[base,leaf,ext]=fileparts(base);end
        [~,prefix,tail]=fileparts(base);
        names(idx,1)=leaf+ext+"    / "+prefix+tail;
        cache{idx}=[];refs{idx}=[];marked(idx,1)=false;
        if ~lazy,readFolderNote(idx);end
    end
    function readFolderNote(idx)
        if noteKnown(idx),return;end
        p=paths(idx);
        nf=noteFile(p);
        if strlength(nf)>0 && isfile(nf)
            fid=fopen(nf,'r');
            if fid>=0
                raw=fread(fid,Inf,'*uint8').';fclose(fid);
                notes(idx)=strip(string(native2unicode(raw,'UTF-8')));noteKnown(idx)=true;
            end
        end
    end
    function scanTree(root)
        assert(isfolder(root),'根目录不存在。')
        message("正在查找 images 目录…",false)
        pending=string(root);before=numel(paths);seen=containers.Map('KeyType','char','ValueType','logical');
        while ~isempty(pending)
            d=pending(end);pending(end)=[];
            key=lower(char(java.io.File(char(d)).getCanonicalPath()));
            if isKey(seen,key),continue;end
            seen(key)=true;
            [~,leaf]=fileparts(d);
            if strcmpi(leaf,'images')
                register(d);
                continue
            end
            children=dir(d);
            children=children([children.isdir]);
            for ii=numel(children):-1:1
                if ~ismember(children(ii).name,{'.','..'})
                    pending(end+1)=fullfile(d,children(ii).name);
                end
            end
        end
        pollStatus();refreshLibrary()
        message(sprintf('扫描完成，新增 %d 个数据集。点击目录查看，● 表示已缓存。',numel(paths)-before),false)
    end
    function refreshLibrary()
        if closing || ~isgraphics(fig),return;end
        labels=names;
        simple=extractBefore(names,"    / ");
        [~,~,numbers]=unique(simple);freq=accumarray(numbers(:),ones(numel(numbers),1),[max(1,numel(names)) 1]);
        for ii=1:numel(paths)
            pre="○  ";if ~isempty(cache{ii}),pre="●  ";end
            if outdated(cache{ii}),pre="待拟合 "+pre;end
            if marked(ii),pre="[比] "+pre;end
            shortName=simple(ii);
            if freq(numbers(ii))>1,shortName=names(ii);end
            labels(ii)=pre+states(ii)+"  "+shortName;
        end
        batchText='未选择数据集，当前只分析本实验。';
        if any(marked),batchText=sprintf('已选 %d 组，参数比较按 ID 对齐。',nnz(marked));end
        batchInfo.String=batchText;
        libTitle.String=sprintf('数据集  (%d)',numel(paths));
        selected=min(max(1,selected),max(1,numel(paths)));
        matching=contains(lower(paths+" "+notes+" "+states),lower(strtrim(string(search.String))));
        order=find(matching);lines2=strings(0,1);visibleRows=[];
        if ordering.Value>1
            orderKeys={simple,simple,paths,states};
            [~,sortOrder]=sort(lower(orderKeys{ordering.Value}(order)));order=order(sortOrder);
        end
        lastDir="";
        for ix=order(:).'
            tag=labels(ix);
            if strlength(notes(ix)),tag=tag+"  "+brief(notes(ix));end
            if ordering.Value==3
                parent=fileparts(paths(ix));
                if parent~=lastDir
                    lastDir=parent;
                    [~,leaf,ext]=fileparts(parent);
                    marker="− ";if any(collapsed==parent),marker="+ ";end
                    lines2(end+1,1)=marker+leaf+ext;visibleRows(end+1)=-ix;
                end
                if any(collapsed==parent),continue;end
                tag="    "+tag;
            end
            lines2(end+1,1)=tag;visibleRows(end+1)=ix;
        end
        pos=find(visibleRows==selected,1);if isempty(pos),pos=1;end
        set(datasets,'Value',pos,'String',cellstr(lines2))
        toggleBtn.Enable=onoff(~isempty(paths));dropBtn.Enable=toggleBtn.Enable;
        compareBtn.String=sprintf('比较所选  (%d)',nnz(marked));
        compareBtn.Enable=onoff(any(marked));resetBtn.Enable=compareBtn.Enable;
        showSelection()
    end
    function showSelection()
        toggleBtn.String='加入比较';
        enabled=onoff(any(visibleRows==selected));
        toggleBtn.Enable=enabled;dropBtn.Enable=enabled;annotate.Enable=enabled;
        if ~isempty(paths)
            if marked(selected),toggleBtn.String='移出比较';end
            tip=char(paths(selected)+newline+notes(selected));
            datasets.TooltipString=tip;noteText.TooltipString=tip;
            noteText.String=char(notes(selected));
            if strlength(notes(selected))==0,noteText.String='暂无备注';end
            location=char(paths(selected));
            libDetail.String=location;
            if numel(location)>36 || libDetail.Extent(4)>libDetail.Position(4)
                tail=location(max(1,end-32):end);
                libDetail.String=['…' tail];
                if libDetail.Extent(4)>libDetail.Position(4),libDetail.String=['…' tail(max(1,end-16):end)];end
            end
            libDetail.TooltipString=tip;
        else
            libDetail.String='点击目录查看详情';noteText.String='暂无备注';noteText.TooltipString='';datasets.TooltipString='';
        end
    end
    function remember()
        if activeIdx>0 && ~isempty(A),cache{activeIdx}=capture();end
    end
    function item=fetch(idx)
        remember()
        if isempty(cache{idx}) && ~isempty(archives{idx})
            message(sprintf('正在读取项目中的第 %d 组…',idx),false)
            projectTrace('load dataset',idx)
            [item,ref]=readArchive(archives{idx},paths(idx));
            cache{idx}=item;refs{idx}=ref;archives{idx}=[];states(idx)="项目缓存";
            projectTrace('dataset ready',idx)
        elseif isempty(cache{idx})
            [states(idx),stamps(idx)]=experimentStatus(paths(idx));
            tracking(idx)=states(idx)=="运行中";
            if tracking(idx),signatures(idx)=dataSignature(idx);end
            readFolderNote(idx)
            pref=sessionPrefs{idx};
            if ~isempty(pref) && ~endsWith(lower(paths(idx)),'.mat')
                [item,ref]=readOne(paths(idx),pref);
                item=applyPrefs(item,pref);
            else
                [item,ref]=readOne(paths(idx));
            end
            imported(idx)=stamps(idx);
            importNote(idx,item);cache{idx}=item;refs{idx}=ref;
        else
            item=cache{idx};
        end
        refreshLibrary()
    end
    function selectData(idx)
        assert(idx>=1 && idx<=numel(paths),'请选择数据集。')
        cached=~isempty(cache{idx});
        selected=idx;
        pendingRead=false;
        try
            if cached
                remember();item=cache{idx};
            else
                refreshLibrary()
                item=fetch(idx);
            end
        catch err
            if states(idx)~="运行中",rethrow(err);end
            if activeIdx~=idx
                remember();activeIdx=0;A=[];redraw()
                nameLab.String='等待首批数据';details.String=char(paths(idx));
            end
            pendingRead=true;emptyLab.Visible='off';
            message("正在等待实验数据，开启实时刷新可自动重试。  "+string(err.message),false)
            return
        end
        if cached
            displayItem(item,idx,false,true)
        else
            if states(idx)=="项目缓存",projectTrace('draw dataset',idx);end
            displayItem(item,idx,false)
            if states(idx)=="项目缓存",projectTrace('draw complete',idx);end
        end
    end
    function toggleSelected()
        % Resolve the dataset at click time. Visible rows can include tree headers.
        pos=datasets.Value;
        if isempty(pos) || pos<1 || pos>numel(visibleRows),return;end
        idx=visibleRows(pos);
        if idx<=0 || idx~=selected,return;end
        toggleData(idx)
    end
    function toggleData(idx)
        if ~marked(idx),fetch(idx);end
        marked(idx)=~marked(idx);if view>=4,redraw();end
        refreshLibrary()
        if autoFit.Value && liveBox.Value,autoChanged();end
    end
    function unmark()
        marked(:)=false;refreshLibrary();if view>=4,redraw();end
    end
    function dropData()
        idx=selected;
        if stream.Count>0,remove(stream,keys(stream));end
        if savedActive==idx,savedActive=0;elseif savedActive>idx,savedActive=savedActive-1;end
        archives(idx)=[];notes(idx)=[];noteKnown(idx)=[];sessionPrefs(idx)=[];pendingRead=false;tracking(idx)=[];signatures(idx)=[];states(idx)=[];stamps(idx)=[];imported(idx)=[];paths(idx)=[];names(idx)=[];marked(idx)=[];cache(idx)=[];refs(idx)=[];
        if activeIdx==idx
            A=[];activeIdx=0;redraw();nameLab.String='打开一组实验数据';details.String='';
        elseif activeIdx>idx
            activeIdx=activeIdx-1;
        end
        refreshLibrary()
        if activeIdx>0 && view>=4,redraw();end
    end
    function ids=compareOrder()
        ids=find(marked);
        for ix=1:numel(ids)
            rec=cache{ids(ix)};
            if ~isempty(rec) && isfield(rec,'SavedPosition') && rec.SavedPosition>1 && ...
                    numel(refs{ids(ix)})==numel(ids)-1 && rec.SavedPosition<=numel(ids)
                parent=paths(ids(ix));
                if all(paths(ids)==parent | startsWith(paths(ids),parent+"#"))
                    cur=ids(ix);ids(ix)=[];pos=rec.SavedPosition;
                    ids=[ids(1:pos-1);cur;ids(pos:end)];return
                end
            end
        end
    end
    function picked=chosen()
        remember()
        for ii=find(marked(:)).'
            if isempty(cache{ii}),fetch(ii);end
        end
        picked=cache(compareOrder());
        for ii=1:numel(picked),picked{ii}.Note=noteFor(picked{ii});end
        assert(~isempty(picked),'请先选择参与比较的数据集。')
        for ii=2:numel(picked)
            assert(isequal(picked{ii}.R.FramePair,picked{1}.R.FramePair) && ...
                picked{ii}.R.Cycle==picked{1}.R.Cycle,'周期或帧对不同，请先统一读取设置。')
        end
    end
    function m=compareMarked()
        m=multiWindow(chosen());
    end
    function reload()
        if isempty(A),readSelected();return;end
        if stream.Count>0,remove(stream,keys(stream));end;idx=register(A.R.Root);
        [states(idx),stamps(idx)]=experimentStatus(paths(idx));
        tracking(idx)=states(idx)=="运行中";
        if tracking(idx),signatures(idx)=dataSignature(idx);end
        item=readOne(paths(idx));
        if isfield(A,'Filter'),item=filterItem(item,A.Filter);end
        imported(idx)=stamps(idx);
        remember()
        cache{idx}=item;refs{idx}=[];archives{idx}=[];
        displayItem(item,idx,false)
    end
    function loadData(path)
        idx=register(path);
        if states(idx)=="运行中" && isempty(cache{idx})
            refreshLibrary();selectData(idx);return
        end
        item=fetch(idx);
        displayItem(item,idx,true)
    end
    function [item,ref]=readOne(path,previous)
        ref={};
        path=string(path);
        token=regexp(char(path),'^(.*[.]mat)#(\d+)[.]mat$','tokens','once','ignorecase');
        if ~isempty(token)
            if ismember('project',who('-file',token{1}))
                srcProject=load(token{1},'project');ix=str2double(token{2});
                [~,stem]=fileparts(string(token{1}));
                if srcProject.project.Version==2
                    [item,ref]=readArchive(struct('id',srcProject.project.ArchiveID,'file',token{1},'key',srcProject.project.Items{ix},'prefix',stem+" / "),path);
                    return
                end
                item=srcProject.project.Items{ix};item.LibraryPath=path;
                item.Name=char(stem+" / "+string(item.Name));return
            end
            [~,members]=readOne(string(token{1}));
            item=members{str2double(token{2})};item.LibraryPath=path;
            item.CycleText=num2str(item.R.Cycle);item.PairText=num2str(item.R.FramePair);
            return
        end
        message("正在读取  "+path,false)
        if isfile(path) && endsWith(lower(path),".mat")
            assert(~ismember('project',who('-file',char(path))),'这是项目文件，请用“项目 → 打开项目”。')
            file=load(path,'-mat');
            assert(isfield(file,'snapshot') && isequal(file.snapshot.Version,1),'请选择本工作台保存的 MAT 快照。')
            item=file.snapshot;
            if isfield(file,'members'),ref=file.members;
            elseif isfield(file,'reference') && ~isempty(file.reference),ref={file.reference};end
            if isfield(file,'position'),item.SavedPosition=file.position;else,item.SavedPosition=1;end
            item.CycleText=num2str(item.R.Cycle);item.PairText=num2str(item.R.FramePair);
        else
            assert(isfolder(path),'数据目录不存在。')
            srcId=source.Value;cyc=cycle.String;pr=pair.String;
            if nargin>1
                srcId=previous.SourceChoice;cyc=previous.CycleText;pr=previous.PairText;
            end
            args={'Source',srcs(srcId),'Plot',false};
            if srcId==5,args=[args {'Threshold','auto'}];end
            if ~isempty(strtrim(cyc)),args=[args {'Cycle',str2double(cyc)}];end
            if ~isempty(strtrim(pr))
                pairValue=str2double(regexp(strtrim(pr),'[\s,，]+','split'));
                args=[args {'FramePair',pairValue}];
            end
            if isfile(fullfile(path,'experiment.json')) || isfile(fullfile(path,'frames.csv')) || ...
                    (isfile(fullfile(fileparts(path),'experiment.json')) && endsWith(lower(path),"images"))
                args=[args {'AOD',false}];
                if refreshing,args=[args {'Checkpoint',@checkpoint}];end
                if any(tracking & strcmpi(path,paths)),args=[args {'Stream',stream}];end
            end
            R=batch_atom_count(path,args{:});
            assert(~isempty(R),'未读取数据。')
            % Store analyzed numbers only. Omit the potentially large reference images.
            if isfield(R,'AOD'),R=rmfield(R,'AOD');end
            if isfield(R,'FIG_ALL'), R.FIG_ALL=[]; end
            if isfield(R,'Reference'), R.Reference=[]; end
            for ii=1:numel(R.Groups),R.Groups(ii).MeanImage=[];end
            [~,tag,ext]=fileparts(R.Root);tag=string(tag)+string(ext);
            choice=1;
            if ~any(isfinite(R.P_1_2(:)))
                if any(isfinite(R.P1(:))),choice=2;
                elseif any(isfinite(R.P2(:))),choice=3;
                else,choice=4;end
            end
            item=struct('Version',1,'R',R,'Name',char(tag),'Fit',[],'FitMetric',0,...
                'Metric',choice,'Label',xlab.String,'Site',1,'Group',1,'Palette',palette.Value,...
                'Mode',1,'Model',model.Value,'PeakCount',peakCount.String,'Duration',duration.String,'SourceChoice',srcId);
            item.CycleText=cyc;item.PairText=pr;

        end
        item=originalFullRate(item);
        item.LibraryPath=path;
    end
    function displayItem(item,idx,opening,cached)
            if nargin<4,cached=false;end
            sameSites=~isempty(A) && isequal(A.R.ID,item.R.ID);
            sameGroups=~isempty(A) && isequal(A.R.X,item.R.X);
            importNote(idx,item);pendingRead=false;activeIdx=idx;selected=idx;A=item;
            subset=isfield(A,'Original') && numel(A.R.ID)<numel(A.Original.ID);
            meanLabel='全部点位 · 平均';if subset,meanLabel='所选点位 · 平均';end
            if ~sameSites || ~strcmp(site.String{1},meanLabel)
                site.Value=1;site.String=[{meanLabel};cellstr(compose("ID %d",A.R.ID(:)))];
            end
            if ~sameGroups
                group.Value=1;group.String=cellstr(compose("第 %d 组  ·  %.12g",(1:numel(A.R.X)).',A.R.X(:)));
            end
            metric.Value=A.Metric; site.Value=A.Site; group.Value=A.Group; palette.Value=A.Palette;
            picked=[];anchor=[];
            if isfield(A,'TargetIDs')
                [ok,pos]=ismember(A.TargetIDs,A.R.ID);
                picked=reshape(pos(ok),1,[]);
                if ~isempty(picked),site.Value=picked(1)+1;else,site.Value=1;end
            elseif site.Value>1
                picked=site.Value-1;
            end
            if ~isempty(picked),anchor=picked(1);end
            xlab.String=A.Label; model.Value=A.Model; duration.String=A.Duration;
            if isfield(A,'PeakCount'),peakCount.String=A.PeakCount;else,peakCount.String='2';end
            if view==6 && ~opening
                distState.selectedPath=paths(idx);
            elseif isfield(A,'Param'),lastKey=A.Param;unit.String=A.Unit;
            else,lastKey='Center';unit.String='';end
            source.Value=A.SourceChoice;
            cycle.String=A.CycleText;pair.String=A.PairText;
            % Browsing and refreshing retain the window's current tab.
            % Only explicitly opening a snapshot restores its saved presentation.
            if opening && endsWith(lower(paths(idx)),'.mat')
                if isfield(A,'DistState'),distState=A.DistState;end
                view=A.Mode;if view==6 && ~isfield(A,'DistState'),view=4;end
            end
            if view==3 && ~ismember(model.Value,histModels),model.Value=9;end
            if view==1 && ismember(model.Value,histModels),model.Value=1;end
            if endsWith(lower(paths(idx)),'.mat'),names(idx)=string(item.Name)+"    / 快照";end
            if opening && endsWith(lower(paths(idx)),'.mat') && ~isempty(refs{idx})
                marked(:)=false;
                if ~isfield(item,'SavedPosition') || item.SavedPosition>0,marked(idx)=true;end
                for jj=1:numel(refs{idx})
                    member=refs{idx}{jj};
                    id=register(paths(idx)+"#"+jj+".mat");
                    member.LibraryPath=paths(id);
                    member.CycleText=num2str(member.R.Cycle);member.PairText=num2str(member.R.FramePair);
                    names(id)=string(member.Name)+"    / 快照";
                    importNote(id,member);cache{id}=member;marked(id)=true;imported(id)=stamps(id);
                end
            end
        if cached && any(visibleRows==idx)
            datasets.Value=find(visibleRows==idx,1);
            showSelection()
        else
            refreshLibrary()
        end
        if ~cached || ~updateScan(),redraw();end
        if cached,message("已从内存切换  "+paths(idx),false)
        else,message("当前数据集  "+paths(idx),false);end
        if autoFit.Value && ~refreshing,autoChanged();end
    end
    function requireData()
        assert(~isempty(A),'请先打开实验或快照。')
    end
    function s=capture()
        requireData()
        s=A;s.Note=noteFor(A);s.DistState=distState; s.Param=lastKey;s.Unit=unit.String;s.Label=xlab.String; s.Metric=metric.Value; s.Site=site.Value;s.TargetIDs=reshape(A.R.ID(currentSites()),1,[]);
        s.Group=group.Value; s.Palette=palette.Value; s.Mode=view;
        s.Model=model.Value;s.PeakCount=peakCount.String; s.Duration=duration.String;
    end
    function saveDialog()
        requireData()
        [f,d]=uiputfile('*.mat','保存当前分析快照',[A.Name '_analysis.mat']);
        if ~isequal(f,0),saveTo(fullfile(d,f));end
    end
    function saveTo(path)
        snapshot=capture(); %#ok<NASGU>
        members={};position=0;
        if any(marked)
            members=chosen();
            ids=compareOrder();
            if marked(activeIdx)
                position=find(ids==activeIdx,1);
                members(position)=[];
            end
        end
        save(char(path),'snapshot','members','position','-v7.3')
        message("已保存当前实验和所选数据集  "+string(path),false)
    end
    function variable=toWorkspace(variable,scope)
        assert(canExport,'请在 MATLAB 命令窗口运行 atom_workbench。')
        if nargin<1 || isempty(variable),variable='AW';end
        if nargin<2,scope='selected';end
        assert(ismember(string(scope),["selected","current"]),'请选择 selected 或 current。')
        if strcmp(scope,'selected') && any(marked)
            ids=compareOrder();
        else
            requireData();ids=activeIdx;
        end
        remember()
        items=cell(1,numel(ids));
        for j=1:numel(ids)
            ix=ids(j);
            if isempty(cache{ix}),fetch(ix);end
            it=cache{ix};r=it.R;
            m=it.Metric;
            if ~isempty(A),m=metric.Value;end
            y=measure(r,m);n=sum(isfinite(y),2);
            sem=std(y,0,2,'omitnan')./sqrt(n);sem(n<2)=NaN;
            row=struct();
            row.Name=string(it.Name);row.Note=noteFor(it);row.Path=paths(ix);
            row.Xs=r.X(:);row.ID=r.ID(:).';row.Cycle=r.Cycle;row.FramePair=r.FramePair;
            row.AnalysisIDs=row.ID;
            row.RearrangementError="";
            try,row.Rearrangement=arrResults(it);
            catch err,row.Rearrangement=table();row.RearrangementError=string(err.message);end
            row.Retention=table();if isfield(r,'Retention'),row.Retention=r.Retention;end
            row.Metric=string(metricName(r,m));row.Y=y;
            row.Mean=mean(y,2,'omitnan');row.SEM=sem;row.N=n;
            row.P1=r.P1;row.P2=r.P2;row.P_1_2=r.P_1_2;
            row.TargetIDs=[];if isfield(it,'TargetIDs'),row.TargetIDs=it.TargetIDs;end
            row.Filter={};if isfield(it,'Filter'),row.Filter=it.Filter;end
            row.R=r;row.Fit=[];row.FitMetric="";row.FitStatus="未拟合";
            if ~isempty(background) && any(strcmpi(background.paths,paths(ix)))
                row.FitStatus="拟合中";
            elseif outdated(it)
                row.FitStatus="已过期";
            elseif ~isempty(it.Fit)
                row.Fit=it.Fit;
                row.FitMetric=string(metricName(r,it.FitMetric));
                row.FitStatus="已拟合";
                if isfield(it.Fit,'Summary') && ismember('Status',it.Fit.Summary.Properties.VariableNames)
                    success=string(it.Fit.Summary.Status)=="ok";
                    if ~any(success),row.FitStatus="拟合失败";
                    elseif ~all(success),row.FitStatus="部分拟合成功";end
                end
                if isfield(it.Fit,'BinEdges')
                    row.FitMetric="计数直方图";
                    if isfield(it.Fit,'Frame'),row.FitMetric="F"+it.Fit.Frame+" "+row.FitMetric;end
                elseif it.FitMetric~=m
                    row.FitStatus="其他指标的拟合";
                end
            end
            items{j}=row;
        end
        variable=atom_workspace_name(variable);
        assignin('base',variable,[items{:}])
        message(sprintf('已导出 %d 组至 %s，含 Xs、Y、Mean、SEM、R 和 Fit。',numel(ids),variable),false)
    end
    function exportScan(path)
        requireData()
        if nargin<1
            [f,d]=uiputfile('*.csv','导出逐点数据和平均值',[A.Name '_scan.csv']);
            if isequal(f,0),return;end
            path=fullfile(d,f);
        end
        r=A.R; yy=measure(r,metric.Value);
        n=sum(isfinite(yy),2);sem=std(yy,0,2,'omitnan')./sqrt(n);sem(n<2)=NaN;
        out=array2table([r.X(:) mean(yy,2,'omitnan') sem yy],...
            'VariableNames',[{'VarList','Mean','SEM'} cellstr("ID"+r.ID(:).')]);
        out.Metric=repmat(string(metricName(r,metric.Value)),height(out),1);
        out.Note=repmat(noteFor(A),height(out),1);writetable(out,path,'Encoding','UTF-8')
        message("已导出扫描数据  "+string(path),false)
    end

    function exportDialog()
        requireData()
        [f,d]=uiputfile('*.csv','导出当前视图表格',[A.Name '_results.csv']);
        if ~isequal(f,0),exportTo(fullfile(d,f));end
    end
    function exportTo(path)
        assert(~isempty(currentTable),'当前视图没有可导出的记录。')
        out=currentTable;
        if ~ismember('Note',out.Properties.VariableNames),out.Note=repmat(noteFor(A),height(out),1);end
        writetable(out,path,'Encoding','UTF-8')
        message("已导出  "+string(path),false)
    end
    function changeView(id)
        view=id;
        if view==3 && ~ismember(model.Value,histModels),model.Value=9;end
        if view==1 && ismember(model.Value,histModels),model.Value=1;end
        redraw()
    end
    function metricChanged()
        if ~ismember(view,[1 3 4 5 6 8]),view=1;end
        redraw()
        if autoFit.Value,autoChanged();end
    end
    function modelChanged()
        if view<5
            if ismember(model.Value,histModels),view=3;elseif view==3,view=1;end
        end
        redraw()
        if autoFit.Value,autoChanged();end
    end
    function fitNow()
        requireData()
        idx=model.Value;
        message("正在拟合  "+string(models{idx}),false)
        A=fitted(A);remember();refreshLibrary()
        fit=A.Fit;
        if view<5
            if ismember(idx,histModels),view=3;else,view=1;end
        end
        redraw()
        message(sprintf('拟合完成  ·  %s  ·  %d/%d 个点状态正常  ·  平均拟合 %s',models{idx},...
            nnz(fit.Sites.Status=="ok"),height(fit.Sites),char(fit.Mean.Status)),false)
    end
    function redraw()
        if closing || ~isgraphics(fig),return;end
        scanCache=[];
        distPanel.Visible='off';
        if ~isempty(distPanel.Children),delete(distPanel.Children);end
        distHandle=[];
        for ii=1:numel(tabs)
            if view==ii,tabs(ii).BackgroundColor=blue;tabs(ii).ForegroundColor=paper;
            else,tabs(ii).BackgroundColor=bg;tabs(ii).ForegroundColor=ink;end
        end
        for ax=[ax1 ax2 axRes]
            legend(ax,'off'); colorbar(ax,'off'); atom_plot_tools('release',ax); cla(ax,'reset');
            ax.Units='pixels'; ax.Visible='off';
            ax.FontName=font; ax.FontSize=9; ax.Box='on'; ax.TickDir='out';
        end
        hint.ForegroundColor=muted;gridTable.Visible='off'; currentTable=table(); hint.String='';
        emptyLab.Visible=onoff(isempty(A));
        updateFormula();duration.Enable=onoff(model.Value==5);
        peakCount.Visible=onoff(ismember(model.Value,variablePeaks));duration.Visible=onoff(~ismember(model.Value,variablePeaks));
        if ismember(model.Value,variablePeaks),tLab.String='峰数';else,tLab.String='脉冲 T';end
        group.Enable=onoff(view==2);
        group.Visible=onoff(view~=3);histMode.Visible=onoff(view==3);
        set(arrControls,'Visible',onoff(view==8 && ~isempty(A)))
        arrCount.Visible=onoff(view==8 && ~isempty(A) && arrRule.Value==2);
        fitDetails.Visible='off';
        set([scanLayers errorBox resBox actions],'Visible',onoff(view==1 && ~isempty(A)))
        resultCols=[];
        set(scanLayers(4:5),'Enable',onoff(site.Value>1))
        set([paramSelect unitLab unit paramFit paramInfo],'Visible',onoff(view==5 && ~isempty(A)))
        paramSelect.Enable='off';paramInfo.String='';
        layout()
        if isempty(A),return;end
        R=A.R;
        showHeader(R)
        switch view
            case 1, scanPage(R)
            case 2, shotPage(R)
            case 3, histogramPage(R)
            case 4, overlaySets()
            case 5, parameterPage()
            case 6, renderDistribution()
            case 7, retentionPage(R)
            case 8, rearrangementPage()

        end
        for slot=1:3
            targets=[ax1 ax2 axRes];target=targets(slot);
            if strcmp(target.Visible,'on') && ~isempty(target.Children)
                atom_plot_tools('attach',target,sprintf('Plot%d_%d',view,slot));
            end
        end
        stale=false;
        if view>=4 && any(marked),stale=any(cellfun(@outdated,cache(marked)));else,stale=outdated(A);end
        if stale && view~=8
            hint.String=['含上次拟合，数据已更新，请重新拟合。  ' char(hint.String)];hint.ForegroundColor=orange;
        end
        hint.TooltipString=hint.String;
        if view==1 && any(isfinite(measure(R,metric.Value)),'all'),scanCache=scanState();end
    end
    function showHeader(R)
        nameLab.String=A.Name;
        if strlength(noteFor(A)),nameLab.String=char(string(A.Name)+"    ·    "+brief(noteFor(A)));end
        nameLab.TooltipString=char(string(R.Root)+newline+noteFor(A));
        baseDetail=sprintf('%s   ·   %d 组    %d 点    %d 帧   ·   周期 %d   ·   F%d → F%d', ...
            char(R.Source),numel(R.X),numel(R.ID),sum([R.Groups.Rows]),R.Cycle,R.FramePair);
        if ~isempty(A.Fit) && isfield(A.Fit,'Joint'),baseDetail=[baseDetail '   ·   共享 ' strjoin(A.Fit.Joint.Shared,', ')];end
        if ~isempty(A.Fit) && isfield(A.Fit,'Options') && isfield(A.Fit.Options,'Sigma') && ~isempty(A.Fit.Options.Sigma)
            baseDetail=[baseDetail '   ·   加权拟合'];
        end
        scopeBtn.String='分析点位';
        if isfield(A,'Original') && numel(R.ID)<numel(A.Original.ID)
            scopeBtn.String=sprintf('点位 %d/%d',numel(R.ID),numel(A.Original.ID));
            baseDetail=[baseDetail '   ·   仅 ID ' num2str(R.ID(:).')];
        elseif isfield(A,'Filter') && any(~cellfun(@isempty,A.Filter))
            baseDetail=[baseDetail '   ·   已筛选'];
        end
        countBtn.String='原子数筛选';
        if isfield(R,'AtomGate')
            cfg=R.AtomGate;label=char(string(cfg.Count));
            if strcmp(label,'filled'),label='全满';end
            countBtn.String=sprintf('F%d = %s',cfg.Base,label);
            scopeName='全阵列';if strcmp(cfg.Scope,'sites'),scopeName='分析点位';end
            baseDetail=sprintf('%s   ·   %s F%d = %s，保留 %d shot',baseDetail,scopeName,cfg.Base,label,sum(R.MatchedShots));
        end
        showStatus()
    end
    function arrChanged()
        arrConfigured=true;redraw()
    end
    function t=arrResults(it)
        t=atom_rearrangement(it,[],arrRules{arrRule.Value},str2double(arrCount.String));
    end
    function rearrangementPage()
        if ~arrConfigured
            if isfield(A.R,'AtomGate') && strcmpi(string(A.R.AtomGate.Count),'varlist')
                arrRule.Value=1;
            elseif isfield(A.R,'AtomGate') && isnumeric(A.R.AtomGate.Count) && strcmp(A.R.AtomGate.Scope,'all')
                arrRule.Value=2;arrCount.String=num2str(A.R.AtomGate.Count);
            elseif ~isfield(A,'Original') && all(ismember(A.R.X,0:numel(A.R.ID)))
                arrRule.Value=1;
            end
            arrConfigured=true;arrCount.Visible=onoff(view==8 && ~isempty(A) && arrRule.Value==2);
        end
        try,t=arrResults(A);catch err,hint.String=err.message;hint.ForegroundColor=orange;return;end
        if isempty(t),note(ax1,'需要 F2 和至少一个分析点位。');return;end
        currentTable=t;
        frames=3:A.R.Cycle;
        if isempty(frames),frames=NaN;end
        pos=min(laterFrame.Value,numel(frames));laterFrame.Value=1;
        if isnan(frames(1)),laterFrame.String={'仅 F2'};
        else,laterFrame.String=cellstr(compose("留存帧 F%d",frames(:)));end
        laterFrame.Value=pos;use=t.Frame==frames(pos) | isnan(t.Frame);
        atom_rearrangement_view(t(use,:),[ax1 ax2 axRes],gridTable,xlab.String,arrRare.Value,colors(palette.Value),heatScale)
        n=sum(t.TotalShots(use));s=sum(t.SuccessShots(use));
        scope='全阵列';if arrRule.Value>=3,scope=sprintf('指定 %d 点',t.TargetSites(1));end
        baseDetail=sprintf('%s   ·   F2 成功 %d / %d (%.2f%%)   ·   缺失 %d   ·   无效 %d',...
            scope,s,n,100*s/n,sum(t.MissingF2(use)),sum(t.InvalidF2(use)));showStatus()
        hint.String='按原始 shot 统计。热图仅显示有样本的点位，导出表格含全部帧、各 ID 留存率及样本数。';
    end
    function retentionPage(r)
        if ~isfield(r,'Retention'),note(ax1,'请用“原子数筛选”设置基准帧及原子总数。');return;end
        t=r.Retention;showTable(t);ax1.Visible='on';hold(ax1,'on')
        key='SurvivalPct';label='原子加权';
        if site.Value>1,key=sprintf('ID%d',r.ID(site.Value-1));label=key;end
        for k=r.AtomGate.Base+1:r.Cycle
            use=t.Frame==k;
            plot(ax1,t.VarList(use),t.(key)(use),'o-','LineWidth',1.4,...
                'DisplayName',sprintf('F%d → F%d',r.AtomGate.Base,k))
        end
        finishAxes(ax1,'原位留存率 (%)',xlab.String);ylim(ax1,[-2 102])
        legend(ax1,'Location','best','Interpreter','none')
        hint.String=sprintf('%s  ·  %d 个 shot 符合条件，缺帧不计入对应分母。无有效原子时为 NaN。',label,sum(r.MatchedShots));
    end
    function key=scanState()
        % Only reuse artists when axes, layers, fitted traces and styles agree.
        key={};
        if view~=1 || isempty(A) || resBox.Value || errorBox.Value || ~isempty(options.range) || ...
                metric.Value>3 || outdated(A) || isappdata(fig,'Plot1_1') || isappdata(fig,'Plot1_2')
            return
        end
        validFit=~isempty(A.Fit) && A.FitMetric==metric.Value && ~isfield(A.Fit,'BinEdges');
        if validFit && isfield(A.Fit,'PeakY') && size(A.Fit.PeakY,2)>1,return;end
        key={A.R.X,A.R.ID,A.R.FramePair,metric.Value,currentSites(),palette.Value,...
             model.Value,xlab.String,heatScale,[scanLayers.Value],validFit};
    end
    function ok=updateScan()
        ok=false;
        if isempty(scanCache) || ~isequal(scanCache,scanState()),return;end
        R=A.R;x=R.X(:);y=measure(R,metric.Value);avg=mean(y,2,'omitnan');
        if ~any(isfinite(y(:))) || any(diff(x)<=0),return;end
        img=findall(ax2,'Type','image');mesh=findall(ax2,'Type','patch');
        if isempty(img) && (numel(mesh)~=1 || ~all(isfinite(y(:))) || size(mesh.Faces,1)~=numel(y)),return;end
        if numel(img)>1 || ~isempty(findall(ax1,'Type','datatip')) || ~isempty(findall(ax2,'Type','datatip')),return;end
        targets=currentSites();
        bgIds=setdiff(1:size(y,2),targets);
        bgLines=flipud(findall(ax1,'Tag','scanBackground'));
        dataLines=flipud(findall(ax1,'Tag','siteData'));
        meanLine=findall(ax1,'Tag','meanData');
        fitLines=[flipud(findall(ax1,'Tag','siteFit'));findall(ax1,'Tag','meanFit')];
        fit=A.Fit;
        if scanCache{end}
            if numel(fitLines)~=numel(resultCols) || any(~any(isfinite(fit.FitY(:,resultCols)),1)),return;end
        end
        if scanLayers(1).Value && (size(y,2)>1 || ~scanLayers(2).Value) && numel(bgLines)~=numel(bgIds),return;end
        if numel(meanLine)~=scanLayers(2).Value || numel(dataLines)~=scanLayers(4).Value*numel(targets),return;end
        if isempty(img)
            mesh.FaceVertexCData=y(:);
        else
            set(img,'CData',y.','AlphaData',double(isfinite(y.')))
        end
        for k=1:numel(bgLines),bgLines(k).YData=y(:,bgIds(k));end
        if ~isempty(meanLine),meanLine.YData=avg;end
        for k=1:numel(dataLines),dataLines(k).YData=y(:,targets(k));end
        for k=1:numel(fitLines)
            set(fitLines(k),'XData',fit.FitX,'YData',fit.FitY(:,resultCols(k)))
        end
        showHeader(R)
        hint.ForegroundColor=muted;
        if scanCache{end}
            currentTable=fit.Summary;currentTable.FitStale=false(height(currentTable),1);
            if ~isempty(resultCols)
                hint.String=fitText(fit,resultCols(1));
                scanDetails(fit,resultCols);
            end
        else
            currentTable=array2table([x avg y],'VariableNames',[{'VarList','Mean'} cellstr("ID"+R.ID(:).')]);
        end
        hint.TooltipString=hint.String;
        if ~strcmp(ax1.YLimMode,'auto'),ax1.YLimMode='auto';end
        bounds1=getappdata(ax1,'PlotLimits');bounds2=getappdata(ax2,'PlotLimits');
        if ~isequal(ax1.XLim,bounds1(1,:)),ax1.XLim=bounds1(1,:);end
        if ~isequal(ax2.XLim,bounds2(1,:)),ax2.XLim=bounds2(1,:);end
        if ~isequal(ax2.YLim,bounds2(2,:)),ax2.YLim=bounds2(2,:);end
        setappdata(ax1,'PlotLimits',[ax1.XLim;ax1.YLim;ax1.CLim]);
        ok=true;
    end
    function overlaySets()
        if ~any(marked),note(ax1,'在左侧将实验加入比较。');return;end
        groupItems=chosen();palette2=lines(numel(groupItems));combined=table();
        if numel(groupItems)>7,palette2=hsv(numel(groupItems))*.8;end
        nameLab.String=sprintf('多组曲线   /   %d 组',numel(groupItems));
        details.String=metricName(groupItems{1}.R,metric.Value);
        ax1.Visible='on';hold(ax1,'on')
        for jj=1:numel(groupItems)
            it=groupItems{jj};r=it.R;ix=1;
            if site.Value>1
                ix=1+find(r.ID==A.R.ID(site.Value-1),1);
                if isempty(ix),continue;end
            end
            x=r.X(:);y=traceData(measure(r,metric.Value),ix);
            label2=sprintf('%d  %s',jj,displayName(it));
            plot(ax1,x,y,'o-','Color',palette2(jj,:),'DisplayName',label2)
            if ~isempty(it.Fit) && it.FitMetric==metric.Value && ~isfield(it.Fit,'BinEdges')
                plot(ax1,it.Fit.FitX,it.Fit.FitY(:,fitColumn(it.Fit,ix)),'Color',palette2(jj,:),'LineWidth',1.5,'HandleVisibility','off')
            end
            combined=[combined;table(repmat(string(label2),numel(x),1),x,y,repmat(string(r.Root),numel(x),1),repmat(noteFor(it),numel(x),1),...
                'VariableNames',{'Dataset','VarList','Value','Folder','Note'})];
        end
        finishAxes(ax1,metricName(groupItems{1}.R,metric.Value),xlab.String)
        legend(ax1,'Location','best','Interpreter','none');showTable(combined)
        hint.String='点击“比较所选”弹出独立窗口，可批量拟合、选择参数或设置曲线样式。';
    end
    function scanDetails(fit,cols)
        col=cols(1);
        renderFitDetails(fit,cols);
        if ismember('Quality',fit.Summary.Properties.VariableNames)
            resultRow=fit.Summary(col,:);
            if resultRow.Quality=="正常",hint.ForegroundColor=teal;
            elseif resultRow.Quality=="复核",hint.ForegroundColor=orange;
            else,hint.ForegroundColor=[.8 .15 .1];end
            hint.String=char(resultRow.Quality+"  "+resultRow.Reason+"  "+string(hint.String));
        end
    end
    function renderFitDetails(fit,cols)
        resultCols=cols;
        fields=fit.Sites.Properties.VariableNames;
        if isequal(getappdata(fitDetails,'FitFields'),fields)
            keys=getappdata(fitDetails,'FitKeys');
        else
            [keys,errs]=atom_parameter_keys(fit.Sites);keys=[{'R2','RMSE'} setdiff(keys,[{'R2','RMSE'} errs],'stable')];
            setappdata(fitDetails,'FitFields',fields);setappdata(fitDetails,'FitKeys',keys);
        end
        vals=cell(numel(cols),numel(keys)+1);heads=[{'拟合对象'} keys];
        for row=1:numel(cols)
            col=cols(row);r=fit.Summary(col,:);
            if col==height(fit.Summary),vals{row,1}='平均值';else,vals{row,1}=sprintf('ID %d',A.R.ID(col));end
            if outdated(A),vals{row,1}=[vals{row,1} ' (旧)'];end
            for k=1:numel(keys)
                name=keys{k};v=r.(name);txt='—';
                if isfinite(v)
                    txt=sprintf('%.7g',v);
                    e=[name 'SE'];
                    if ismember(e,r.Properties.VariableNames) && isfinite(r.(e))
                        txt=sprintf('%s ± %.3g',txt,r.(e));
                    end
                end
                vals{row,k+1}=txt;
            end
        end
        if ismember('Quality',fit.Summary.Properties.VariableNames)
            heads{end+1}='质量';vals(:,end+1)=cellstr(reshape(fit.Summary.Quality(cols),[],1));
        end
        widths=num2cell(max(64,14+7.6*max(cellfun(@length,[vals;heads]),[],1)));
        widths{1}=84;
        resizeTable=strcmp(fitDetails.Visible,'off') || size(fitDetails.Data,1)~=size(vals,1);
        if ~isequal(fitDetails.ColumnName(:),heads(:)),fitDetails.ColumnName=heads;end
        if ~isequal(fitDetails.ColumnWidth(:),widths(:)),fitDetails.ColumnWidth=widths;end
        set(fitDetails,'Data',vals,'Visible','on')
        if resizeTable || resBox.Value,layout();end
    end
    function scanPage(R)
        hint.ForegroundColor=muted;
        x=R.X(:);y=measure(R,metric.Value);avg=mean(y,2,'omitnan');
        map(ax2,y,R.ID,x);
        if ~any(isfinite(y(:)))
            note(ax1,'没有可用数据，请检查帧对或切换到 ROI 积分后重新读取。')
            return
        end
        ids=currentSites();rgb=lines(max(7,numel(ids)+1));rgb=rgb(2:end,:);rgb(1,:)=orange;
        rgb(2,:)=[0 .54 .41];
        if numel(ids)>6,rgb(7:end,:)=hsv(size(rgb,1)-6)*.8;end
        enabled=logical([scanLayers.Value]);
        if isempty(ids),enabled(4:5)=false;end
        if enabled(4) || enabled(5)
            rows=mapRows(R.ID);
            for j=1:numel(ids)
                line(ax2,ax2.XLim(1),rows(ids(j)),'Marker','>','MarkerSize',7,'Color',paper,...
                    'MarkerFaceColor',rgb(j,:),'LineStyle','none','Clipping','off','HitTest','off',...
                    'PickableParts','none','Tag','sitePointer','HandleVisibility','off')
            end
        end
        bgIds=setdiff(1:size(y,2),ids);
        ax1.Visible='on';hold(ax1,'on')
        if enabled(1) && ~isempty(bgIds) && (size(y,2)>1 || ~enabled(2))
            plot(ax1,x,y(:,bgIds),'.','Color',[.67 .77 .86],'MarkerSize',7,'HandleVisibility','off','Tag','scanBackground')
        end
        if enabled(2)
            plot(ax1,x,avg,'o','Color',blue,'MarkerSize',6,'LineWidth',1.25,'DisplayName','平均数据','Tag','meanData')
        end
        if errorBox.Value
            if enabled(2)
                n=sum(isfinite(y),2);sem=std(y,0,2,'omitnan')./sqrt(n);sem(n<2)=NaN;
                drawError(x,avg,sem,blue)
            end
            if enabled(4) && metric.Value<=5
                if metric.Value<=3
                    sd=probabilitySE(R,metric.Value,y);
                else
                    sd=nan(size(y));
                    for gidx=1:numel(R.Groups)
                        gr=R.Groups(gidx);if isempty(gr.Counts),continue;end
                        obs=gr.Counts(gr.Frame==R.FramePair(metric.Value-3),:);
                        n=sum(isfinite(obs),1);n(n<2)=NaN;
                        sd(gidx,:)=std(obs,0,1,'omitnan')./sqrt(n);
                    end
                end
                for j=1:numel(ids),drawError(x,y(:,ids(j)),sd(:,ids(j)),rgb(j,:));end
            end
        end
        for j=1:numel(ids)
            idx=ids(j);
            if enabled(4)
                plot(ax1,x,y(:,idx),'d','Color',rgb(j,:),'MarkerFaceColor',rgb(j,:),'MarkerSize',4+(j==1),...
                    'DisplayName',sprintf('ID %d',R.ID(idx)),'Tag','siteData')
            end
        end
        currentTable=array2table([x avg y], ...
            'VariableNames',[{'VarList','Mean'} cellstr("ID"+R.ID(:).')]);
        fit=A.Fit;
        hint.String='热图单击选点，Ctrl 增删，Shift 连选，双击恢复平均。';
        if ~outdated(A) && ~isempty(fit) && A.FitMetric==metric.Value && ~isfield(fit,'BinEdges')
            currentTable=fit.Summary;currentTable.FitStale=repmat(outdated(A),height(currentTable),1);
            cols=[];
            if enabled(3)
                col=fitColumn(fit,1);cols=col;
                scanFitLine(fit,col,blue,'平均拟合','meanFit')
            end
            if enabled(5)
                cols=[ids cols];
                for j=1:numel(ids)
                    idx=ids(j);
                    scanFitLine(fit,idx,rgb(j,:),sprintf('ID %d 拟合',R.ID(idx)),'siteFit')
                end
            end
            if ~isempty(cols)
                col=cols(1);
                hint.String=fitText(fit,col);
                if resBox.Value && ~outdated(A) && isfield(fit,'Residual') && any(any(isfinite(fit.Residual(:,cols))))
                    axRes.Visible='on';hold(axRes,'on')
                    yline(axRes,0,':','Color',muted,'HandleVisibility','off')
                    for jc=1:numel(cols)
                        colId=cols(jc);clr=blue;
                        if colId<=numel(R.ID),clr=rgb(ids==colId,:);end
                        plot(axRes,fit.X,fit.Residual(:,colId),'.','MarkerSize',10,'Color',clr,'Tag','residual')
                    end
                    finishAxes(axRes,'残差',xlab.String)
                end
                scanDetails(fit,cols)
            end
        end
        finishAxes(ax1,metricName(R,metric.Value),xlab.String)
        finiteX=x(isfinite(x));
        if ~isempty(finiteX) && min(finiteX)<max(finiteX)
            pad=.025*(max(finiteX)-min(finiteX));
            xlim(ax1,[min(finiteX)-pad max(finiteX)+pad])
        end
        if ~isempty(options.range)
            for value=options.range(:).'
                if value>=ax1.XLim(1) && value<=ax1.XLim(2)
                    xline(ax1,value,':','Color',muted,'HandleVisibility','off','Tag','rangeBoundary');
                end
            end
        end
        if strcmp(axRes.Visible,'on')
            axRes.XLim=ax1.XLim;ax1.XTickLabel={};xlabel(ax1,'');
        end
        if ~isempty(findobj(ax1,'Type','line','HandleVisibility','on')) && numel(ids)<=4
            legend(ax1,'Location','best','Box','off','AutoUpdate','off','NumColumns',1+double(~isempty(ids) && nnz(enabled(2:5))>2))
        elseif isempty(findall(ax1,'Type','line'))
            hint.String='请打开数据图层，或先执行拟合。';
        end
    end
    function drawError(x,y,e,clr)
        valid=isfinite(e) & isfinite(y);
        if any(valid)
            errorbar(ax1,x(valid),y(valid),e(valid),'LineStyle','none','CapSize',4,...
                'Color',.72*clr+.28,'HandleVisibility','off','Tag','scanError');
        end
    end
    function scanFitLine(fit,col,rgb,label,tag)
        if ~any(isfinite(fit.FitY(:,col))),return;end
        if isfield(fit,'PeakY') && size(fit.PeakY,2)>1
            plot(ax1,fit.FitX,fit.PeakY(:,:,col)+fit.Summary.Offset(col),'--',...
                'Color',.65*rgb+.35,'LineWidth',1,'HandleVisibility','off')
        end
        plot(ax1,fit.FitX,fit.FitY(:,col),'-','Color',rgb,'LineWidth',1.8,'DisplayName',label,'Tag',tag)
    end
    function heatMode(scale)
        heatScale=scale;linMenu.Checked=onoff(strcmp(scale,'linear'));logMenu.Checked=onoff(strcmp(scale,'log'));redraw()
    end
    function map(ax,z,id,x)
        ax.Visible='on';
        scale=heatScale;
        if view==2,scale='linear';end
        if strcmp(scale,'log') && any(x<=0),note(ax,'对数轴需要正值，请切换为线性轴。');return;end
        rows=mapRows(id);
        [img,x]=atom_heatmap(ax,x,rows,z,scale);
        if numel(id)<=30 || any(diff(id)~=1)
            ticks=unique(round(linspace(1,numel(id),min(30,numel(id)))));
            ax.YTick=rows(ticks);ax.YTickLabel=cellstr(string(id(ticks)));
        end
        img.ButtonDownFcn=@(~,ev)guard(@()clickMap(ev));
        ax.YDir='normal'; ax.Color=[.87 .89 .91];
        colormap(ax,colors(palette.Value))
        if metric.Value<=3 || view==2,caxis(ax,[0 100]);end
        pick=unique(round(linspace(1,numel(x),min(8,numel(x)))));
        ax.XTick=x(pick); ax.XTickLabel=cellstr(compose('%.10g',x(pick)));
        ylabel(ax,'Atom site');
        cb=colorbar(ax); cb.Units='pixels';
        if view==2,cb.Label.String='占据 (%)';else,cb.Label.String=metricName(A.R,metric.Value);end
        ax.Position=[76 88+(page.Position(4)-226)*.55 page.Position(3)-158 max(80,(page.Position(4)-264)*.46-12*(view==1))];
    end
    function shotPage(R)
        g=R.Groups(group.Value);
        x=g.Local(:); z=100*double(g.Bits);
        if ~any(isfinite(z(:))) && ~isempty(g.Counts)
            note(ax2,'当前数据只有积分，请设置阈值后查看占据。')
        else
            map(ax2,z,R.ID,x)
            xlabel(ax2,'组内帧号')
        end
        if site.Value==1
            n=sum(g.Bits,2,'omitnan');n(all(isnan(g.Bits),2))=NaN; lab='占据点数';
        else
            n=double(g.Bits(:,site.Value-1)); lab='占据 0/1';
        end
        ax1.Visible='on';
        if isempty(g.Counts) || site.Value==1
            stairs(ax1,x,n,'Color',blue,'LineWidth',1.2)
        else
            n=g.Counts(:,site.Value-1);
            plot(ax1,x,n,'o-','Color',blue,'MarkerSize',3)
            lab='ROI count';
            th=R.Threshold(site.Value-1,g.Frame);
            hold(ax1,'on');plot(ax1,x,th(:),'--','Color',orange)
        end
        finishAxes(ax1,lab,'组内帧号')
        currentTable=table(x,g.Shot(:),g.Frame(:),n,'VariableNames',{'Local','Shot','Frame','Value'});
        hint.String=sprintf('变量 %.10g    ·    %d 条记录    ·    %s    ·    灰色为未判定',g.Value,numel(x),lab);
    end
    function [scale,yl]=histUnits(freq,edges)
        labels={'事件数','概率','PDF (1/count)'};
        yl=labels{histMode.Value};scale=1;
        if histMode.Value>1
            totals=sum(freq,1);totals(totals==0)=NaN;scale=1./totals;
            if histMode.Value==3,scale=scale./diff(edges(:));end
        end
    end
    function histogramPage(R)
        [c,fr]=countData(R,metric.Value);
        if isempty(c)
            note(ax1,'请改选 ROI 积分或原图 TIFF 后重新读取。')
            return
        end
        ax1.Visible='on';
        fit=A.Fit;
        if ~outdated(A) && ~isempty(fit) && isfield(fit,'BinEdges') && fit.Frame==fr
            col=fitColumn(fit,site.Value);
            y=[fit.Y fit.MeanY];
            [scale,yl]=histUnits(y(:,col),fit.BinEdges);
            bar(ax1,fit.X,y(:,col).*scale,1,'EdgeColor','none','FaceColor',[.73 .82 .9]);hold(ax1,'on')
            q=fit.Summary;q.FitStale=repmat(outdated(A),height(q),1);showTable(q)
            if fit.Model=="poisson"
                desc=sprintf('μ %.6g ± %.3g',q.Mu(col),q.MuSE(col));
            else
                plot(ax1,fit.X,fit.Component1(:,col).*scale,'--','Color',teal,'LineWidth',1.2)
                plot(ax1,fit.X,fit.Component2(:,col).*scale,'--','Color',blue,'LineWidth',1.2)
                desc=sprintf('低峰 %.5g  高峰 %.5g',q.Mu1(col),q.Mu2(col));
            end
            plot(ax1,fit.X,fit.FitY(:,col).*scale,'-','Color',orange,'LineWidth',1.8)
            who=char(q.Trace(col));if site.Value==1,who='平均值';end
            hint.String=sprintf('F%d  ·  %s  ·  %s  ·  %s  ·  %s',fr,char(fit.Model),who,desc,char(q.Status(col)));
        else
            [~,edges]=histcounts(c(:),50);
            freq=zeros(50,size(c,2));
            for jj=1:size(c,2),freq(:,jj)=histcounts(c(:,jj),edges).';end
            centers=edges(1:50).'+diff(edges(:))/2;
            [v,~]=traceData(freq,site.Value);
            [scale,yl]=histUnits(v,edges);
            [allScale,~]=histUnits(freq,edges);
            bar(ax1,centers,v.*scale,1,'FaceColor',blue,'EdgeColor','none')
            if site.Value>1 && isfinite(R.Threshold(site.Value-1,fr))
                xline(ax1,R.Threshold(site.Value-1,fr),'--','Color',orange,'LineWidth',1.5);
            end
            showTable(array2table([centers freq.*allScale],'VariableNames',[{'Center'} cellstr("ID"+R.ID(:).')]))
            hint.String=sprintf('所有变量组 F%d  ·  %d 帧  ·  选单个点位可查看原阈值',fr,size(c,1));
        end
        finishAxes(ax1,yl,'ROI count')
    end
    function job=fitJob(item)
        idx=model.Value;
        job=struct('Model',models{idx},'Index',idx,'Metric',metric.Value,'Duration',duration.String,...
            'PeakCount',peakCount.String,'Frame',[],'X',[],'Y',[],'Args',{{'Plot',false}});
        if ismember(idx,histModels)
            [c,fr]=countData(item.R,metric.Value);
            assert(~isempty(c),'无可用积分数据。请改选 ROI 积分或原图 TIFF 后重新读取。')
            job.Y=c;job.Frame=fr;
        else
            y=measure(item.R,metric.Value);
            assert(any(isfinite(y(:))),'此指标没有可拟合的数据。')
            args={'Plot',false};
            if idx==5,args=[args {'T',str2double(duration.String)}];end
            if ismember(idx,variablePeaks),args=[args {'NumPeaks',readPeakCount()}];end
            lk=limitKey(idx);
            if isfield(options.limits,lk),args=[args {'Limits',options.limits.(lk)}];end
            if options.weighted && metric.Value<=3,args=[args {'Sigma',probabilitySE(item.R,metric.Value,y)}];end
            if isfield(sharedFields,models{idx}),args=[args {'Shared',sharedFields.(models{idx})}];end
            if ~isempty(item.Fit) && item.FitMetric==metric.Value && ~isfield(item.Fit,'BinEdges')
                args=[args {'Previous',item.Fit}];
            end
            job.X=item.R.X;job.Y=y;
            job.Args=[args {'MeanSeed',options.seed,'Quality',options.quality,'XRange',options.range}];
        end
    end
    function item=assignFit(item,job,fit)
        fit.Summary.Trace(1:numel(item.R.ID))="ID"+string(item.R.ID(:));
        fit.Sites.Trace=fit.Summary.Trace(1:numel(item.R.ID));
        item.Stale=false;item.Fit=fit;item.FitMetric=job.Metric;
        item.Model=job.Index;item.PeakCount=job.PeakCount;item.Duration=job.Duration;
        item.AutoInput=fitInput(job,item.R);
    end
    function key=fitInput(job,r)
        % Warm-start coefficients are not measurement inputs.
        key=job;
        k=find(strcmp(key.Args(1:2:end),'Previous'),1);
        if ~isempty(k),key.Args(2*k-1:2*k)=[];end
        if job.Index~=5,key.Duration='';end
        if ~ismember(job.Index,variablePeaks),key.PeakCount='';end
        key.ID=r.ID;key.Pair=r.FramePair;key.Cycle=r.Cycle;key.ROI=r.ROI;
    end
    function yes=autoRunning()
        yes=~isempty(background) && isfield(background,'automatic');
    end
    function syncLiveWindows(changed)
        for h=reshape(findall(groot,'Type','figure','Tag','AtomMany'),1,[])
            link=getappdata(h,'LiveOwner');
            if isequal(link,fig),fn=getappdata(h,'SyncData');fn(changed);end
        end
    end
    function autoChanged(changed)
        if nargin==0,changed=[];end
        if autoRunning(),cancelFit();end
        if closing || ~autoFit.Value || activeIdx<1 || isempty(A) || ~isempty(background),return;end
        remember()
        targets=activeIdx;
        if liveBox.Value
            targets=unique([targets find(marked & tracking).' changed(:).'],'stable');
        end
        ids=[];jobs={};inputs={};problems=strings(0,1);dirty=[];
        for id=targets
            it=cache{id};
            if isempty(it),continue;end
            try
                job=fitJob(it);
                if job.Index==5
                    t=str2double(job.Duration);
                    assert(isfinite(t) && t>0,'请填写正数脉冲时间 T。')
                end
                key=fitInput(job,it.R);
                if isfield(it,'AutoInput') && isequaln(it.AutoInput,key)
                    if outdated(it)
                        it.Stale=false;cache{id}=it;dirty(end+1)=id;
                    end
                    continue
                end
                job.Automatic=true;
                ids(end+1)=id;jobs{end+1}=job;inputs{end+1}=key;
            catch err
                problems(end+1)=string(it.Name)+" · "+string(err.message);
            end
            it.Fit=[];it.FitMetric=0;it.Stale=false;it.AutoInput=[];
            cache{id}=it;dirty(end+1)=id;
        end
        if ~isempty(dirty)
            A=cache{activeIdx};refreshLibrary();redraw();syncLiveWindows(dirty)
        end
        if ~isempty(jobs)
            work=atom_task('start',jobs);
            background=struct('task',work,'automatic',true,'jobs',{jobs},'paths',paths(ids),'inputs',{inputs});
            startFitTimer()
            message(sprintf('正在后台自动拟合 %d 组…',numel(ids)),false)
        end
        if ~isempty(problems),message(strjoin(problems," · "),true);end
    end
    function finishAuto(b,fits)
        cancelFit()
        if ~autoFit.Value || closing,return;end
        remember()
        [ok,ids]=ismember(b.paths,paths);changed=[];waiting=strings(0,1);
        for j=find(ok(:)).'
            id=ids(j);it=cache{id};
            if isempty(it) || ~isempty(it.Fit),continue;end
            try,key=fitInput(fitJob(it),it.R);catch,continue;end
            if ~isequaln(key,b.inputs{j}),continue;end
            f=fits{j};
            if isfield(f,'Problem')
                it.AutoInput=key;
                waiting(end+1)=string(it.Name)+" · "+string(f.Problem);
            elseif any(f.Sites.Status=="ok") || f.Mean.Status=="ok"
                job=rmfield(b.jobs{j},'Automatic');
                it=assignFit(it,job,f);
            else
                it.AutoInput=key;
                waiting(end+1)=string(it.Name)+" · "+string(f.Mean.Status);
            end
            cache{id}=it;changed(end+1)=id;
        end
        if isempty(changed),return;end
        if ismember(activeIdx,changed),A=cache{activeIdx};end
        refreshLibrary();redraw();syncLiveWindows(changed)
        if isempty(waiting)
            message(sprintf('后台自动拟合完成，更新 %d 组。',numel(changed)),false)
        else
            message("等待更多数据 · "+strjoin(waiting," / "),false)
        end
    end
    function item=fitted(item)
        job=fitJob(item);localJob=job;
        if refreshing,localJob.Args=[job.Args {'Checkpoint',@checkpoint}];end
        item=assignFit(item,job,atom_fit_worker(localJob));
    end
    function tf=pendingFit()
        tf=~isempty(background);
    end
    function startFit(allMarked)
        requireData()
        assert(isempty(background),'已有后台拟合，请等待完成或先取消。')
        remember()
        if allMarked && any(marked)
            items=chosen();ids=compareOrder();
        else
            ids=activeIdx;items={capture()};
        end
        jobs=cell(size(items));
        for j=1:numel(items),jobs{j}=fitJob(items{j});end
        work=atom_task('start',jobs);
        background=struct('task',work,'jobs',{jobs},'paths',paths(ids),'items',{items});
        startFitTimer()
        message(sprintf('正在后台拟合 %d 组，可从“后台任务”取消。',numel(items)),false)
    end
    function startFitTimer()
        stopBtn.Enable='on';
        bgTimer=timer('Tag','AtomWorkbenchFit','ExecutionMode','fixedSpacing','Period',.25,'BusyMode','drop','TimerFcn',@(~,~)checkFit());
        start(bgTimer)
    end
    function checkFit()
        if closing || isempty(background) || busy || ~isgraphics(fig),return;end
        busy=true;release=onCleanup(@unlockRefresh);
        try
            b=background;fits=atom_task('poll',b.task);
            if isempty(fits),return;end
            if isfield(b,'automatic'),finishAuto(b,fits);return;end
            [ok,ids]=ismember(b.paths,paths);
            assert(all(ok),'数据集已移除，未写入后台结果。')
            remember()
            for ii=1:numel(ids)
                it=cache{ids(ii)};
                assert(isequaln(it.R.ID,b.items{ii}.R.ID) && isequaln(it.R.Groups,b.items{ii}.R.Groups) && ...
                    isequaln(it.Fit,b.items{ii}.Fit) && isequaln(fitJob(it),b.jobs{ii}),...
                    '实验数据、拟合或配置已更改，已丢弃这批后台结果。')
            end
            for ii=1:numel(ids)
                id=ids(ii);cache{id}=assignFit(cache{id},b.jobs{ii},fits{ii});
                if id==activeIdx,A=cache{id};end
            end
            cancelFit();refreshLibrary();redraw()
            message(sprintf('后台拟合完成，已更新 %d 组。',numel(ids)),false)
        catch err
            cancelFit();message(err.message,true)
        end
    end
    function cancelFit()
        if isempty(background),return;end
        task=background.task;background=[];
        disposeTimer(bgTimer)
        bgTimer=[];atom_task('cancel',task);
        if ~closing && isgraphics(fig) && strcmp(fig.BeingDeleted,'off')
            stopBtn.Enable='off';message('后台任务已停止。',false)
        end
    end
    function stopExport()
        exportStop=true;
    end
    function batchDialog()
        requireData()
        [kind,ok]=listdlg('ListString',{'当前页各图及组合图','当前实验全部点位分页','已加入比较的实验分别出图'},...
            'PromptString','批量出图','SelectionMode','single','ListSize',[295 90]);
        if ~ok,return;end
        fmts={'png','pdf','svg','tif'};
        [fmt,ok]=listdlg('ListString',fmts,'SelectionMode','single','PromptString','图片格式');
        if ~ok,return;end
        dest=uigetdir(pwd,'选择保存位置');if isequal(dest,0),return;end
        batchFigures(dest,kind,fmts{fmt})
    end
    function dest=batchFigures(root,kind,fmt)
        requireData()
        exportStop=false;dest=tempname(root);[~,suffix]=fileparts(dest);
        dest=fullfile(root,['AtomFigures_' datestr(now,'yyyymmdd_HHMMSS') '_' suffix(end-4:end)]);mkdir(dest)
        if kind==1
            if view==6 && ~isempty(distHandle),targets=distHandle.Axes;else,targets=[ax1 ax2 axRes];end
            valid=arrayfun(@(a)strcmp(a.Visible,'on') && ~isempty(a.Children),targets);
            targets=targets(valid);assert(~isempty(targets),'没有可导出的图。')
            for ii=1:numel(targets)
                if stopping(),break;end
                atom_plot_tools('save',targets(ii),fullfile(dest,sprintf('plot_%02d.%s',ii,fmt)))
            end
            if numel(targets)>1 && ~stopping(),atom_figure_batch('combine',targets,dest,fmt,[],[],[],[]);end
        else
            if kind==2,items={capture()};else,items=chosen();end
            for ii=1:numel(items)
                if stopping(),break;end
                it=items{ii};y=measure(it.R,metric.Value);fit=[];
                if ~outdated(it) && it.FitMetric==metric.Value && ~isempty(it.Fit) && ~isfield(it.Fit,'BinEdges'),fit=it.Fit;end
                info=struct('X',it.R.X,'Y',y,'ID',it.R.ID,'Fit',fit,'Name',it.Name,'XLabel',it.Label,...
                    'YLabel',metricName(it.R,metric.Value),'Group',ii);
                atom_figure_batch('sites',ax1,dest,fmt,info,kind,@stopping,fig)
            end
        end
        if exportStop,message(['已停止，已生成的图片保留在 ' dest],false);else,message(['已导出至 ' dest],false);end
        function tf=stopping()
            drawnow
            tf=exportStop || ~isgraphics(fig);
        end
    end
    function fitMarked()
        requireData()
        if ~any(marked)
            if view~=6,view=5;end;fitNow();return
        end
        batch=chosen();ids=compareOrder();
        for jj=1:numel(batch)
            message(sprintf('拟合 %d/%d  ·  %s',jj,numel(batch),batch{jj}.Name),false)
            batch{jj}=fitted(batch{jj});
        end
        for jj=1:numel(batch)
            cache{ids(jj)}=batch{jj};
            if ids(jj)==activeIdx,A=batch{jj};end
        end
        refreshLibrary();if view~=6,view=5;end;redraw()
        message(sprintf('已拟合 %d 组  ·  %s',numel(batch),models{model.Value}),false)
    end
    function parameterPage()
        if any(marked),sets=chosen();else,sets={capture()};end
        sets=comparisonCopies(sets);
        total=numel(sets);ready=false(1,total);keys={};
        paramSelect.Value=1;paramSelect.String={'拟合后选择参数'};paramSelect.UserData={};
        nameLab.String=sprintf('参数比较   /   %d 组',total);
        details.String=sprintf('%s    ·    周期 %d    ·    按点位 ID 对齐',metricName(sets{1}.R,metric.Value),sets{1}.R.Cycle);
        for jj=1:total
            it=sets{jj};
            if isempty(it.Fit) || it.FitMetric~=metric.Value,continue;end
            cols=parameterKeys(it.Fit);
            keys=unique([keys cols],'stable');
            ready(jj)=true;
        end
        paramInfo.String=sprintf('当前指标已拟合 %d / %d 组',nnz(ready),total);
        if ~any(ready)
            note(ax1,'请选择拟合模型，点击“拟合所选”。')
            return
        end
        if isempty(keys)
            note(ax1,'当前没有可比较的数值参数。')
            return
        end
        choice=find(strcmp(keys,lastKey),1);
        if isempty(choice),choice=1;unit.String='';end
        lastKey=keys{choice};key=lastKey;
        hasKey=ready;
        for jj=find(ready),hasKey(jj)=ismember(key,sets{jj}.Fit.Sites.Properties.VariableNames);end
        paramInfo.String=sprintf('含此参数 %d / %d 组',nnz(hasKey),total);
        paramSelect.String=cellfun(@parameterLabel,keys,'UniformOutput',false);
        paramSelect.UserData=keys;paramSelect.Value=choice;paramSelect.Enable='on';
        ax1.Visible='on';hold(ax1,'on')
        cc=lines(max(7,total));if total>7,cc=hsv(total)*.8;end
        symbols='os^dv><ph';combined=table();plotted=0;
        for jj=find(ready)
            it=sets{jj};t=siteValues(it,key);
            tag=sprintf('%d  %s',jj,displayName(it));
            if any(t.Valid)
                plotParameter(t,cc(jj,:),tag,symbols(1+mod(jj-1,numel(symbols))),key,total)
                plotted=plotted+1;
            end
            t.FitStale=repmat(outdated(it),height(t),1);t.Dataset=repmat(string(tag),height(t),1);
            t.Model=repmat(string(it.Fit.Model),height(t),1);
            t.Folder=repmat(string(it.R.Root),height(t),1);
            t.Unit=repmat(string(unit.String),height(t),1);t.Note=repmat(noteFor(it),height(t),1);
            t.Properties.VariableNames{2}=key;
            combined=[combined;movevars(t,'Dataset','Before',1)];
        end
        if strcmp(key,'Derived')
            combined.Expression=repmat(string(deriveExpr),height(combined),1);
            details.String=['派生参数   ' deriveExpr];
        end
        if plotted>0
            legend(ax1,'Location','best','Interpreter','none','Box','off','FontSize',8,'NumColumns',max(1,ceil(plotted/5)))
            yl=parameterLabel(key);
            if ~isempty(strtrim(unit.String)),yl=[yl ' (' unit.String ')'];end
            finishAxes(ax1,yl,'Atom site ID')
            ids=unique(combined.ID);if numel(ids)<=30,ax1.XTick=ids(:).';end
        else
            note(ax1,'没有有效点位，请检查表中的拟合状态。')
        end
        hint.String=sprintf('显示 %d 组有效曲线   ·   误差棒为拟合标准误   ·   详细统计见“参数分布”',plotted);
        if ~all(ready)
            hint.String=sprintf('%d 组尚未拟合当前指标，未纳入图表和导出。点击“拟合所选”更新全部。',nnz(~ready));
        elseif ~all(hasKey)
            hint.String=sprintf('%d 组没有 %s，表中标记缺失，不绘制缺失组。请核对模型和单位。',nnz(~hasKey),key);
        elseif numel(unique(combined.Model))>1
            hint.String='各组模型不同，请确认所选参数的物理定义和单位一致。';
        end
        showTable(combined)
    end
    function plotParameter(t,c,txt,m,key,total)
        y=t.Value; y(~t.Valid)=NaN;
        good=nnz(t.Valid);
        if strcmp(key,'Phase')
            z=mean(exp(1i*y(t.Valid)));
            stats=sprintf('圆均值 %.4g rad    圆标准差 %.4g rad',angle(z),sqrt(max(0,-2*log(abs(z)))));
        else
            mu=mean(y,'omitnan'); sigma=std(y,0,'omitnan');
            stats=sprintf('均值 %.5g    标准差 %.4g',mu,sigma);
            if good>1 && abs(mu)>eps && ~ismember(key,{'R2','RMSE'})
                stats=[stats sprintf('    相对标准差 %.2f%%',100*sigma/abs(mu))];
            end
        end
        name=sprintf('%s    %s    (%d/%d)',txt,stats,good,height(t));
        if total>2,name=txt;end
        e=t.SE;e(~isfinite(e))=0;
        errorbar(ax1,t.ID,y,e,'Color',c,'Marker',m,'MarkerSize',4,...
            'LineWidth',1.2,'CapSize',4,'DisplayName',name)
    end
    function chooseParameter()
        keys=paramSelect.UserData;
        lastKey=keys{paramSelect.Value};unit.String='';
        if strcmp(lastKey,'Phase'),unit.String='rad';end
        redraw()
    end
    function M=multiWindow(initial)
        if nargin==0 && any(marked),initial=chosen();end
        if ~exist('initial','var'),initial={};end
        items={}; dataOut=table();
        win=figure('Name','多文件夹比较','NumberTitle','off','Color',bg,'ToolBar','none',...
            'MenuBar','none','Position',[75 90 1100 685],'DefaultUicontrolFontName',font,...
            'DefaultUicontrolFontSize',10,'DefaultAxesFontName',font,'Visible','off');
        movegui(win,'center')
        win.UserData=addlistener(fig,'ObjectBeingDestroyed',@(~,~)delete(win));
        addBtn=button(win,'添加实验',@addFolder,blue);
        matBtn=button(win,'添加快照',@addMat,bg);
        removeBtn=button(win,'移除所选',@remove,bg);
        fitAll=button(win,'全部拟合',@fitItems,teal);
        writeBtn=button(win,'导出 CSV',@writeData,bg);
        saveBtn2=button(win,'保存合集',@saveSet,bg);
        list=uicontrol(win,'Style','listbox','String',{},'FontName',font,'BackgroundColor',paper);
        mode=pop(win,{'扫描曲线'},@paint);
        pick=pop(win,{'逐点平均'},@paint);
        settings=label(win,'',9,muted);
        note2=label(win,'',9,muted);
        graph=axes('Parent',win,'Units','pixels','Color',paper);
        rows2=uitable(win,'Units','pixels','RowName',[],'FontName',font,'FontSize',9);
        win.SizeChangedFcn=@(~,~)resizeMany();
        resizeMany()
        if isempty(initial)
            if ~isempty(A),appendItem(capture());end

        else
            items=initial;
        end
        list.Callback=@(~,~)guard(@showDetail);
        list.TooltipString='点击在主窗口查看该数据集';
        useSelection=button(win,'使用主窗口选择',@replaceSelection,bg);
        useSelection.Position=[14 42 202 30];
        style=button(win,'样式',@editStyle,bg);style.Position=[14 78 62 29];
        visibility=button(win,'显隐',@hideItem,bg);visibility.Position=[83 78 62 29];
        summaryBtn=button(win,'分布',@summaryPlot,blue);summaryBtn.Position=[152 78 64 29];
        graphOut=button(win,'导出图',@()saveAxes(graph),bg);graphOut.Position=[14 113 202 28];
        syncMany()
        win.Tag='AtomMany';setappdata(win,'LiveOwner',fig);setappdata(win,'SyncData',@syncUpdates);setappdata(win,'UpdateLabels',@updateLabels)
        win.Visible='on';
        M=struct('Figure',win,'add',@addPath,'fit',@fitItems,'mode',mode,'pick',pick,...
            'draw',@paint,'table',@multiTable,'save',@storeSet);
        function resizeMany()
            sz=win.Position; ww=max(920,sz(3));hh=max(580,sz(4));
            if any([ww hh]~=sz(3:4)),win.Position=[sz(1:2) ww hh];end
            buttons=[addBtn matBtn removeBtn fitAll writeBtn saveBtn2];
            for jj=1:6,buttons(jj).Position=[14+104*(jj-1) hh-45 98 31];end
            mode.Position=[644 hh-46 165 31];pick.Position=[816 hh-46 ww-830 31];
            settings.Position=[15 hh-80 ww-28 24];
            list.Position=[14 149 202 hh-234];
            rows2.Position=[230 42 ww-244 round(hh*.26)];
            graph.Position=[310 round(hh*.26)+108 ww-350 round(hh*.74)-213];
            note2.Position=[15 6 ww-25 23];
        end
        function summaryPlot()
            if isempty(items),return;end
            if isempty(A),showDetail();end
            distOverride=items;changeView(6);figure(fig)
        end
        function editStyle()
            if isempty(items),return;end
            ix=list.Value;
            answ=inputdlg('显示名称','曲线设置',1,{items{ix}.Name});
            if isempty(answ),return;end
            cc=uisetcolor([.04 .4 .8],'选择曲线颜色');
            if numel(cc)==3,items{ix}.Color=cc;end
            items{ix}.Name=answ{1};syncMany();list.Value=ix;
        end
        function hideItem()
            if isempty(items),return;end
            ix=list.Value;
            items{ix}.Hidden=~(isfield(items{ix},'Hidden') && items{ix}.Hidden);
            tags=list.String;tags{ix}=sprintf('%d  %s',ix,displayName(items{ix}));
            if items{ix}.Hidden,tags{ix}=['[隐藏] ' tags{ix}];end
            list.String=tags;paint()
        end
        function updateLabels()
            for k2=1:numel(items),items{k2}.Note=noteFor(items{k2});end
            old=mode.Value;oldPick=pick.Value;oldRow=list.Value;
            syncMany();mode.Value=min(numel(mode.String),old);pick.Value=min(numel(pick.String),oldPick);list.Value=oldRow;paint()
        end
        function syncUpdates(changed)
            updated=false;
            for j=1:numel(items)
                if ~isfield(items{j},'LibraryPath'),continue;end
                id=find(strcmpi(paths,items{j}.LibraryPath),1);
                if isempty(id) || ~ismember(id,changed),continue;end
                next=cache{id};next.Name=items{j}.Name;
                for prop={'Color','Hidden'}
                    if isfield(items{j},prop{1}),next.(prop{1})=items{j}.(prop{1});end
                end
                items{j}=next;updated=true;
            end
            if updated
                oldMode=mode.String{mode.Value};oldPick=pick.Value;oldRow=list.Value;
                syncMany()
                j=find(strcmp(mode.String,oldMode),1);if ~isempty(j),mode.Value=j;end
                list.Value=oldRow;pick.Value=min(oldPick,numel(pick.String));paint()
            end
        end
        function replaceSelection()
            items=chosen();syncMany()
        end
        function showDetail()
            if isempty(items),return;end
            it=items{list.Value};
            if isfield(it,'LibraryPath'),p=it.LibraryPath;else,p=it.R.Root;end
            index=register(p);
            remember()
            if isempty(cache{index})
                it.CycleText=num2str(it.R.Cycle);it.PairText=num2str(it.R.FramePair);
                it.LibraryPath=paths(index);cache{index}=it;
            end
            refreshLibrary()
            selectData(index);figure(fig)
        end
        function appendItem(item)
            if ~isempty(items)
                r0=items{1}.R;
                assert(isequal(r0.FramePair,item.R.FramePair) && r0.Cycle==item.R.Cycle,...
                    '帧对或周期不同，请统一读取设置。')
            end
            if isfield(item,'LibraryPath')
                for jj=1:numel(items)
                    if isfield(items{jj},'LibraryPath') && strcmpi(items{jj}.LibraryPath,item.LibraryPath)
                        items{jj}=item;return
                    end
                end
            end
            items{end+1}=item;
        end
        function addPath(path)
            if isfile(path) && endsWith(lower(string(path)),'.mat') && ismember('collection',who('-file',char(path)))
                saved=load(path,'collection','metricId','axisText');
                items=saved.collection;
                metric.Value=saved.metricId;xlab.String=saved.axisText;
            else
                index=register(path);
                appendItem(fetch(index));
            end
            syncMany()
        end
        function addFolder()
            d=uigetdir(pwd,'选择要追加的实验文件夹');
            if ~isequal(d,0),addPath(d);end
        end
        function addMat()
            [f,d]=uigetfile('*.mat','添加快照或恢复合集（替换当前列表）','MultiSelect','on');
            if isequal(f,0),return;end
            files=string(f);
            for jj=1:numel(files),addPath(fullfile(d,files(jj)));end
        end
        function remove()
            if isempty(items),return;end
            items(list.Value)=[];
            syncMany()
        end
        function fitItems()
            copy=items;
            for jj=1:numel(copy)
                note2.String=sprintf('正在拟合第 %d / %d 组',jj,numel(copy));drawnow nocallbacks
                copy{jj}=fitted(copy{jj});
            end
            items=copy;
            remember()
            for jj=1:numel(items)
                it=items{jj};
                if ~isfield(it,'LibraryPath'),continue;end
                index=find(strcmpi(paths,it.LibraryPath),1);
                if isempty(index) || isempty(cache{index}) || ~isequaln(cache{index}.R,it.R),continue;end
                cache{index}.Stale=false;cache{index}.Fit=it.Fit;cache{index}.FitMetric=it.FitMetric;
                cache{index}.Model=it.Model;cache{index}.PeakCount=it.PeakCount;cache{index}.Duration=it.Duration;
                if index==activeIdx,A=cache{index};redraw();end
            end
            syncMany()
        end
        function syncMany()
            tags={};ids=[];keys={};
            for jj=1:numel(items)
                it=items{jj};
                tags{jj}=sprintf('%d   %s',jj,displayName(it));
                if isfield(it,'Hidden') && it.Hidden,tags{jj}=['[隐藏] ' tags{jj}];end
                if jj==1,ids=it.R.ID(:);else,ids=intersect(ids,it.R.ID(:),'stable');end
                available={};
                if ~isempty(it.Fit) && it.FitMetric==metric.Value,available=parameterKeys(it.Fit);end
                keys=unique([keys available],'stable');
            end
            list.Value=1;list.String=tags;
            mode.Value=1;mode.UserData=keys;
            mode.String=[{'扫描曲线'} cellfun(@parameterLabel,reshape(keys,1,[]),'UniformOutput',false)];
            pick.Value=1;pick.UserData=ids;pick.String=[{'逐点平均'};cellstr(compose('ID %d',ids))];
            paint()
        end
        function paint()
            legend(graph,'off');atom_plot_tools('release',graph);cla(graph,'reset');hold(graph,'on')
            graph.Color=paper;graph.FontName=font;
            dataOut=table();rows2.Data={};rows2.ColumnName={};
            settings.String='读取、指标、横轴及拟合模型跟随主窗口。修改后点击全部拟合。';
            note2.String='可依次添加多个实验目录，或多选 MAT 快照。';
            if isempty(items),return;end
            settings.String=[settings.String '    ' metricName(items{1}.R,metric.Value) '    ' models{model.Value}];
            colors2=lines(max(7,numel(items)));
            if numel(items)>7,colors2=hsv(numel(items))*.8;end
            scanMode=mode.Value==1;
            pick.Enable=onoff(scanMode);
            if scanMode
                xl=xlab.String;yl=metricName(items{1}.R,metric.Value);
            else
                key=mode.UserData{mode.Value-1};xl='Atom site ID';yl=parameterLabel(key);
            end
            for jj=1:numel(items)
                it=items{jj};r=it.R;cc=colors2(jj,:);
                if isfield(it,'Hidden') && it.Hidden,continue;end
                if isfield(it,'Color'),cc=it.Color;end
                tag=sprintf('%d   %s',jj,displayName(it));
                if scanMode
                    ix=1;
                    if pick.Value>1,ix=1+find(r.ID==pick.UserData(pick.Value-1),1);end
                    xx=r.X(:);yy=traceData(measure(r,metric.Value),ix);
                    plot(graph,xx,yy,'o-','Color',cc,'DisplayName',tag)
                    if ~isempty(it.Fit) && it.FitMetric==metric.Value && ~isfield(it.Fit,'BinEdges')
                        plot(graph,it.Fit.FitX,it.Fit.FitY(:,fitColumn(it.Fit,ix)),'Color',cc,'LineWidth',1.6,'HandleVisibility','off')
                    end
                    t2=table(xx,yy,'VariableNames',{'VarList','Value'});
                else
                    if isempty(it.Fit) || it.FitMetric~=metric.Value,continue;end
                    t2=siteValues(it,key); yy=t2.Value;yy(~t2.Valid)=NaN;
                    ee=t2.SE;ee(~isfinite(ee))=0;
                    if any(t2.Valid),errorbar(graph,t2.ID,yy,ee,'o-','Color',cc,'DisplayName',tag,'LineWidth',1.2);end
                    t2.Properties.VariableNames{2}=key;
                end
                t2.FitStale=repmat(outdated(it),height(t2),1);t2.Dataset=repmat(string(tag),height(t2),1);
                t2.Folder=repmat(string(r.Root),height(t2),1);t2.Note=repmat(noteFor(it),height(t2),1);
                dataOut=[dataOut;movevars(t2,'Dataset','Before',1)];
            end
            if isempty(dataOut),note2.String='全部曲线已隐藏';return;end
            finishAxes(graph,yl,xl);legend(graph,'Location','best','Interpreter','none','FontSize',9)
            atom_plot_tools('attach',graph,'MultiGraph');
            rows2.ColumnName=dataOut.Properties.VariableNames;
            cells2=table2cell(dataOut);
            for jj=1:numel(cells2),if isstring(cells2{jj}),cells2{jj}=char(cells2{jj});end,end
            rows2.Data=cells2;
            note2.String=sprintf('%d 组数据   ·   扫描保留各自横轴，参数按原始 ID 显示。请核对单位、点序及模型定义。',numel(items));
        end
        function result2=multiTable()
            result2=dataOut;
        end
        function writeData()
            if isempty(dataOut),return;end
            [f,d]=uiputfile('*.csv','导出多组比较','comparison.csv');
            if ~isequal(f,0),writetable(dataOut,fullfile(d,f),'Encoding','UTF-8');end
        end
        function storeSet(path)
            collection=items;metricId=metric.Value;axisText=xlab.String;
            save(char(path),'collection','metricId','axisText','-v7.3')
        end
        function saveSet()
            [f,d]=uiputfile('*.mat','保存多组分析','collection.mat');
            if ~isequal(f,0),storeSet(fullfile(d,f));end
        end
    end

    function showTable(t)
        currentTable=t;
        c=table2cell(t);
        for jj=1:numel(c)
            if isstring(c{jj}),c{jj}=char(c{jj});end
        end
        gridTable.FontSize=9;gridTable.Data=c;gridTable.ColumnName=t.Properties.VariableNames;
        gridTable.ColumnWidth=repmat({92},1,width(t));if view==5 && width(t)==11,gridTable.ColumnWidth={134 44 105 90 84 60 72 160 96 56 260};end
        gridTable.Visible='on';
    end
    function note(ax,txt)
        text(ax,.5,.5,txt,'Units','normalized','HorizontalAlignment','center','Color',muted,'FontSize',11)
    end
end

function tf=outdated(it)
tf=~isempty(it) && ~isempty(it.Fit) && isfield(it,'Stale') && it.Stale;
end

function val=onoff(tf)
if tf,val='on';else,val='off';end
end

function z=measure(R,id)
switch id
    case 1,z=R.P_1_2;
    case 2,z=R.P1;
    case 3,z=R.P2;
    case 6,z=R.P2-R.P1;
    case 7,z=measure(R,5)-measure(R,4);
    case 8,z=measure(R,5)./measure(R,4);z(~isfinite(z))=NaN;
    otherwise
        z=nan(numel(R.Groups),numel(R.ID));
        for k=1:numel(R.Groups)
            g=R.Groups(k);
            sel=g.Frame==R.FramePair(id-3);
            if ~isempty(g.Counts) && any(sel),z(k,:)=mean(g.Counts(sel,:),1,'omitnan');end
        end
end
end

function [c,f]=countData(R,id)
f=R.FramePair(1+ismember(id,[3 5]));
c=vertcat(R.Groups.Counts);
if ~isempty(c), c=c(vertcat(R.Groups.Frame)==f,:); end
end

function name=metricName(R,id)
if id>=6
    labels={'占据率差 (百分点)','平均积分差','平均积分比'};name=labels{id-5};
elseif id==1
    name=sprintf('F%d → F%d  存活率 (%%)',R.FramePair);
elseif id<=3
    name=sprintf('F%d  占据率 (%%)',R.FramePair(id-1));
else
    name=sprintf('F%d  平均 count',R.FramePair(id-3));
end
end

function [v,name]=traceData(y,id)
if id==1
    v=mean(y,2,'omitnan'); name='逐点平均';
else
    v=y(:,id-1); name=sprintf('ID %d',id-2);
end
end

function idx=fitColumn(F,id)
if id==1,idx=size(F.FitY,2);else,idx=id-1;end
end

function txt=fitText(F,col)
r=F.Summary(col,:);
v=r.Properties.VariableNames;
txt=sprintf('%s  ·  %s  ·  R² %.4f',char(F.Model),char(r.Status),r.R2);
keys={'Center','FWHM','Frequency','RabiFrequency','Tau'};
if ismember('Center1',v),keys={'Center1','Center2','Spacing1'};end
for name=keys
    key=name{1};
    if ismember(key,v)
        txt=[txt sprintf('  ·  %s %.6g ± %.3g',key,r.(key),r.([key 'SE']))]; %#ok<AGROW>
    end
end
end

function finishAxes(ax,yl,xl)
ax.Box='on';ax.GridAlpha=.14;grid(ax,'on')
ylabel(ax,yl,'Interpreter','none')
xlabel(ax,xl,'Interpreter','none')
end

function cm=colors(id)
switch id
    case 1
        anchors=[68 1 84;71 44 122;59 82 139;44 113 142;33 145 140;40 174 128;94 201 98;173 220 48;253 231 37]/255;
        cm=interp1(0:8,anchors,linspace(0,8,256));
    case 2,cm=parula(256);
    case 3,cm=turbo(256);
    case 4,cm=gray(256);
    case 5,cm=hot(256);
end
end

function keys=parameterKeys(fit)
keys=atom_parameter_keys(fit.Sites);
end

function label=parameterLabel(key)
names=struct('Derived','派生参数','Mu','泊松均值','Sigma','标准差','Center','中心位置','FWHM','半高全宽','Frequency','振荡频率','Tau','时间常数',...
    'RabiFrequency','Rabi 频率','Phase','相位','Rate','速率','Period','周期',...
    'PiTime','π 脉冲时间','HalfPiTime','π/2 脉冲时间','Mu1','第一峰均值','Mu2','第二峰均值',...
    'Sigma1','低峰标准差','Sigma2','高峰标准差','Weight1','低峰权重','Weight2','高峰权重',...
    'Amplitude','振幅','Offset','背景','R2','拟合优度','RMSE','均方根误差');
if isfield(names,key)
    label=[names.(key) '  /  ' key];
else
    names.Spacing='相邻峰间距';
    base=regexprep(key,'[0-9]+$','');
    if endsWith(key,'SE')
        label=['标准误  /  ' key];
    elseif isfield(names,base)
        label=[names.(base) '  /  ' key];
    else
        label=key;
    end
end
end

function t=siteValues(s,key)
q=s.Fit.Sites;
exists=ismember(key,q.Properties.VariableNames);
if exists,v=q.(key);else,v=nan(height(q),1);end
err=nan(size(v));
if ismember([key 'SE'],q.Properties.VariableNames)
    err=q.([key 'SE']);
elseif exists && ismember(key,{'Period','PiTime','HalfPiTime'})
    if ismember('Frequency',q.Properties.VariableNames),freq='Frequency';else,freq='RabiFrequency';end
    if ismember([freq 'SE'],q.Properties.VariableNames),err=abs(v).*q.([freq 'SE'])./q.(freq);end
end
ok=q.Status=="ok" & isfinite(v);
t=table(s.R.ID(:),v,err,q.R2,ok,'VariableNames',{'ID','Value','SE','FitR2','Valid'});
t.Quality=q.Status;t.Reason=repmat("",height(q),1);
if ismember('Quality',q.Properties.VariableNames),t.Quality=q.Quality;t.Reason=q.Reason;end
if ~exists,t.Quality(:)="缺少参数";t.Reason(:)="该模型不含 "+string(key);end
end

function v=numberList(txt,allow)
v=[];if isempty(strtrim(txt)),return;end
tokens=regexp(strtrim(txt),'[ ,，]+','split');
v=str2double(tokens);
assert(all(isfinite(v) | (nargin>1 & strcmpi(tokens,'NaN'))),'请输入空格或逗号分隔的数值。')
end

function rows=mapRows(id)
rows=double(id);
if any(diff(rows)~=1),rows=1:numel(rows);end
end

function item=originalFullRate(item)
% Repair historical F2 summaries from pre-gate shots, including cached projects.
if ~isfield(item.R,'ProSucc') || item.R.FramePair(1)~=2,return;end
raw=item.R;if isfield(item,'Original'),raw=item.Original;end
ids=item.R.ID;
if isfield(item,'Filter')
    if ~isfield(item.R,'AtomGate') && any(~cellfun(@isempty,item.Filter([1 3]))),return;end
    ids=setdiff(ids,numberList(item.Filter{2}));
end
if isempty(ids),return;end
cols=ismember(raw.ID,ids);
for j=1:numel(raw.Groups)
    g=raw.Groups(j);
    item.R.ProSucc(j)=100*nnz(all(g.Bits(g.Frame==2,cols)==1,2))/numel(unique(g.Shot));
end
item.R.Summary.FullArrayPct=item.R.ProSucc(:);
end

function item=filterItem(item,values)
if isfield(item,'AutoInput'),item=rmfield(item,'AutoInput');end
if ~isfield(item,'Original'),item.Original=item.R;end
item.Stale=false;
if numel(values)>=4 || (isfield(item,'Filter') && numel(item.Filter)>=4)
    item.Site=1;item.TargetIDs=[];
end
if all(cellfun(@isempty,values))
    item.R=item.Original;item=rmfield(item,'Original');
    if isfield(item,'Filter'),item=rmfield(item,'Filter');end
    item.Fit=[];item.FitMetric=0;item=originalFullRate(item);return
end
r=item.Original;
x=numberList(values{1});id=numberList(values{2});shots=numberList(values{3});
assert(all(ismember(id,r.ID)) && all(shots>0 & shots==fix(shots)),'无效的点位或 shot')
if numel(values)>=4 && ~isempty(values{4})
    ids=numberList(values{4});
    assert(~isempty(ids) && all(ismember(ids,r.ID)),'原数据缺少指定的分析点位，请检查 ID。')
    keep=ismember(r.ID,ids);
    for name={'ROI','ROI0','Threshold','ThresholdStatus'}
        k=name{1};
        if isfield(r,k) && ~isempty(r.(k))
            assert(size(r.(k),1)==numel(r.ID),'点位与 %s 行数不匹配。',k)
            r.(k)=r.(k)(keep,:);
        end
    end
    for name={'P1','P2','P_1_2','F1ToF2','F2ToF3','MeanCount','CountSEM','Loading'}
        k=name{1};
        if isfield(r,k),r.(k)=r.(k)(:,keep,:);end
    end
    for j=1:numel(r.Groups)
        for name={'Bits','Counts','SiteLoading'}
            k=name{1};
            if isfield(r.Groups,k) && size(r.Groups(j).(k),2)==numel(keep)
                r.Groups(j).(k)=r.Groups(j).(k)(:,keep);
            end
        end
    end
    r.ID=r.ID(keep);
end
hide=ismember(r.ID,id);
gated=numel(values)>=5 && ~isempty(values{5});
if gated
    cfg=values{5};
    assert(isscalar(cfg.Base) && isscalar(cfg.Target) && ismember(cfg.Base,1:r.Cycle) && ...
        ismember(cfg.Target,1:r.Cycle) && cfg.Target>cfg.Base,'请输入有效的基准帧和更晚的目标帧。')
    assert(ismember(string(cfg.Scope),["all","sites"]),'计数范围应为 all 或 sites。')
    if strcmpi(string(cfg.Count),"filled")
        cfg.Scope='sites';goal=repmat(nnz(~hide),numel(r.X),1);
    elseif strcmpi(string(cfg.Count),"varlist")
        goal=r.X(:);
    else
        assert(isnumeric(cfg.Count) && isscalar(cfg.Count),'原子数应为非负整数或 varlist。')
        goal=repmat(cfg.Count,numel(r.X),1);
    end
    assert(all(isfinite(goal) & goal>=0 & goal==fix(goal)),'原子数和用作原子数的 VarList 值必须是非负整数。')
    r.FramePair=[cfg.Base cfg.Target];r.AtomGate=cfg;
    r.MatchedShots=zeros(numel(r.X),1);totalShots=r.MatchedShots;
    L=r.Cycle-cfg.Base;data=nan(numel(goal)*L,10+numel(r.ID));
end
general=isfield(r,'MeanCount');
% Older image-scan snapshots have no paired arrays. Add fields to all
% elements before assigning any individual group back into the array.
if ~isfield(r.Groups,'IS_1'),[r.Groups.IS_1]=deal([]);end
if ~isfield(r.Groups,'IS_2'),[r.Groups.IS_2]=deal([]);end
for j=1:numel(r.Groups)
    g=r.Groups(j);skip=ismember(g.Shot,shots);
    if ismember(r.X(j),x),skip(:)=true;end
    if gated
        baseRows=g.Frame==cfg.Base & ~skip;
        if strcmp(cfg.Scope,'sites')
            b=g.Bits(baseRows,~hide);
        else
            b=item.Original.Groups(j).Bits(baseRows,:);
        end
        assert(size(b,2)>0,'没有可用于计数的点位。')
        valid=all(isfinite(b),2);
        baseShots=g.Shot(baseRows);
        accepted=baseShots(valid & sum(b,2)==goal(j));
        totalShots(j)=nnz(valid);r.MatchedShots(j)=numel(accepted);
        skip=skip | ~ismember(g.Shot,accepted);
    end
    g.Bits=double(g.Bits);g.Bits(skip,:)=NaN;g.Bits(:,hide)=NaN;
    if ~isempty(g.Counts)
        g.Counts=double(g.Counts);g.Counts(skip,:)=NaN;g.Counts(:,hide)=NaN;
    end
    for k=1:r.Cycle
        use=g.Frame==k & ~skip;
        n=nnz(use);r.FrameSamples(j,k)=n;
        loading=100*mean(g.Bits(use,:),1,'omitnan');
        if general
            r.Loading(j,:,k)=loading;
            r.MeanCount(j,:,k)=mean(g.Counts(use,:),1,'omitnan');
            r.CountSEM(j,:,k)=NaN;
            if n>1,r.CountSEM(j,:,k)=std(g.Counts(use,:),0,1,'omitnan')/sqrt(n);end
        else
            g.SiteLoading(k,:)=loading;
            r.FrameLoading(j,k)=mean(loading,'omitnan');
        end
    end
    a=find(g.Frame==r.FramePair(1));b=find(g.Frame==r.FramePair(2));
    r.P1(j,:)=100*mean(g.Bits(a,:),1,'omitnan');
    r.P2(j,:)=100*mean(g.Bits(b,:),1,'omitnan');
    [~,ia,ib]=intersect(g.Shot(a),g.Shot(b));
    g.IS_1=g.Bits(a(ia),:).';g.IS_2=g.Bits(b(ib),:).';
    r.Pairs(j)=nnz(~skip(a(ia)));
    if general && r.Cycle==1,r.Pairs(j)=0;end
    if r.Cycle>1
        r.P_1_2(j,:)=filteredRate(g,r.FramePair(1),r.FramePair(2));
    end
    if gated
        for offset=1:L
            frame=cfg.Base+offset;
            [rate,den,num,nPairs]=filteredRate(g,cfg.Base,frame);
            data((j-1)*L+offset,:)=[r.X(j) goal(j) cfg.Base frame totalShots(j) r.MatchedShots(j) ...
                nPairs sum(den) sum(num) 100*sum(num)/sum(den) rate];
        end
    end
    if ~general
        g.IS_0=g.Bits(g.Frame==1,:).';
        if ~isempty(g.Counts)
            g.COUNT1=g.Counts(a,:).';g.COUNT2=g.Counts(b,:).';
        end
        if r.Cycle>=2,r.F1ToF2(j,:)=filteredRate(g,1,2);end
        if r.Cycle>=3,r.F2ToF3(j,:)=filteredRate(g,2,3);end
        if gated
            raw=item.Original.Groups(j);
            first=raw.Bits(raw.Frame==cfg.Base,ismember(item.Original.ID,r.ID(~hide)));
        else
            first=g.Bits(a(~skip(a)),~hide);
        end
        r.ProSucc(j)=NaN;
        if (gated || (r.FramePair(1)==2 && isempty(x) && isempty(shots))) && size(first,2)>0
            r.ProSucc(j)=100*nnz(all(first==1,2))/numel(unique(g.Shot));
        elseif ~isempty(first) && all(isfinite(first),'all')
            r.ProSucc(j)=100*mean(all(first,2));
        end
    end
    r.Groups(j)=g;
end
r.Summary.FramesPerPhase=r.FrameSamples;
if gated
    r.Summary.BaseShots=totalShots;r.Summary.MatchedShots=r.MatchedShots;
    r.Retention=array2table(data,'VariableNames',[{'VarList','TargetCount','BaseFrame','Frame','BaseShots',...
        'MatchedShots','PairedShots','InitialAtoms','RetainedAtoms','SurvivalPct'} cellstr("ID"+r.ID(:).')]);
    r.Retention.CountScope=repmat(string(cfg.Scope),height(r.Retention),1);
    r.Retention.MatchPct=100*r.Retention.MatchedShots./r.Retention.BaseShots;
end
if general
    dims=[numel(r.Groups),r.Cycle];
    r.Summary.Images=sum(r.FrameSamples,2);
    r.Summary.MeanCountPerSite=reshape(mean(r.MeanCount,2,'omitnan'),dims);
    r.Summary.LoadingPct=reshape(mean(r.Loading,2,'omitnan'),dims);
else
    r.mv=mean(r.P_1_2,2,'omitnan');
    r.err=std(r.P_1_2,0,2,'omitnan')./sqrt(sum(isfinite(r.P_1_2),2));
    r.Summary.LoadingPct=r.FrameLoading;
    r.Summary.PairedShots=r.Pairs;
    r.Summary.FullArrayPct=r.ProSucc(:);
    r.Summary.SurvivalPct=r.mv;
    r.Summary.SEM=r.err;
end
item.R=r;item.Filter=values;item.Fit=[];item.FitMetric=0;
end

function [rate,den,num,nPairs]=filteredRate(g,first,last)
a=find(g.Frame==first);b=find(g.Frame==last);
[~,ia,ib]=intersect(g.Shot(a),g.Shot(b));
before=g.Bits(a(ia),:);after=g.Bits(b(ib),:);
num=sum(before.*after,1,'omitnan');den=sum(before.*isfinite(after),1,'omitnan');
rate=100*num./den;
if nargout>3,nPairs=nnz(any(isfinite(before) & isfinite(after),2));end
end

function sd=probabilitySE(r,idx,y)
sd=nan(size(y));
for j=1:numel(r.Groups)
    g=r.Groups(j);
    if idx==1
        n=sum(g.IS_1==1 & isfinite(g.IS_2),2).';
    else
        n=sum(isfinite(g.Bits(g.Frame==r.FramePair(idx-1),:)),1);
    end
    p=(n.*(y(j,:)/100)+.5)./(n+1);
    sd(j,:)=100*sqrt(p.*(1-p)./(n+2));
    sd(j,n==0)=NaN;
end
end

function saveAxes(ax,varargin)
atom_plot_tools('save',ax,varargin{:})
end

function writeArchive(file,key,item,refs,archiveID)
block.(key)=struct('ArchiveID',archiveID,'item',item,'refs',{refs});
save(file,'-struct','block','-append')
end

function [item,refs]=readArchive(entry,path)
block=load(entry.file,entry.key);
assert(isfield(block,entry.key),'项目中缺少该组数据。')
data=block.(entry.key);
assert(strcmp(entry.id,data.ArchiveID),'项目文件已被其他窗口替换，请重新打开，避免混入不同版本。')
item=originalFullRate(data.item);refs=data.refs;
item.LibraryPath=path;
if strlength(entry.prefix)>0,item.Name=char(entry.prefix+string(item.Name));end
end

function projectTrace(stage,index)
try
    fid=fopen(fullfile(tempdir,'AtomWorkbench_project.log'),'a');
    if fid<0,return;end
    clean=onCleanup(@()fclose(fid));
    fprintf(fid,'%s | %s | %s | %d',datestr(now,31),version('-release'),stage,index);
    if ispc,mem=memory;fprintf(fid,' | %.0f MiB',mem.MemUsedMATLAB/1048576);end
    fprintf(fid,'\n');
catch
end
end
