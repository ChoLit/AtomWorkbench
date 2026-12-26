function R = atomcounter(folder, opt)
%ATOMCOUNTER 分析实验目录，使用占据或积分数据时跳过原始图像。
% R = atomcounter(folder, 'Source', "occupancy", 'FramePair', [2 3], 'Plot', false)
% ROI in R.ROI is MATLAB one-based. R.ROI0 and ID are zero-based.
arguments
    folder (1,1) string
    opt.Source (1,1) string {mustBeMember(opt.Source,["auto","occupancy","counts","images"])}="auto"
    opt.FramePair double=[]
    opt.Cycle double=[]
    opt.Threshold=[]
    opt.Review (1,1) logical=false
    opt.Legacy (1,1) logical=false
    opt.ThresholdScale (1,1) double {mustBeFinite,mustBePositive}=1
    opt.Stream=[]
    opt.Checkpoint=[]
    opt.Cache (1,1) logical=true
    opt.Plot (1,1) logical=false
    opt.AOD (1,1) logical=true
end
assert(isfolder(folder),'PyBSI:Folder','找不到目录 %s',folder)
[~,attr]=fileattrib(folder); root=string(attr.Name);
[parent,name]=fileparts(root);
if strcmpi(name,"images") && (isfile(fullfile(parent,"experiment.json")) || isfile(fullfile(parent,"ROI.csv")))
    root=parent;
end
meta=struct; file=fullfile(root,'experiment.json');
if isfile(file)
    meta=jsondecode(fileread(file));
    if isfield(meta,'status') && string(meta.status)~="complete"
        warning('PyBSI:Incomplete','实验状态 %s，仅分析现有有效帧。',meta.status)
    end
end
cycle=opt.Cycle;
if isempty(cycle)
    cycle=3;
    if isfield(meta,'cycle'), cycle=meta.cycle; end
    % Snap is a single exposure even when the saved sequence uses several frames.
    if isfield(meta,'mode') && strcmp(meta.mode,'Snap')
        cycle=1;
    elseif isfield(meta,'analysis') && ~meta.analysis && isfield(meta,'settings') && isfield(meta.settings,'cycle')
        configured=str2double(string(meta.settings.cycle));
        if isfinite(configured) && configured>0 && configured==fix(configured),cycle=configured;end
    end
end
validateattributes(cycle,{'numeric'},{'integer','positive','scalar','finite'})
pair=opt.FramePair;
% Previous raw-only archives wrote a hard-coded pair but retained the operator's selection.
if isempty(pair) && isfield(meta,'analysis') && ~meta.analysis && isfield(meta,'settings') && ...
        all(isfield(meta.settings,{'stats_before','stats_after'}))
    configured=[str2double(string(meta.settings.stats_before)),str2double(string(meta.settings.stats_after))];
    if numel(configured)==2 && configured(1)~=configured(2) && all(ismember(configured,1:cycle))
        pair=configured;
    end
end
if isempty(pair) && isfield(meta,'statistics_frames')
    candidate=reshape(double(meta.statistics_frames),1,[]);
    if numel(candidate)==2 && all(ismember(candidate,1:cycle)) && (cycle==1 || candidate(1)~=candidate(2))
        pair=candidate;
    end
end
if isempty(pair), pair=[max(1,min(2,cycle-1)),min(3,cycle)]; end
assert(numel(pair)==2 && all(ismember(pair,1:cycle)) && (cycle==1 || pair(1)~=pair(2)), ...
    'PyBSI:Pair','FramePair 需要周期内两个不同帧号。')
splitLayout=isfield(meta,'storage_layout') && strcmp(meta.storage_layout,'variable-folders-v1');
sources=root;
if splitLayout
    folders=scanFolders(root,meta);
    sources=[folders.path];
end
src=opt.Source;
rethreshold=~isempty(opt.Threshold) || opt.ThresholdScale~=1;
if src=="auto"
    firstOnly=isfield(meta,'settings') && isfield(meta.settings,'first_only') && isequal(meta.settings.first_only,true);
    hasRaw=isfield(meta,'outputs') && ~isempty(meta.outputs) && meta.outputs(1);
    if splitLayout
        flags=repmat(firstOnly,1,numel(folders));
        for k=1:numel(folders)
            s=folders(k).settings;
            if isfield(s,'first_only'),flags(k)=s.first_only;end
        end
        firstOnly=any(flags);
        hasRaw=all(arrayfun(@(g)isfield(g.settings,'outputs') && ~isempty(g.settings.outputs) && g.settings.outputs(1),folders));
    end
    % A first-frame table cannot supply a survival pair. Explicit Source always wins.
    if cycle>1 && firstOnly && hasRaw && all(isfile(fullfile(sources,'frames.csv'))) && ...
            ~(isstring(opt.Threshold)||ischar(opt.Threshold))
        src="images";
    elseif ~rethreshold && all(isfile(fullfile(sources,'occupancy.csv')))
        src="occupancy";
    elseif all(isfile(fullfile(sources,'roi_counts.csv')))
        src="counts";
    else
        src="images";
    end
end
if src=="occupancy" && rethreshold
    error('PyBSI:Bits','0/1 无法重新判阈，请选择 counts 或 images。')
end
roi=[]; width=[]; ids=[]; lim=[]; legacy=false;
if isfile(fullfile(root,'ROI.csv'))
    t=sortrows(readtable(fullfile(root,'ROI.csv')),'id');
    if ~isempty(t)
        ids=t.id(:).'; roi=[t.x t.y]; width=unique(t.width_px);
        assert(isscalar(width) && width>=1 && mod(width,2)==1 && all(isfinite(roi),'all'), ...
            'PyBSI:ROI','ROI 坐标或积分边长无效。')
    end
end
if isfile(fullfile(root,'Threshold.csv'))
    t=sortrows(readtable(fullfile(root,'Threshold.csv')),'id');
    if ~isempty(t)
        ids=checkIDs(ids,t.id(:).'); lim=t.threshold;
    end
end
base=fullfile(root,'images');
if src=="images" && ~isfolder(base),base=root;end
if src=="images" && isempty(roi) && splitLayout
    error('PyBSI:NoROI','未保存 ROI，请选择通用图像模式并标定。')
end
if src=="images" && isempty(roi)
    assert(~isfile(file) && ~isfile(fullfile(root,'ROI.csv')), ...
        'PyBSI:NoROI','实验没有可用 ROI，不能用旧版坐标替代。')
    if ~opt.Legacy
        args={};
        if ~isempty(opt.Cycle),args={'Cycle',opt.Cycle};end
        if ~isempty(opt.Threshold),args=[args,{'Threshold',opt.Threshold}];end
        R=analyze_image_scan(base,args{:},'FramePair', opt.FramePair,'Plot', opt.Plot,'Review', opt.Review);
        return
    end
    legacy=true;
    here=fileparts(mfilename('fullpath'));
    a=load(fullfile(here,'Atom_ROI_1201.mat'),'ROI');
    b=load(fullfile(here,'threshold_1201.mat'),'THRESHOLD1','THRESHOLD2');
    roi=a.ROI-1; ids=0:size(roi,1)-1; width=5;
    lim=1.2*repmat(b.THRESHOLD1(:),1,cycle);
    if cycle>=3, lim(:,3)=1.2*b.THRESHOLD2(:); end
    warning('PyBSI:Legacy','使用随旧脚本提供的 MATLAB 坐标和阈值 ×1.2，请核对标定。')
end
% Match Python round() at exact half pixels, then change indexing once.
center=floor(roi)+(roi-floor(roi)>.5 | (roi-floor(roi)==.5 & mod(floor(roi),2)==1))+1;
bits=[];counts=[];files=strings(0,1);
if splitLayout
    [t,files,rawIndex]=readFolders(folders,src,roi,width,lim,meta,opt.Stream,opt.Checkpoint);
    index=frameIndex(t);
elseif src=="images"
    [index,files]=imageIndex(root,base,meta);
else
    filename='occupancy.csv';
    if src=="counts",filename='roi_counts.csv';end
    path=fullfile(root,filename);
    assert(isfile(path),'PyBSI:Missing','缺少 %s，请选择其他来源。',path)
    t=streamTable(path,opt.Stream);
end
if src~="images"
    names=string(t.Properties.VariableNames);
    cols=find(~cellfun(@isempty,regexp(cellstr(names),'^ID\d+$','once')));
    [csvIDs,ix]=sort(str2double(extractAfter(names(cols),"ID")));
    ids=checkIDs(ids,csvIDs);
    assert(~isempty(ids),'PyBSI:Columns','没有 ID 列。')
    values=double(t{:,cols(ix)});
    assert(all(isfinite(values) & values>=0,'all'),'PyBSI:Value','有空值、非数值或负计数。')
    if src=="occupancy"
        assert(all(values==0 | values==1,'all'),'PyBSI:Bits','占据文件必须为 0 或 1。')
        bits=logical(values);
    else
        counts=values;
    end
    index=frameIndex(t);
end
assert(~isempty(index),'PyBSI:Empty','没有可分析的帧。')
assert(isequal(ids,0:numel(ids)-1),'PyBSI:IDs','需要连续且唯一的 ID0 至 IDn。')
n=numel(ids);
status=repmat("实验设置",n,1);
if isstring(opt.Threshold)||ischar(opt.Threshold)
    assert(src=="counts",'PyBSI:Source','自动或文件阈值请使用 counts 来源，原图请用通用模式。')
    [lim,status]=scan_thresholds(counts,opt.Threshold,cycle,opt.Review);
elseif ~isempty(opt.Threshold)
    lim=opt.Threshold;status(:)="输入";
end
if isempty(lim) && isfield(meta,'settings') && isfield(meta.settings,'threshold') && ...
        isfield(meta,'threshold_mode') && strcmp(meta.threshold_mode,'global')
    lim=str2double(string(meta.settings.threshold));
end
if isempty(lim)
    assert(src=="occupancy",'PyBSI:Threshold','缺少逐点阈值。提供 Threshold.csv 或传入 Threshold 参数。')
    lim=nan(n,1);
elseif isscalar(lim)
    lim=repmat(lim,n,1);
elseif isvector(lim) && numel(lim)==n
    lim=lim(:);
end
if size(lim,2)==1,lim=repmat(lim,1,cycle);end
lim=lim*opt.ThresholdScale;
assert(isequal(size(lim),[n cycle]) && (src=="occupancy" || all((isfinite(lim)&lim>=0)|isnan(lim),'all')), ...
    'PyBSI:Threshold','阈值需为标量、每点一个值或点数 × 周期帧数矩阵。')
key=index(:,1:3);
assert(all(isfinite(key)&key==fix(key),'all') && all(key(:,1)>0 & key(:,2)>0 & key(:,3)>=0) && ...
    numel(unique(key(:,1)))==size(key,1) && size(unique(key(:,[3 2]),'rows'),1)==size(key,1), ...
    'PyBSI:Index','帧号无效或重复，请检查 global_index 及每组 local_index。')
groups=unique(index(:,3)); L=numel(groups);
names=strings(L,1); X=nan(L,1); groupRows=cell(L,1);
for g=1:L
    if ~isempty(opt.Checkpoint),opt.Checkpoint();end
    rows=find(index(:,3)==groups(g));
    [~,ord]=sort(index(rows,2));groupRows{g}=rows(ord);
    v=unique(index(rows,4)); v=v(isfinite(v));
    assert(numel(v)<=1,'PyBSI:Variable','同一 var_index 存在多个变量值。')
    if isempty(v) && isfield(meta,'variables') && numel(meta.variables)>groups(g)
        v=meta.variables(groups(g)+1);
    end
    if isempty(v),v=groups(g);end
    X(g)=v;names(g)=string(v);
    if splitLayout
        names(g)=folders(g).name;
    elseif isfield(meta,'image_groups') && numel(meta.image_groups)>groups(g)
        names(g)=string(meta.image_groups{groups(g)+1});
    end
end
[~,ord]=sortrows([X groups]); X=X(ord);groups=groups(ord);names=names(ord);groupRows=groupRows(ord);
R=struct('Root',root,'Source',src,'Meta',meta,'Cycle',cycle,'FramePair',pair, ...
    'ROI0',roi,'ROI',center,'Width',width,'ID',ids,'Threshold',lim,'Legacy',legacy, ...
    'GroupNames',names,'X',X.','VarIndex',groups,'FIG_ALL',[],'AOD',table);
fprintf('PyBSI | %s | %d 行 | %d 个点 | 周期 %d | F%d → F%d\n',src,size(index,1),n,cycle,pair(1),pair(2));
R.ThresholdStatus=status;
R.P1=nan(L,n);R.P2=nan(L,n);R.P_1_2=nan(L,n);R.ProSucc=nan(1,L);
R.FrameLoading=nan(L,cycle);R.Pairs=zeros(L,1);R.FrameSamples=zeros(L,cycle);
R.F1ToF2=nan(L,n);R.F2ToF3=nan(L,n);
for g=1:L
    if ~isempty(opt.Checkpoint),opt.Checkpoint();end
    rows=groupRows{g};
    local=index(rows,2);
    frame=mod(local-1,cycle)+1;
    shot=floor((local-1)/cycle)+1;
    avg=[];
    if src=="images"
        [C,avg]=integrateFiles(files(rows),center,width,frame==pair(1),root,groups(g),opt.Cache && ~splitLayout,opt.Checkpoint);
    elseif src=="counts"
        C=counts(rows,:);
    else
        C=[];
    end
    if isempty(C),B=bits(rows,:);
    else
        th=lim(:,frame).'; B=C>th;
        if any(isnan(th),'all'),B=double(B);B(isnan(th))=NaN;end
    end
    G=struct('VarIndex',groups(g),'Value',X(g),'Rows',numel(rows),'Global',index(rows,1), ...
        'Local',local,'Shot',shot,'Frame',frame,'Bits',B,'Counts',C,'MeanImage',avg);
    if splitLayout
        G.OriginalGlobal=rawIndex(rows);
        G.Origin=folders(ord(g)).settings;
    end
    G.SiteLoading=nan(cycle,n);
    for k=1:cycle
        use=frame==k;
        R.FrameSamples(g,k)=nnz(use);
        if any(use)
            G.SiteLoading(k,:)=100*mean(B(use,:),1);
            R.FrameLoading(g,k)=mean(G.SiteLoading(k,:),'omitnan');
        end
    end
    a=frame==pair(1);b=frame==pair(2);
    if any(a)
        R.P1(g,:)=100*mean(B(a,:),1);
        if ~any(isnan(B(a,:)),'all'),R.ProSucc(g)=100*mean(all(B(a,:),2));end
    end
    if any(b),R.P2(g,:)=100*mean(B(b,:),1);end
    [rate,ia,ib]=paired(G,pair(1),pair(2));
    R.Pairs(g)=numel(ia);
    if cycle>1,R.P_1_2(g,:)=rate;end
    if cycle>=2,R.F1ToF2(g,:)=paired(G,1,2);end
    if cycle>=3,R.F2ToF3(g,:)=paired(G,2,3);end
    G.IS_0=B(frame==1,:).';G.IS_1=B(ia,:).';G.IS_2=B(ib,:).';
    G.COUNT1=[];G.COUNT2=[];
    if ~isempty(C),G.COUNT1=C(a,:).';G.COUNT2=C(b,:).';end
    R.Groups(g)=G;
    if ~isempty(avg) && (isempty(R.FIG_ALL) || size(avg,1)==size(R.FIG_ALL,1))
        R.FIG_ALL=[R.FIG_ALL avg];
    end
end
R.mv=mean(R.P_1_2,2,'omitnan');
R.err=std(R.P_1_2,0,2,'omitnan')./sqrt(sum(isfinite(R.P_1_2),2));
R.Summary=table(groups,X,R.FrameSamples,R.FrameLoading,R.Pairs,R.ProSucc.',R.mv,R.err, ...
    'VariableNames',{'VarIndex','Variable','FramesPerPhase','LoadingPct','PairedShots','FullArrayPct','SurvivalPct','SEM'});
if cycle>1 && any(R.Pairs==0)
    warning('PyBSI:Unpaired','部分组缺少配对帧。缺失结果保留 NaN；若仅保存首帧，可改选 TIFF。')
end
if ~splitLayout && opt.AOD && cycle>=2 && (src=="occupancy"||~any(isnan(lim),'all')),R.AOD=aodTargets(R);end
if opt.Plot,plotResults(R);end
end

function ids=checkIDs(ids,v)
if isempty(ids),ids=v;end
assert(isequal(ids,v),'PyBSI:IDs','ROI、阈值或数据的 ID 不一致。')
end

function I=frameIndex(t)
v=t.var_value;
if ~isnumeric(v),v=str2double(string(v));end
I=[t.global_index,t.local_index,t.var_index,v];
end

function [rate,a,b]=paired(G,f1,f2)
ia=find(G.Frame==f1);ib=find(G.Frame==f2);
[~,i,j]=intersect(G.Shot(ia),G.Shot(ib));
a=ia(i);b=ib(j);
den=sum(G.Bits(a,:),1);
rate=100*sum(G.Bits(a,:).*G.Bits(b,:),1)./den;
rate(den==0)=NaN;
end

function [I,paths]=imageIndex(root,base,meta)
manifest=fullfile(root,'frames.csv');
if isfile(manifest)
    t=readtable(manifest,'TextType','string','Encoding','UTF-8');
    rel=string(t.filename);
    assert(~isempty(rel) && all(~ismissing(rel)&strlength(rel)>0) && all(endsWith(lower(rel),[".tif",".tiff"])), ...
        'PyBSI:TIFF','frames.csv 没有完整的 TIFF 路径，请选择 CSV 来源。')
    assert(~any(contains(rel,"..")|contains(rel,":")|startsWith(rel,["/","\"])),'PyBSI:Path','非法图像相对路径。')
    I=frameIndex(t);paths=fullfile(root,rel);return
end
assert(isfolder(base),'PyBSI:TIFF','无图像目录。')
folders=dir(base);folders=folders([folders.isdir]);
names=string({folders.name});
valid=~cellfun(@isempty,regexp(cellstr(names),'^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?:_\d+)?$','once'));
names=names(valid);
if isfield(meta,'image_groups') && ~isempty(meta.image_groups)
    names=string(meta.image_groups(:));
    assert(all(ismember(names,string({folders.name}))) && ~any(ismember(names,[".",".."])), ...
        'PyBSI:Groups','缺少实验索引中记录的图像组。')
end
if isempty(names),names="";end
I=[]; paths=strings(0,1);
for g=1:numel(names)
    fl=dir(fullfile(base,names(g),'*'));
    fl=fl(~[fl.isdir]);
    tok=regexpi({fl.name},'^frame(\d+)\.tiff?$','tokens','once');
    ok=~cellfun(@isempty,tok);
    if ~any(ok),continue;end
    fl=fl(ok);nums=cellfun(@(t)str2double(t{1}),tok(ok));
    [nums,ord]=sort(nums(:));fl=fl(ord);n=numel(fl);
    val=str2double(regexprep(names(g),'_\d+$',''));
    I=[I;size(I,1)+(1:n)',nums,repmat([g-1,val],n,1)]; %#ok<AGROW>
    paths=[paths;fullfile(string({fl.folder})',string({fl.name})')]; %#ok<AGROW>
end
end

function [C,avg]=integrateFiles(files,roi,width,selected,root,g,cache,checkpoint)
% Cache only raw sums and a single mean frame, never thresholded data.
avg=[]; n=numel(files);
if cache
    cacheDir=fullfile(root,'.import_cache');
    cachePath=fullfile(cacheDir,sprintf('PyBSI_v2_group%d.mat',g));
    info=zeros(n,2);
    for j=1:n
        if ~isempty(checkpoint),checkpoint();end
        d=dir(files(j));
        assert(isscalar(d),'PyBSI:File','无法找到 %s',files(j))
        info(j,:)=[d.bytes,d.datenum];
    end
    stamp=struct('files',files,'info',info,'roi',roi,'width',width,'selected',selected);
    if isfile(cachePath)
        try
            old=load(cachePath,'stamp','C','avg');
            if isequaln(old.stamp,stamp),C=old.C;avg=old.avg;return;end
        catch
            warning('PyBSI:Cache','缓存无法读取，将重新积分。')
        end
    end
end
C=zeros(n,size(roi,1)); half=(width-1)/2;
for j=1:n
    if ~isempty(checkpoint),checkpoint();end
    im=imread(files(j));
    if j==1
        dims=size(im);
        assert(ismatrix(im) && all(roi-half>=1,'all') && all(roi+half<=[dims(2) dims(1)],'all'), ...
            'PyBSI:Bounds','积分窗口超出灰度图像边界，请检查 ROI。')
        [dy,dx]=ndgrid(-half:half);
        lin=roi(:,2)+(roi(:,1)-1)*dims(1)+dy(:).'+dx(:).'*dims(1);
        if any(selected),avg=zeros(dims);end
    end
    assert(isequal(size(im),dims),'PyBSI:Shape','图像大小不一致 %s',files(j))
    C(j,:)=sum(reshape(double(im(lin)),size(lin)),2).';
    if selected(j),avg=avg+double(im);end
end
if ~isempty(avg),avg=avg/nnz(selected);end
if cache
    try
        if ~isfolder(cacheDir),mkdir(cacheDir);end
        save(cachePath,'stamp','C','avg','-v7.3')
    catch err
        warning('PyBSI:Cache','缓存未写入，分析仍有效。%s',err.message)
    end
end
end

function T=aodTargets(R)
% Join by the actual F1 global index. Never align by row position.
T=table;
details=dir(fullfile(R.Root,'AOD_*','detail.csv'));
if isempty(details),return;end
if numel(details)>1
    warning('PyBSI:AOD','存在多份 AOD 记录，未自动合并。');return
end
try
    t=readtable(fullfile(details.folder,details.name),'TextType','string','Encoding','UTF-8');
    assert(all(ismember({'frame','method','N','targets','status'},t.Properties.VariableNames)))
    assert(numel(unique(t.frame))==height(t))
    frame=[]; first=[]; second=[];
    for g=1:numel(R.Groups)
        G=R.Groups(g);[~,a,b]=paired(G,1,2);
        frame=[frame;G.Global(a)];first=[first;G.Bits(a,:)];second=[second;G.Bits(b,:)]; %#ok<AGROW>
    end
    if isempty(frame),return;end
    [hit,loc]=ismember(t.frame,frame);
    if ~all(hit)
        warning('PyBSI:AODMissing','AOD 明细中 %d 行缺少 F1/F2 配对，未纳入有效分母。',nnz(~hit))
    end
    valid=false(height(t),1);full=valid;fraction=nan(height(t),1);
    for i=find(hit & t.status=="returned").'
        target=jsondecode(t.targets(i))+1;
        assert(numel(unique(target))==t.N(i) && numel(target)==t.N(i))
        if sum(first(loc(i),:))<t.N(i),continue;end
        valid(i)=true;
        full(i)=all(second(loc(i),target));
        fraction(i)=mean(second(loc(i),target));
    end
    [grp,method,N]=findgroups(t.method,t.N);
    attempts=splitapply(@numel,t.frame,grp);
    eligible=splitapply(@sum,valid,grp);
    success=splitapply(@sum,full,grp);
    rate=100*success./eligible;
    fill=100*splitapply(@(v)mean(v,'omitnan'),fraction,grp);
    T=table(method,N,attempts,eligible,success,rate,fill,'VariableNames', ...
        {'Method','N','Attempts','Valid','Success','FullTargetPct','MeanFillPct'});
catch err
    warning('PyBSI:AOD','AOD 明细不完整，跳过附加统计。%s',err.message)
end
end

function plotResults(R)
x=R.X(:); pair=R.FramePair;
if any(isfinite(R.P1),'all') || any(isfinite(R.P2),'all')
    figure('Name','装载与原位存活','Color','w');
    tiledlayout(1,2)
    nexttile
    h1=plot(x,R.P1,'o-','Color',[0 .43 .68]);hold on
    h2=plot(x,R.P2,'x--','Color',[.85 .36 .09]);
    legend([h1(1) h2(1)],compose('F%d',pair),'Location','best')
    ylim([0 100]);grid on;xlabel('变量');ylabel('逐点装载率 (%)')
    nexttile
    plot(x,R.P_1_2,'^-');grid on;ylim([0 100]);xlabel('变量');ylabel('原位存活率 (%)')
    title(sprintf('F%d → F%d',pair))
else
    figure('Name','可用帧装载率','Color','w')
    plot(x,R.FrameLoading,'o-');ylim([0 100]);xlabel('变量');ylabel('装载率 (%)');grid on
    title('缺少配对帧，仅展示已有帧')
end
if any(isfinite(R.mv))
    figure('Name','原位存活率均值','Color','w')
    errorbar(x,R.mv,R.err,'^-');grid on;ylim([0 100]);xlabel('变量');ylabel('点位平均原位存活率 ± SEM (%)')
end
if ~isempty(R.Groups(1).Counts)
    C=vertcat(R.Groups.Counts); F=vertcat(R.Groups.Frame);
    show=unique(pair,'stable'); show=show(ismember(show,F));
    if isempty(show),show=unique(F).';end
    colors=lines(numel(show));
    for k=1:numel(R.ID)
        if mod(k-1,25)==0
            figure('Name','ROI 计数分布 · 合并所有扫描组','Color','w')
            tiledlayout('flow','TileSpacing','compact','Padding','compact')
        end
        nexttile;hold on
        for j=1:numel(show)
            f=show(j);
            histogram(C(F==f,k),40,'DisplayName',sprintf('F%d',f),'FaceAlpha',.5,'FaceColor',colors(j,:));
            if isfinite(R.Threshold(k,f)),xline(R.Threshold(k,f),'--','Color',colors(j,:),'HandleVisibility','off');end
        end
        title(sprintf('ID %d',R.ID(k)))
        if mod(k-1,25)==0,legend('Location','best');end
    end
end
if ~isempty(R.AOD)
    figure('Name','重排列后目标全满率','Color','w');hold on
    for method=unique(R.AOD.Method).'
        row=R.AOD.Method==method;
        plot(R.AOD.N(row),R.AOD.FullTargetPct(row),'o-','DisplayName',method)
    end
    grid on;ylim([0 100]);xlabel('目标数 N');ylabel('F2 目标全满率 (%)');legend('Location','best')
end
end

function [names,original] = applyRetakes(root,meta,names,original)
% Only replace the indicated slot. Ordinary repeats remain independent.
runBase=fullfile(root,'runs');
relative="../../images";
prefix="images/";
[parent,slot]=fileparts(root);
[~,parentName]=fileparts(parent);
if strcmp(parentName,'runs') && ~isempty(regexp(char(slot),'^[0-9]+$','once'))
    runBase=parent;
    relative="../"+slot+"/images";
    prefix="runs/"+slot+"/images/";
end
runs=dir(fullfile(runBase,'*'));
runs=runs([runs.isdir]);
numbers=str2double(string({runs.name}));
[~,order]=sort(numbers);
for j=order(:).'
    if ~isfinite(numbers(j)),continue;end
    record=fullfile(runBase,runs(j).name,'experiment.json');
    if ~isfile(record),continue;end
    m=jsondecode(fileread(record));
    if ~isfield(m,'images_relative') || ~strcmp(m.images_relative,relative) || ~isfield(m,'image_groups'),continue;end
    current=string(m.image_groups(:));
    if isfield(m,'replaces')
        old=string(m.replaces(:));
        assert(numel(old)==numel(current),'PyBSI:Retake','重测记录与组数不符。')
    elseif isfield(m,'source_rows') && isfield(m,'scan_plan') && isfield(meta,'scan_plan') && ...
            isequaln(m.scan_plan,meta.scan_plan) && numel(m.source_rows)<numel(original) && ...
            numel(m.source_rows)==numel(current) && all(ismember(m.source_rows,0:numel(original)-1))
        % Older selective runs saved only the original row, not the path.
        old=prefix+original(m.source_rows(:)+1);
    else
        continue
    end
    for k=1:numel(current)
        name=current(k);
        if ~strcmp(m.status,'complete')
            if any(names==name)
                file=fullfile(root,'images',name,'group.json');
                if isfile(file)
                    g=jsondecode(fileread(file));
                    if strcmp(g.run,m.run_id),names(names==name)=[];end
                end
            end
            continue
        end
        % Replay successful replacements even if an intermediate folder is gone.
        % Never read a path taken from the record before checking the directory listing.
        if ~startsWith(old(k),prefix),continue;end
        previous=extractAfter(old(k),prefix);
        if previous==name,continue;end
        assert(str2double(regexprep(previous,'_\d+$',''))==str2double(regexprep(name,'_\d+$','')), ...
            'PyBSI:Retake','原组与重测变量不一致。')
        reused=false;
        if any(names==previous)
            file=fullfile(root,'images',previous,'group.json');
            if isfile(file)
                try
                    prior=jsondecode(fileread(file));
                    token=regexp(char(prior.run),'/runs/(\d+)$','tokens','once');
                    reused=~isempty(token) && str2double(token{1})>numbers(j);
                catch
                    % Broken records can be the reason this slot was retaken.
                end
            end
        end
        if ~reused,names(names==previous)=[];end
        original(original==previous)=name;
    end
end
end

function groups = scanFolders(root, meta)
% Folder names identify replacement slots. Original run indices are provenance only.
base = fullfile(root, 'images');
listing = dir(base);
names = string({listing([listing.isdir]).name});
original = strings(0,1);
if isfield(meta,'image_groups'), original=string(meta.image_groups(:)); end
groups = struct('name',{},'path',{},'id',{},'value',{},'settings',{});
[names,original]=applyRetakes(root,meta,names,original);
next = numel(original);
for name = reshape(names,1,[])
    if startsWith(name,"."), continue; end
    folder = fullfile(base,name);
    value = str2double(regexprep(name,'_\d+$',''));
    if ~isfinite(value),continue;end
    file = fullfile(folder,'group.json');
    assert(isfile(file),'PyBSI:Group','变量目录 %s 缺少 group.json，请复制完整的变量目录。',name)
    s = jsondecode(fileread(file));
    assert(strcmp(s.layout,'variable-folders-v1') && s.var_value==value,...
        'PyBSI:Group','变量目录名与组内变量值不符 %s',name)
    match = find(original==name,1);
    if isempty(match)
        id = next;
        next = next+1;
    else
        id = match-1;
    end
    groups(end+1) = struct('name',name,'path',folder,'id',id,'value',value,'settings',s); %#ok<AGROW>
end
assert(~isempty(groups),'PyBSI:Empty','images 下没有可读取的变量组。')
if ~all(ismember(original,[groups.name]))
    warning('PyBSI:Removed','部分原始变量目录已移除，仅分析现存目录。')
end
[~,order] = sort([groups.id]);
groups = groups(order);
end

function [data,paths,rawIndex] = readFolders(groups,src,roi,width,lim,meta,stream,checkpoint)
switch src
    case "occupancy", file='occupancy.csv';
    case "counts", file='roi_counts.csv';
    case "images", file='frames.csv';
end
parts=cell(numel(groups),1);
images=cell(size(parts));
raw=cell(size(parts));
offset=0;
for k=1:numel(groups)
    if ~isempty(checkpoint),checkpoint();end
    g=groups(k);
    s=g.settings;
    assert(s.cycle==meta.cycle,'PyBSI:Cycle','变量 %s 的原始周期与本实验不同。',g.name)
    if src~="images"
        assert(isequal(double(s.roi),roi) && isequal(s.width,width), ...
            'PyBSI:Calibration','变量 %s 的 ROI 或边长不同，请用原图重新积分。',g.name)
        if src=="occupancy"
            assert(isequal(s.threshold(:),lim(:)), ...
                'PyBSI:Calibration','变量 %s 的阈值不同，请改用 counts 或 images 统一判定。',g.name)
        end
    end
    path=fullfile(g.path,file);
    assert(isfile(path),'PyBSI:Missing','变量 %s 缺少 %s，不能混用不同来源。',g.name,file)
    t=streamTable(path,stream);
    idx=frameIndex(t);
    assert(height(t)>0 && all(idx(:,3)==s.var_index & idx(:,4)==g.value) && ...
        all(isfinite(idx(:,1)) & idx(:,1)>0 & idx(:,1)==fix(idx(:,1))) && ...
        numel(unique(idx(:,1)))==height(t),'PyBSI:Group','变量 %s 数据为空、组号不符或原始帧号异常。',g.name)
    if src=="images"
        rel=string(t.filename);
        assert(all(~ismissing(rel) & ~cellfun(@isempty,regexpi(cellstr(rel),'^frame\d+\.tiff?$','once'))), ...
            'PyBSI:TIFF','变量 %s 未保存完整的原始图像。',g.name)
        images{k}=fullfile(g.path,rel);
    end
    raw{k}=idx(:,1);
    t.global_index=offset+idx(:,2);
    t.var_index(:)=g.id;
    offset=max(t.global_index);
    parts{k}=t;
end
data=vertcat(parts{:});
rawIndex=vertcat(raw{:});
paths=strings(0,1);
if src=="images", paths=vertcat(images{:}); end
end

function t=streamTable(path,stream)
% Cache only PyBSI tables in a live viewer. Verify the original bytes before
% treating a larger replacement as an append. Never commit an incomplete row.
args={'VariableNamingRule','preserve','TextType','string','Encoding','UTF-8'};
if ~isa(stream,'containers.Map'),t=readtable(path,args{:});return;end
key=char(path);info=dir(path);
assert(~isempty(info),'CSV 暂不可用')
sig=[info.bytes info.datenum];
if isKey(stream,key)
    prev=stream(key);
    if isequal(prev.sig,sig),t=prev.t;return;end
else
    prev=[];
end
fid=fopen(path,'rb');assert(fid>=0,'等待 CSV 写入');
cl=onCleanup(@()fclose(fid));
bytes=fread(fid,Inf,'*uint8');
assert(numel(bytes)==info.bytes && ~isempty(bytes) && bytes(end)==10,'等待完整 CSV 行')
added=false;
if ~isempty(prev) && numel(bytes)>numel(prev.bytes) && isequal(prev.bytes,bytes(1:numel(prev.bytes)))
    header=bytes(1:find(bytes==10,1));
    file=[tempname '.csv'];clean=onCleanup(@()delete(file));
    out=fopen(file,'wb');assert(out>=0,'无法写入临时文件')
    closeOut=onCleanup(@()fclose(out));
    fwrite(out,[header;bytes(numel(prev.bytes)+1:end)],'uint8');clear closeOut
    try
        tail=readtable(file,args{:});
        t=[prev.t;tail];
        added=height(tail)>0;
    catch
        added=false;
    end
end
if ~added,t=readtable(path,args{:});end
% Bound the redundant CSV cache, retaining the current analysis in the viewer.
entry=struct('t',t,'sig',sig,'bytes',bytes,'appended',added);
sz=whos('entry');entry.cacheBytes=sz.bytes;
if isKey(stream,key),remove(stream,key);end
limit=128*1024^2;
if sz.bytes<=limit
    used=sz.bytes;
    for name=keys(stream)
        other=stream(name{1});
        if isfield(other,'cacheBytes'),used=used+other.cacheBytes;else,used=Inf;end
        if used>limit,remove(stream,keys(stream));break;end
    end
    stream(key)=entry;
end
end
