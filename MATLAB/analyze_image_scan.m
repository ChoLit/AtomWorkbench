function R=analyze_image_scan(folder,o)
% General scan. One frame per sample unless Cycle is supplied.
arguments
    folder (1,1) string
    o.ROI="auto"
    o.Width double=[]
    o.Threshold="auto"
    o.Cycle (1,1) double {mustBePositive,mustBeInteger}=1
    o.FramePair double=[]
    o.PeakCount (1,1) double {mustBePositive,mustBeInteger}=25
    o.Grid=[]
    o.Vertical (1,1) logical=true
    o.Reverse (1,1) logical=false
    o.SampleFrames (1,1) double {mustBeInteger,mustBePositive}=realmax
    o.CalibrationFrame (1,1) double {mustBeNonnegative,mustBeInteger}=0
    o.Pattern (1,1) string="*"
    o.Variables double=[]
    o.Plot (1,1) logical=false
    o.Review (1,1) logical=false
    o.SaveCalibration (1,1) string=""
    o.StoreMeanImages (1,1) logical=false
end
assert(isfolder(folder),'Scan:Folder','找不到图像目录。')
[~,attr]=fileattrib(folder);root=string(attr.Name);
[G,X]=discover(root,o.Pattern,o.Variables);
cycle=o.Cycle; pair=o.FramePair;
if isempty(pair),pair=[1,min(2,cycle)];end
assert(numel(pair)==2 && all(ismember(pair,1:cycle)) && (cycle==1 || pair(1)~=pair(2)), ...
    'Scan:Pair','请选择周期内的两个帧位。')
files=vertcat(G.Files); phase=mod(vertcat(G.Local)-1,cycle)+1;
use=find(o.CalibrationFrame==0 | phase==o.CalibrationFrame);
assert(~isempty(use),'Scan:Phase','没有可用标定帧。')
pick=use(round(linspace(1,numel(use),min(numel(use),o.SampleFrames))));
ref=0;
for i=1:numel(pick)
    im=grayFrame(files(pick(i)));
    if i==1,dims=size(im);end
    assert(isequal(size(im),dims),'Scan:Size','标定图像尺寸不一致。')
    ref=ref+im;
end
ref=ref/numel(pick);
[roi,width]=sites(ref,o);
whole=isempty(width);
if ~whole
    r=(width-1)/2;[dy,dx]=ndgrid(-r:r);
    lin=roi(:,2)+(roi(:,1)-1)*dims(1)+dy(:).'+dx(:).'*dims(1);
end
n=size(roi,1);L=numel(G);C=zeros(numel(files),n);base=0;
for g=1:L
    m=numel(G(g).Files);avg=[];
    if o.StoreMeanImages,avg=zeros(dims);end
    for j=1:m
        im=grayFrame(files(base+j));
        assert(isequal(size(im),dims),'Scan:Size','图像大小不符 %s',files(base+j))
        if whole,C(base+j)=sum(im,'all');
        else,C(base+j,:)=sum(reshape(im(lin),size(lin)),2).';end
        if ~isempty(avg),avg=avg+(im-avg)/j;end
    end
    G(g).MeanImage=avg;G(g).Rows=m;
    G(g).Counts=C(base+(1:m),:);base=base+m;
end
[lim,status]=scan_thresholds(C(use,:),o.Threshold,cycle,o.Review);
R=struct('Root',root,'Source',"images",'Cycle',cycle,'FramePair',pair,'ROI',roi,'ROI0',roi-1,...
    'Width',width,'WholeImage',whole,'ID',0:n-1,'Threshold',lim,'ThresholdStatus',status,...
    'Reference',ref,'X',X(:).','GroupNames',string({G.Name}).');
R.MeanCount=nan(L,n,cycle);R.CountSEM=R.MeanCount;R.Loading=R.MeanCount;
R.FrameSamples=zeros(L,cycle);R.P_1_2=nan(L,n);R.Pairs=zeros(L,1);
for g=1:L
    frame=mod(G(g).Local-1,cycle)+1;shot=floor((G(g).Local-1)/cycle)+1;
    th=lim(:,frame).';counts=G(g).Counts;
    B=double(counts>th);B(isnan(th))=NaN;
    G(g).Frame=frame;G(g).Shot=shot;G(g).Bits=B;
    for k=1:cycle
        sel=frame==k;m=nnz(sel);R.FrameSamples(g,k)=m;
        if m==0,continue;end
        R.MeanCount(g,:,k)=mean(counts(sel,:),1);
        if m>1,R.CountSEM(g,:,k)=std(counts(sel,:),0,1)/sqrt(m);end
        R.Loading(g,:,k)=100*mean(B(sel,:),1);
    end
    if cycle>1
        a=find(frame==pair(1));b=find(frame==pair(2));
        [~,ia,ib]=intersect(shot(a),shot(b));R.Pairs(g)=numel(ia);
        first=B(a(ia),:);second=B(b(ib),:);
        R.P_1_2(g,:)=100*sum(first.*second,1)./sum(first,1);
    end
end
R.Groups=G;R.P1=R.Loading(:,:,pair(1));R.P2=R.Loading(:,:,pair(2));
R.Summary=table(R.GroupNames,X(:),[G.Rows].',R.FrameSamples, ...
    reshape(mean(R.MeanCount,2),L,cycle),reshape(mean(R.Loading,2,'omitnan'),L,cycle),...
    'VariableNames',{'Folder','Variable','Images','FramesPerPhase','MeanCountPerSite','LoadingPct'});
if strlength(o.SaveCalibration)>0
    assert(~whole,'Scan:Calibration','全图统计不保存点位。')
    ROI=roi;WIDTH=width;Threshold=lim;ThresholdStatus=status;
    file=o.SaveCalibration;
    if ~endsWith(lower(file),".mat"),file=file+".mat";end
    assert(~isfile(file),'Scan:Exists','标定文件已存在，请选择新文件名。')
    save(file,'ROI','WIDTH','Threshold','ThresholdStatus')
end
if o.Plot,plotScan(R);end
end

function [G,X]=discover(root,pattern,values)
d=dir(root);dirs=string({d([d.isdir]).name});dirs=dirs(~startsWith(dirs,"."));
G=struct('Name',{},'Value',{},'Files',{},'Local',{});
for name=[reshape(dirs,1,[]),""]
    if name=="" && ~isempty(G),break;end
    list=dir(fullfile(root,name,pattern));list=list(~[list.isdir]);names=string({list.name});
    mask=endsWith(lower(names),[".tif",".tiff",".png",".bmp",".jpg",".jpeg"]) & ...
        ~startsWith(names,".") & ~strcmpi(names,"atomroi_mean_image.tif");
    names=names(mask);
    if isempty(names),continue;end
    keys=regexprep(cellstr(lower(names)),'\d+','${sprintf(''%026.0f'',str2double($0))}');
    [~,order]=sort(keys);names=names(order);
    local=(1:numel(names)).';
    token=regexpi(cellstr(names),'^(?:.*[_-])?(?:frame|img|image)?[_-]?(\d+)\.[^.]+$','tokens','once');
    if all(~cellfun(@isempty,token))
        nums=cellfun(@(v)str2double(v{1}),token(:));
        if all(diff(nums)>0)
            local=nums-nums(1)+1;
            if any(diff(nums)>1),warning('Scan:Gap','组 %s 中有跳号，保留帧间隔。',name);end
        end
    end
    label=name;
    if name==""
        val=0;label=".";
    else
        tok=regexp(char(name),'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?','match','once');
        val=str2double(tok);
        if isempty(val),val=NaN;end
    end
    G(end+1)=struct('Name',label,'Value',val,'Files',fullfile(root,name,names(:)),'Local',local); %#ok<AGROW>
end
assert(~isempty(G),'Scan:Empty','请选择包含图片或一级变量子目录的文件夹。')
X=[G.Value].';
if ~isempty(values)
    assert(numel(values)==numel(X)&&all(isfinite(values(:))),'Scan:Variables','请按目录名顺序为每组提供一个变量值。')
    X=values(:);
elseif any(~isfinite(X))
    warning('Scan:Name','部分目录没有数值，全部使用目录顺序。可以指定 Variables。')
    X=(1:numel(G)).';
end
[X,order]=sort(X);G=G(order);
for i=1:numel(G),G(i).Value=X(i);end
end

function im=grayFrame(path)
[im,map]=imread(path);
if ~isempty(map),im=ind2rgb(im,map);end
im=double(im);
if size(im,3)==3,im=im(:,:,1)*.2989+im(:,:,2)*.5870+im(:,:,3)*.1141;end
assert(ismatrix(im) && all(isfinite(im),'all'),'Scan:Image','无法读取有效灰度值 %s',path)
end

function [roi,width]=sites(ref,o)
width=o.Width;roi=o.ROI;mode="numeric";
if ischar(roi)||isstring(roi)
    mode=string(roi);
    if mode=="whole",roi=(fliplr(size(ref))+1)/2;width=[];return;end
    if ~ismember(mode,["auto","manual"])
        assert(isfile(mode),'Scan:ROI','找不到 ROI 文件 %s',mode)
        if endsWith(lower(mode),".mat")
            s=load(mode,'-mat');roi=s.ROI;
            if isempty(width)&&isfield(s,'WIDTH'),width=s.WIDTH;end
        else
            t=readtable(mode,'VariableNamingRule','preserve');
            if all(ismember({'id','x','y','width_px'},t.Properties.VariableNames))
                t=sortrows(t,'id');
                assert(isequal(t.id(:),(0:height(t)-1).'),'Scan:ROI','ID 须从 0 连续编号。')
                a=[t.x t.y];roi=floor(a)+(a-floor(a)>.5 | (a-floor(a)==.5 & mod(floor(a),2)==1))+1;
                if isempty(width),width=unique(t.width_px);end
            else
                roi=readmatrix(mode);
            end
        end
    end
end
if isempty(width),width=5;end
validateattributes(width,{'numeric'},{'scalar','integer','positive','odd','finite'})
if mode=="auto"
    try
        roi=pybsi_find_roi(ref,o.PeakCount,o.Grid,o.Vertical,o.Reverse);
    catch err
        if ~o.Review || strcmp(err.identifier,'Scan:Cancel'),rethrow(err);end
        answer=questdlg(err.message,'PyBSI 自动寻峰失败','手动点选','全图','取消','手动点选');
        if strcmp(answer,'手动点选')
            mode="manual";
        elseif strcmp(answer,'全图')
            width=[];roi=(fliplr(size(ref))+1)/2;return
        else
            error('Scan:Cancel','已取消。')
        end
    end
end
if mode=="manual",roi=pickSites(ref);end
assert(isnumeric(roi)&&size(roi,2)==2&&~isempty(roi)&&all(isfinite(roi),'all'),'Scan:ROI','ROI 必须为非空 N×2 矩阵。')
roi=round(double(roi));half=(width-1)/2;
while o.Review
    f=showSites(ref,roi,width);
    answer=questdlg(sprintf('共 %d 点，请核对顺序和位置。',size(roi,1)),'ROI 核对','使用','重新点选','取消','使用');
    if isgraphics(f),close(f);end
    if strcmp(answer,'使用'),break;end
    if ~strcmp(answer,'重新点选'),error('Scan:Cancel','已取消。');end
    roi=pickSites(ref);
end
assert(all(roi-half>=1 & roi+half<=fliplr(size(ref)),'all'),'Scan:Bounds','ROI 超出图像边界，请减小边长或重新选点。')
assert(size(unique(roi,'rows'),1)==size(roi,1),'Scan:Duplicate','存在重复 ROI。')
end

function roi=pickSites(im)
f=figure('Name','选择 ROI','Color','w');
imagesc(im);axis image;colormap gray;title('按 ID 顺序左键选点，回车完成');hold on
roi=zeros(0,2);
while isgraphics(f)
    [x,y,button]=ginput(1);
    if isempty(button),break;end
    if button==1
        roi(end+1,:)=round([x,y]); %#ok<AGROW>
        plot(x,y,'r+');text(x+1,y,string(size(roi,1)-1),'Color','c')
    end
end
if isgraphics(f),close(f);end
assert(~isempty(roi),'Scan:Cancel','未选择点位。')
end

function f=showSites(im,roi,width)
f=figure('Name','标定平均图','Color','w');
imagesc(im);axis image;colormap gray;colorbar;hold on
if ~isempty(width)
    for i=1:size(roi,1)
        rectangle('Position',[roi(i,:)-width/2,width,width],'EdgeColor',[0 1 .7])
        text(roi(i,1)+width/2,roi(i,2)-width/2,string(i-1),'Color','y','FontSize',8)
    end
end
title('标定平均图与 ROI')
end

function plotScan(R)
showSites(R.Reference,R.ROI,R.Width);
hasBits=any(isfinite(R.Threshold),'all');showPair=hasBits && R.Cycle>1;
figure('Name','扫描结果','Color','w')
tiledlayout(1,1+hasBits+showPair)
nexttile;hold on
for k=1:R.Cycle
    y=mean(R.MeanCount(:,:,k),2);plot(R.X,y,'o-','DisplayName',"F"+k);
end
grid on;xlabel('变量');ylabel('平均积分 / 点');legend('Location','best')
if hasBits
    nexttile;hold on
    for k=1:R.Cycle
        plot(R.X,mean(R.Loading(:,:,k),2,'omitnan'),'o-','DisplayName',"F"+k)
    end
    grid on;xlabel('变量');ylabel('占据率 (%)');ylim([0 100]);legend('Location','best')
end
if showPair
    nexttile;plot(R.X,mean(R.P_1_2,2,'omitnan'),'o-');grid on;ylim([0 100])
    xlabel('变量');ylabel(sprintf('F%d → F%d 原位存活率 (%%)',R.FramePair))
end
if numel(R.ID)>1
    figure('Name','各点积分','Color','w')
    imagesc(R.MeanCount(:,:,R.FramePair(1)).');colorbar
    ylabel('ROI ID');xlabel('变量组（按数值排序）');title('各点平均积分')
    if numel(R.ID)<=30,yticks(1:numel(R.ID));yticklabels(string(R.ID));end
    if numel(R.X)<=25,xticks(1:numel(R.X));xticklabels(string(R.X));end
end
end

