function [T,status]=scan_thresholds(C,setting,cycle,review)
% Input C has one column per site. NaN means unclassified, not empty.
if nargin<3,cycle=1;end
if nargin<4,review=false;end
n=size(C,2);status=repmat("输入",n,1);
if ischar(setting)||isstring(setting)
    mode=string(setting);
    switch mode
        case "none"
            T=nan(n,cycle);status(:)="仅计数";return
        case "auto"
            T=nan(n,1);
            for i=1:n,[T(i),status(i)]=estimate(C(:,i));end
        otherwise
            assert(isfile(mode),'Scan:Threshold','找不到阈值文件 %s',mode)
            if endsWith(lower(mode),".mat")
                s=load(mode,'-mat');
                if isfield(s,'Threshold'),T=s.Threshold;
                elseif isfield(s,'THRESHOLD'),T=s.THRESHOLD;
                elseif isfield(s,'THRESHOLD1')
                    T=repmat(s.THRESHOLD1(:),1,cycle);
                    for j=2:cycle
                        key=sprintf('THRESHOLD%d',j);
                        if isfield(s,key),T(:,j)=reshape(s.(key),[],1);end
                    end
                else,error('Scan:Threshold','MAT 中需要 Threshold、THRESHOLD 或 THRESHOLD1。')
                end
            else
                t=readtable(mode,'VariableNamingRule','preserve');
                if all(ismember({'id','threshold'},t.Properties.VariableNames))
                    t=sortrows(t,'id');
                    assert(isequal(t.id(:),(0:n-1).'),'Scan:Threshold','阈值 ID 与点位不匹配。')
                    T=t.threshold;
                else,T=readmatrix(mode);end
            end
            status(:)="文件";
    end
else
    T=setting;
end
if isscalar(T),T=repmat(T,n,1);
elseif isvector(T)&&numel(T)==n,T=T(:);end
if size(T,2)==1,T=repmat(T,1,cycle);end
assert(isnumeric(T)&&isreal(T)&&isequal(size(T),[n cycle])&&~any(isinf(T),'all'),...
    'Scan:Threshold','阈值需为单值、每点一个值或点数 × 周期帧数矩阵。')
if review
    while true
        labels=compose("ID %d  |  %s  |  ",(0:n-1).',status)+join(string(T),", ",2);
        [i,ok]=listdlg('ListString',cellstr(labels),'SelectionMode','single', ...
          'PromptString',{'选择一个点查看直方图并修改阈值。','待核点保留 NaN，不计作空阱。'},...
          'OKString','查看 / 修改','CancelString','完成','ListSize',[380 285],'Name','逐点阈值');
        if ~ok,break;end
        f=figure('Color','w','Name',sprintf('ID %d',i-1));
        histogram(C(:,i),40);xlabel('ROI 总 count');ylabel('样本数');hold on
        for x=unique(T(i,:)),if isfinite(x),xline(x,'r--');end,end
        drawnow
        answer=inputdlg('输入统一阈值，或依次输入每帧阈值（空格分隔）','修改当前点',[1 48],{num2str(T(i,:),15)});
        if isgraphics(f),close(f);end
        if isempty(answer),continue;end
        v=str2double(split(strtrim(string(answer{1})))).';
        if ~ismember(numel(v),[1 cycle]) || ~all(isfinite(v))
            uiwait(warndlg('请填入一个有限数值，或按周期填入多个数值。'));continue
        end
        T(i,:)=v;status(i)="手动";
    end
end
if any(isnan(T),'all')
    warning('Scan:Unresolved','以下 ID 阈值待核，保留计数，未判定部分为 NaN：%s',mat2str(find(any(isnan(T),2)).'-1))
end
end

function [v,msg]=estimate(x)
v=NaN;x=sort(double(x(isfinite(x))));n=numel(x);
if n<12,msg="样本不足";return;end
minN=max(3,ceil(n*.05));k=(minN:n-minN).';k=k(x(k)<x(k+1));
if isempty(k),msg="单峰";return;end
s=cumsum(x);lo=s(k)./k;hi=(s(end)-s(k))./(n-k);
[~,ix]=max(k.*(n-k).*(hi-lo).^2);
cut=k(ix);a=x(1:cut);b=x(cut+1:end);
sep=mean(b)-mean(a);
if sep<=4*sqrt((var(a,1)+var(b,1))/2),msg="峰重叠";return;end
% Check for a valley near the decision boundary.
center=(mean(a)+mean(b))/2;
if nnz(abs(x-center)<.12*sep)>.1*n,msg="谷底不清";return;end
v=(a(end)+b(1))/2;msg="自动";
end

