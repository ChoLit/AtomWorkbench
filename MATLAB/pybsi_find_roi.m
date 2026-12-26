function [roi,xy]=pybsi_find_roi(ref,count,grid,vertical,reverse)
% MATLAB port of AAC.atomfind, AAC.array_roi_2d and peak_job.solve.
% roi: one-based pixel centers. xy: zero-based, unrounded fitted positions.
arguments
    ref (:,:) {mustBeNumeric,mustBeReal}
    count (1,1) double =25
    grid=[]
    vertical (1,1) logical=true
    reverse (1,1) logical=false
end
assert(min(size(ref))>=5 && numel(ref)<=16777216,'Scan:Peaks','图像边长至少 5 像素，面积最多 16 MP。')
a=single(ref);
assert(all(isfinite(a),'all') && max(a(:))>min(a(:)),'Scan:Peaks','图像无对比度或有无效像素。')
if isempty(grid)
    validateattributes(count,{'double'},{'integer','positive','<=',4096})
    window=7;
else
    validateattributes(grid.rows,{'numeric'},{'scalar','integer','>=',2})
    validateattributes(grid.cols,{'numeric'},{'scalar','integer','>=',2})
    count=double(grid.rows)*double(grid.cols);
    assert(count<=1024,'Scan:Grid','二维点数不能超过 1024。')
    window=9;
end
s=blur(a,1)-blur(a,5);
base=median(s(:));mad=median(abs(s(:)-base));
if isempty(grid),noise=5*(1.4826*double(mad));else,noise=7.413*double(mad);end
cut=double(base)+max(noise,.015*double(max(s(:))-base));
mask=s>single(cut) & s==movmax(movmax(s,window,1),window,2);
if isempty(grid)
    xy=linearPeaks(a,s,mask,count);
    if vertical,xy=sortrows(xy,[2 1]);else,xy=sortrows(xy,[1 2]);end
    if reverse,xy=flipud(xy);end
else
    [x,y]=find(mask.');
    assert(numel(x)>=max(4,floor(count/3)),'Scan:Peaks','二维可信峰不足，请增加平均帧数。')
    [~,ord]=sort(s(sub2ind(size(s),y,x)),'ascend');
    idx=ord(end:-1:max(1,end-count+1));
    xy=fitArray([x(idx)-1 y(idx)-1],grid);
end
assert(all(xy>=2 & xy<fliplr(size(a))-2,'all'),'Scan:Peaks','峰位置超出可用范围。')
roi=evenRound(xy)+1;
end

function a=blur(a,sigma)
% SciPy reflect includes both endpoints. Cast after each axis.
r=4*sigma;k=exp(-.5/sigma^2*(-r:r).^2);k=k/sum(k);
for dim=1:2
    n=size(a,1);q=mod(-r:n+r-1,2*n);
    indices=min(q,2*n-1-q)+1;
    a=single(conv2(double(a(indices,:)),k(:),'valid')).';
end
end

function xy=linearPeaks(a,s,mask,n)
mask([1:2 end-1:end],:)=false;mask(:,[1:2 end-1:end])=false;
seeds=find(mask);limit=max(10000,20*n);
peaks=zeros(min(limit,numel(seeds)),3);queue=zeros(numel(seeds),1,'uint32');
h=size(a,1);neighbors=[-h-1 -h -h+1 -1 1 h-1 h h+1];
groups=0;m=0;
for i=1:numel(seeds)
    start=seeds(i);
    if ~mask(start),continue;end
    groups=groups+1;
    assert(groups<=limit,'Scan:Peaks','候选点过多，请检查噪声或缩小相机 ROI。')
    % Collapse each 8-connected plateau to its bounding-box midpoint.
    head=1;tail=1;queue(1)=start;mask(start)=false;
    while head<=tail
        adj=double(queue(head))+neighbors;head=head+1;
        new=adj(mask(adj));mask(new)=false;
        queue(tail+(1:numel(new)))=new;tail=tail+numel(new);
    end
    [yy,xx]=ind2sub(size(a),double(queue(1:tail)));
    x=floor((min(xx)+max(xx))/2);y=floor((min(yy)+max(yy))/2);
    patch=a(y-2:y+2,x-2:x+2);
    w=max(patch(:)-median(patch(:)),0);
    if sum(w)>1.6*double(max(w))
        m=m+1;peaks(m,:)=[double(s(y,x)) x-1 y-1];
    end
end
assert(m>=n,'Scan:Peaks','只找到 %d 个可信峰，需要 %d 个。请检查周期、阱数或增加平均帧数。',m,n)
peaks=sortrows(peaks(1:m,:),[-1 -2 -3]);
if m>n && peaks(n+1,1)>=.95*peaks(n,1)
    error('Scan:Peaks','%d 个候选峰中强度接近，无法可靠选出 %d 个。',m,n)
end
xy=peaks(1:n,2:3);
end

function xy=fitArray(p,g)
nr=double(g.rows);nc=double(g.cols);
dx=p(:,1)-p(:,1).';dy=p(:,2)-p(:,2).';
dist=sqrt(dx.^2+dy.^2);dist(dist==0)=Inf;
spacing=median(min(dist,[],2));
pairs=dist>.65*spacing & dist<1.35*spacing;
assert(nnz(pairs)>=4,'Scan:Peaks','相邻峰对不足，无法估计旋转角。')
theta=angle(mean(exp(4i*atan2(dy(pairs),dx(pairs)))))/4;
axesXY=[cos(theta) -sin(theta);sin(theta) cos(theta)];
if abs(axesXY(1,1))<abs(axesXY(1,2)),axesXY=fliplr(axesXY);end
axesXY=axesXY.*sign(diag(axesXY)).';
uv=p*axesXY;
[u,du]=fitAxis(uv(:,1),nc,spacing);
[v,dv]=fitAxis(uv(:,2),nr,spacing);
[c,r]=ndgrid(0:nc-1,0:nr-1);
sites=[u+c(:)*du v+r(:)*dv]*axesXY.';
[d,id]=min((p(:,1)-sites(:,1).').^2+(p(:,2)-sites(:,2).').^2,[],2);
assert(numel(unique(id(sqrt(d)<.25*min(du,dv))))>=size(p,1)*.85,...
    'Scan:Peaks','二维拟合与峰位置不符，请检查阵列尺寸。')
order=reshape(1:nr*nc,nc,nr);
if option(g,'row_order',"top-to-bottom","bottom-to-top"),order=fliplr(order);end
if option(g,'col_order',"left-to-right","right-to-left"),order=flipud(order);end
if option(g,'major',"rows","columns"),order=order.';end
if option(g,'mode',"row-major","snake"),order(:,2:2:end)=flipud(order(:,2:2:end));end
xy=sites(order(:),:);
end

function tf=option(g,key,default,other)
tf=false;
if isfield(g,key)
    value=string(g.(key));
    assert(isscalar(value)&&ismember(value,[default other]),'Scan:Grid','无效的二维编号参数 %s',key)
    tf=value==other;
end
end

function [origin,step]=fitAxis(values,count,nominal)
% numpy.percentile(values,3), linear interpolation between order statistics.
a=sort(values);t=1+.03*(numel(a)-1);
start=a(floor(t))+(t-floor(t))*(a(ceil(t))-a(floor(t)));
best=Inf;
for delta=linspace(.86*nominal,1.14*nominal,121)
    offsets=linspace(start-.55*delta,start+.55*delta,81);
    q=(values-offsets)/delta;idx=evenRound(q);
    residual=abs(q-idx)*delta;
    scores=mean(min(residual,delta).^2,1)+mean(idx<0 | idx>=count,1)*delta^2;
    [score,j]=min(scores);
    if score<best
        best=score;origin=offsets(j);step=delta;
    end
end
end

function y=evenRound(x)
b=floor(x);y=b+(x-b>.5 | (x-b==.5 & mod(b,2)==1));
end
