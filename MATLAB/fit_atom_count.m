function F = fit_atom_count(Xs, P_1_2, model, varargin)
%FIT_ATOM_COUNT Fit site columns and the pointwise mean independently.
%   [R,v] = batch_atom_count(d,'Plot',false);
%   F = fit_atom_count(v.Xs,v.P_1_2,'gaussian');
%   F = fit_atom_count(R.X,R.P_1_2,'lorentzian','CenterRange',[-1 1]);
%   F = fit_atom_count(R.X,R.P_1_2,'dampedcos','FrequencyRange',[.1 .3]);
%   F = fit_atom_count(R.X,R.P_1_2,'gausscos');
%   F = fit_atom_count(R.X,R.P_1_2,'raman','T',20,'FrequencyRange',[.01 .04]);
%   F = fit_atom_count(Xs,P_1_2,'expdecay');  % B+A*exp(-t/tau)
%   F = fit_atom_count(Xs,P_1_2,'exprise');   % B+A*(1-exp(-t/tau))
%   F = fit_atom_count(Xs,P_1_2,'expgrowth'); % B+A*exp(t/tau)
% Exponential fits use t=Xs-F.TimeOrigin, with the first selected X as origin.
%   F = fit_atom_count(Xs,P_1_2,'multigaussian','NumPeaks',3);
%   F = fit_atom_count(Xs,P_1_2,'multilorentzian','Limits',struct('Center1',[-2 -3 -1]));
%   F = fit_atom_count([],counts,'doublegaussian','Bins',50);
%   F = fit_atom_count(centers,frequency,'doublepoisson','BinEdges',edges);
% Use ordinary frequency throughout. Pair MHz with us, kHz with ms, Hz with s.
% Raman: B+A*fR^2/q^2*sin(pi*T*q)^2, q=hypot(f-f0,fR). T is fixed.
% Cosine: B+A*exp(-(t/tau)^n)*cos(2*pi*f*t+phi), n=1 or 2.
% Use doublegaussian_scan or doublelorentzian for general two-peak XY data.
% poisson_scan and doublepoisson_scan use integer X and arbitrary Y.
% poisson, doublepoisson and doublegaussian accept raw counts or bin frequencies.
% Spectral widths are FWHM. Last column of F.FitY is the fit to F.MeanY.
% Requires base MATLAB only. Missing observations are omitted per trace.

% Old binned calls keep their semantics. An explicit scan request also accepts the short model names.
if isscalar(string(model)) && any(lower(string(model))==["doublegaussian","doublepoisson","poisson"])
    idx=find(strcmpi(varargin(1:2:end),'DataType'),1);
    if ~isempty(idx)
        kind=validatestring(varargin{2*idx},{'scan','histogram'});
        varargin(2*idx-1:2*idx)=[];
        if strcmp(kind,'scan'),model=lower(string(model))+"_scan";end
    end
end
if isscalar(string(model)) && any(lower(string(model))==["doublegaussian","doublepoisson","poisson"])
    F=fit_atom_histogram(Xs,P_1_2,lower(string(model)),varargin{:});
    if nargout==0, disp(F.Summary); end
    return
end
p = inputParser;
p.PartialMatching = false;
addParameter(p,'Shared',{});
addParameter(p,'Previous',[]);
addParameter(p,'NumPeaks',2);
addParameter(p,'T',[]);
addParameter(p,'FrequencyRange',[]);
addParameter(p,'CenterRange',[]);
addParameter(p,'Limits',struct()); % field -> [initial lower upper], NaN = automatic
addParameter(p,'Sigma',[]);
addParameter(p,'Quality',[0.7 0.5 0]); % R2, SE/scale, additional minimum X count
addParameter(p,'MeanSeed',false);
addParameter(p,'XRange',[]);
addParameter(p,'Plot',true);
addParameter(p,'Checkpoint',[]);
parse(p,varargin{:});
o = p.Results;
checkpoint=o.Checkpoint;o=rmfield(o,'Checkpoint');
previous=o.Previous;o=rmfield(o,'Previous');
if isempty(o.Shared),o.Shared={};else,o.Shared=cellstr(string(o.Shared));end
model = lower(string(model));
if model=="doublegaussian_scan",model="multigaussian";o.NumPeaks=2;end
if model=="doublelorentzian",model="multilorentzian";o.NumPeaks=2;end
pois=any(model==["poisson_scan","doublepoisson_scan"]);
assert(isscalar(model) && ismember(model,["multigaussian","multilorentzian","poisson_scan","doublepoisson_scan","gaussian","lorentzian","dampedcos","gausscos","raman","expdecay","exprise","expgrowth"]), ...
    'AtomFit:Model','模型可选 doublegaussian_scan、doublelorentzian、poisson_scan、doublepoisson_scan、poisson、multigaussian、multilorentzian、gaussian、lorentzian、dampedcos、gausscos、raman、expdecay、exprise、expgrowth、doublegaussian、doublepoisson。')
multi=pois || any(model==["multigaussian","multilorentzian"]);
stride=3;
if pois
    stride=2;o.NumPeaks=1+double(model=="doublepoisson_scan");
elseif multi
    validateattributes(o.NumPeaks,{'numeric'},{'real','scalar','integer','finite','>=',2})
    o.NumPeaks=double(o.NumPeaks);
    assert(o.NumPeaks<=1000,'峰数超出支持范围')
end
isExp = any(model==["expdecay","exprise","expgrowth"]);
osc = any(model==["dampedcos","gausscos"]);
validateattributes(Xs,{'numeric'},{'vector','real','nonempty'})
validateattributes(P_1_2,{'numeric'},{'2d','real','nonempty'})
x = double(Xs(:));
Y = double(P_1_2);
if isvector(Y) && numel(Y)==numel(x), Y=Y(:); end
assert(size(Y,1)==numel(x),'AtomFit:Shape','P_1_2 每行对应一个 Xs 值，每列对应一个点位。')
for key = {'FrequencyRange','CenterRange','XRange'}
    v = o.(key{1});
    if isempty(v), continue; end
    validateattributes(v,{'numeric'},{'real','vector','finite','numel',2,'increasing'})
    o.(key{1}) = double(v(:).');
end
if model=="raman"
    validateattributes(o.T,{'numeric'},{'scalar','real','finite','positive'},mfilename,'T')
    o.T=double(o.T);
else
    assert(isempty(o.T),'AtomFit:Option','T 仅用于 raman 模型。')
end
assert(isempty(o.FrequencyRange) || ((osc || model=="raman") && o.FrequencyRange(1)>0), ...
    'AtomFit:Option','FrequencyRange 用于振荡或拉曼频率，请指定正数区间。')
assert(~(osc || isExp) || isempty(o.CenterRange),'AtomFit:Option','时间模型不使用 CenterRange。')
use = isfinite(x);
if ~isempty(o.XRange), use=use & x>=o.XRange(1) & x<=o.XRange(2); end
sigma=o.Sigma;
if ~isempty(sigma)
    assert(isequal(size(sigma),size(Y)),'Sigma must match input data')
    sigma=sigma(use,:);
    assert(all(sigma(isfinite(Y(use,:)))>0 & isfinite(sigma(isfinite(Y(use,:))))),'Invalid Sigma')
end
x=x(use); Y=Y(use,:);
if pois
    assert(all(x>=0 & x==fix(x)),'AtomFit:Poisson','泊松扫描横坐标必须为非负整数，连续扫描请使用高斯或洛伦兹模型。')
end
assert(~isempty(x),'AtomFit:Range','拟合区间内没有有效 Xs。')
assert(~osc || all(x>=0),'AtomFit:Time','振荡模型需要非负时间，时间原点为 t=0。')
Y(~isfinite(Y))=NaN;
n=size(Y,2);
F.Model=model;
F.Options=o;
F.X=x;
F.Y=Y;
F.NSites=sum(isfinite(Y),2);
F.MeanY=mean(Y,2,'omitnan');
F.MeanSEM=std(Y,0,2,'omitnan')./sqrt(F.NSites);
F.MeanSEM(F.NSites<2)=NaN;
data=[Y F.MeanY];
if ~isempty(sigma)
    sigma(~isfinite(Y))=NaN;
    sigma=[sigma sqrt(sum(sigma.^2,2,'omitnan'))./F.NSites];
end

origin=0;
if multi
    fields={'Offset'};
    perPeak={'Amplitude','Center','FWHM'};
    if pois,perPeak={'Amplitude','Mu'};end
    for j=1:o.NumPeaks
        fields=[fields strcat(perPeak,num2str(j))];
    end
    gapErr=nan(n+1,o.NumPeaks-1);
elseif isExp
    origin=min(x);
    F.TimeOrigin=origin;
    fields={'Offset','Amplitude','Tau'};
elseif osc
    fields={'Offset','Amplitude','Frequency','Tau','Phase'};
elseif model=="raman"
    fields={'Offset','Amplitude','Center','RabiFrequency'};
else
    fields={'Offset','Amplitude','Center','FWHM'};
end
m=numel(fields);
coef=nan(n+1,m); se=coef;
r2=nan(n+1,1); rmse=r2;
samples=sum(isfinite(data),1).';
status=repmat("ok",n+1,1);
F.FitX=linspace(min(x),max(x),max(801,10*numel(unique(x)))).';
if pois,F.FitX=unique(x);end
F.FitY=nan(numel(F.FitX),n+1);
F.Residual=nan(size(data));
if multi,F.PeakY=nan(numel(F.FitX),o.NumPeaks,n+1);end
quality=repmat("失败",n+1,1);reason=strings(n+1,1);
assert(numel(o.Quality)==3 && all(isfinite(o.Quality)) && o.Quality(2)>0 && o.Quality(3)>=0,'Invalid quality settings')
assert(all(ismember(fieldnames(o.Limits),fields)),'约束参数与模型不匹配')
hit=false(n+1,1);F.Reused=false(n+1,1);
assert(isempty(o.Shared) || (~multi && all(ismember(o.Shared,fields))),...
    'AtomFit:Shared','共享参数只适用于单峰、振荡、指数与拉曼模型，请检查参数名称。')
if isempty(o.Shared) && isstruct(previous) && isfield(previous,'BoundHits') && ...
        previous.Model==model && isequal(previous.X,x) && isequal(size(previous.Y),size(Y)) && ...
        isequaln(rmfield(previous.Options,'Sigma'),rmfield(o,'Sigma')) && ...
        isequal(size(previous.Options.Sigma),size(o.Sigma))
    same=all((previous.Y==Y) | (isnan(previous.Y) & isnan(Y)),1);
    if ~isempty(o.Sigma)
        oldS=previous.Options.Sigma;
        same=same & all(oldS==o.Sigma | (isnan(oldS) & isnan(o.Sigma)),1);
    end
    if ~o.MeanSeed || all(same)
        F.Reused=[same all(same)].';
        rows=find(F.Reused);
        coef(rows,:)=previous.Summary{rows,fields};se(rows,:)=previous.Summary{rows,strcat(fields,'SE')};
        status(rows)=previous.Summary.Status(rows);hit(rows)=previous.BoundHits(rows);
        if multi
            for g=1:o.NumPeaks-1,gapErr(rows,g)=previous.Summary.(sprintf('Spacing%dSE',g))(rows);end
        end
    end
end
for k=[n+1 1:n]
    if ~isempty(checkpoint),checkpoint();end
    if F.Reused(k),continue;end
    good=isfinite(data(:,k));
    xx=x(good); yy=data(good,k);
    if numel(unique(xx))<max(m+1,o.Quality(3))
        status(k)="有效扫描值不足";
        continue
    end
    if max(yy)-min(yy)<=eps(max(abs(yy)))*10
        status(k)="数据无变化";
        continue
    end
    boundsHit=false;
    if multi
        sd=ones(size(yy));seed=[];
        if ~isempty(sigma),sd=sigma(good,k);end
        if o.MeanSeed && k<=n && all(isfinite(coef(end,:))),seed=coef(end,:);end
        [b,e,flag,boundsHit,ge]=solvePeaks(xx,yy,sd,seed,model,o,fields);
        if ~isempty(ge),gapErr(k,:)=ge;end
    elseif isExp
        [b,e,flag]=solveExponential(xx-origin,yy,model,max(x)-origin);
    else
        [b,e,flag]=solveTrace(xx,yy,model,o,osc);
    end
    status(k)=flag;
    if isempty(b), continue; end
    if ~multi && (~isempty(sigma) || ~isempty(fieldnames(o.Limits)) || o.MeanSeed)
        sd=ones(size(yy));
        if ~isempty(sigma),sd=sigma(good,k);end
        seed=[];
        if o.MeanSeed && k<=n && all(isfinite(coef(end,:))),seed=coef(end,:);end
        [b,e,boundsHit,converged]=refineTrace(xx-origin,yy,sd,b,seed,model,o,fields,~isempty(sigma));
        if ~converged,status(k)="约束拟合未收敛";continue;end
    end
    coef(k,:)=b; se(k,:)=e;hit(k)=boundsHit;
end
if ~isempty(o.Shared)
    [coef,se,hit,F.Joint]=jointTraces(x,Y,sigma,coef,se,hit,fields,model,o,origin);
end
F.BoundHits=hit;
for k=1:n+1
    b=coef(k,:);e=se(k,:);boundsHit=hit(k);
    if any(~isfinite(b)),continue;end
    good=isfinite(data(:,k));xx=x(good);yy=data(good,k);
    residual=yy-curve(xx-origin,b,model,o.T);
    F.Residual(good,k)=residual;
    rmse(k)=sqrt(mean(residual.^2));
    r2(k)=1-sum(residual.^2)/sum((yy-mean(yy)).^2);
    F.FitY(:,k)=curve(F.FitX-origin,b,model,o.T);
    if multi
        [~,Jpeak]=peakCurve(F.FitX,b,model);
        F.PeakY(:,:,k)=Jpeak(:,2:stride:end).*b(2:stride:end);
    end
    if status(k)=="ok"
        why=strings(0,1);
        if r2(k)<o.Quality(1),why(end+1)="R² 偏低";end
        if boundsHit,why(end+1)="触及边界";end
        scale=abs(b);scale(1)=max(scale(1),abs(b(2)));
        if osc,scale(5)=pi;end
        if pois
            if o.NumPeaks==2 && b(5)-b(3)<sqrt(b(3))+sqrt(b(5)),why(end+1)="峰重叠";end
        elseif multi
            centers=b(3:3:end); widths=b(4:3:end);
            scale(3:3:end)=widths;
            if any(widths<median(diff(unique(xx)))),why(end+1)="峰宽小于步长";end
            if any(centers-widths/2<min(xx) | centers+widths/2>max(xx)),why(end+1)="半高点覆盖不足";end
            if any(diff(centers)<(widths(1:end-1)+widths(2:end))/2),why(end+1)="峰重叠";end
        elseif ~osc && ~isExp
            scale(3)=abs(b(4));
            if b(3)<=min(xx) || b(3)>=max(xx),why(end+1)="中心位于边界或范围外";end
            if model~="raman"
                if b(4)<median(diff(unique(xx))),why(end+1)="峰宽小于步长";end
                if b(3)-b(4)/2<min(xx) || b(3)+b(4)/2>max(xx),why(end+1)="半高点覆盖不足";end
            end
        end
        if any(~isfinite(e) | e>o.Quality(2)*max(scale,eps)),why(end+1)="参数误差大";end
        quality(k)="正常";
        if ~isempty(why),quality(k)="复核";reason(k)=strjoin(why," / ");end
    end
end
label=["ID"+string((0:n-1).');"Mean"];
F.Summary=[table(label,samples,status,r2,rmse,'VariableNames', ...
    {'Trace','N','Status','R2','RMSE'}),array2table(coef,'VariableNames',fields), ...
    array2table(se,'VariableNames',strcat(fields,'SE'))];
if multi
    for j=1:o.NumPeaks-1
        key=sprintf('Spacing%d',j);
        F.Summary.(key)=coef(:,stride*j+3)-coef(:,stride*(j-1)+3);
        F.Summary.([key 'SE'])=gapErr(:,j);
    end
elseif isExp
    F.Summary.Rate=1./coef(:,3);
    F.Summary.RateSE=se(:,3)./coef(:,3).^2;
elseif osc || model=="raman"
    if osc, f=coef(:,3); else, f=coef(:,4); end
    F.Summary.Period=1./f;
    if model=="raman"
        F.Summary.PiTime=0.5./f;
        F.Summary.HalfPiTime=0.25./f;
    end
end
reason(quality=="失败")=status(quality=="失败");
F.Summary.Quality=quality;F.Summary.Reason=reason;
F.Sites=F.Summary(1:n,:);
F.Mean=F.Summary(end,:);
if o.Plot, drawFits(F,data); end
if nargout==0, disp(F.Summary); end
end

function [b,se,status]=solveExponential(t,y,model,fullSpan)
% Profile out offset and amplitude. Anchor growth at the last observation
% during optimization so the regression basis never exceeds one.
b=[]; se=[]; status="趋势不符或未收敛";
span=max(t)-min(t);
grid=linspace(log(fullSpan/span/300),log(fullSpan/span*1000),121);
cost=arrayfun(@loss,grid);
[best,i]=min(cost);
if ~isfinite(best), return; end
[z,sse]=fminbnd(@loss,grid(max(1,i-1)),grid(min(end,i+1)), ...
    optimset('TolX',1e-10,'Display','off'));
if best<sse, z=grid(i); sse=best; end
[~,c]=loss(z);
tau=span*exp(z);
if model=="expgrowth"
    b=[c(1) c(2)*exp(-max(t)/tau) tau];
elseif model=="exprise"
    amplitude=c(2)*exp(min(t)/tau);
    b=[c(1)-amplitude amplitude tau];
else
    b=[c(1) c(2)*exp(min(t)/tau) tau];
end
se=nan(1,3);
if ~all(isfinite(b)) || b(2)<=0
    b=[]; status="外推超出范围"; return
end
status="ok";
if min(z-grid(1),grid(end)-z)<1e-6
    status="参数到达边界"; return
end
[h,dh]=exponentialShape(t,tau,model);
J=[ones(size(t)) h b(2)*dh];
norms=sqrt(sum(J.^2,1));
if any(~isfinite(norms) | norms==0) || rcond((J./norms).'*(J./norms))<1e-12
    status="参数难以区分"; return
end
[~,U]=qr(J./norms,0);
se=sqrt(sse/(numel(t)-3)*sum((U\eye(3)).^2,2)).'./norms;

    function [v,coeff]=loss(q)
        scale=span*exp(q);
        if model=="expgrowth"
            shape=exp((t-max(t))/scale);
        else
            shape=exp((min(t)-t)/scale);
            if model=="exprise", shape=-shape; end
        end
        coeff=[ones(size(t)) shape]\y;
        v=Inf;
        if coeff(2)>0
            v=sum((y-coeff(1)-coeff(2)*shape).^2);
        end
    end
end

function [h,dh]=exponentialShape(t,tau,model)
if model=="expgrowth"
    h=exp(t/tau);
    dh=-h.*(t/tau)/tau;
else
    h=exp(-t/tau);
    dh=h.*(t/tau)/tau;
    if model=="exprise"
        h=-expm1(-t/tau);
        dh=-dh;
    end
end
end

function [b,se,status]=solveTrace(x,y,model,o,osc)
% Variable projection: solve baseline and signed amplitude (or quadratures)
% by linear least squares. Search only two nonlinear parameters.
b=[]; se=[]; status="未收敛";
u=unique(x);
span=u(end)-u(1);
dx=median(diff(u));
if osc
    bounds=o.FrequencyRange;
    if isempty(bounds), bounds=[.1/span .5/dx]; end
    scale=[span;span];
    origin=0;
    slow=[dx/5 100*span];
    widths=span*[.1 .35 1 5];
    count=min(2001,max(41,ceil(8*span*diff(bounds))+1));
else
    bounds=o.CenterRange;
    if isempty(bounds), bounds=[u(1) u(end)]; end
    origin=u(1);
    scale=[1/span;span];
    count=min(301,max(41,2*numel(u)+1));
    if model=="raman"
        slow=o.FrequencyRange;
        if isempty(slow), slow=[.01 1.5]/o.T; end
        widths=linspace(slow(1),slow(2),min(161,max(13,ceil(10*diff(slow)*o.T)+1)));
        count=min(601,max(count,ceil(diff(bounds)*o.T*5)+1));
    else
        slow=[min(diff(u))/5 10*span];
        widths=logspace(log10(dx),log10(span),8);
    end
end
% Normalize coordinates so MHz carrier offsets and short pulse durations
% do not set the stopping tolerance. Log scale enforces positive width/tau.
lo=[(bounds(1)-origin)*scale(1),log(slow(1)/scale(2))];
hi=[(bounds(2)-origin)*scale(1),log(slow(2)/scale(2))];
centers=linspace(bounds(1),bounds(2),count);
if ~osc
    [~,j]=sort(abs(y-median(y)),'descend');
    centers=unique([centers x(j(1:min(8,end))).']);
    centers=centers(centers>=bounds(1) & centers<=bounds(2));
end
[a,w]=ndgrid((centers-origin)*scale(1),log(widths/scale(2)));
seeds=[a(:) w(:)];
score=inf(size(a));
for j=1:size(seeds,1)
    score(j)=loss(seeds(j,:));
end
% Start at distinct minima to avoid choosing only a single oscillation alias.
mins=score<=[inf(1,size(score,2));score(1:end-1,:)] & ...
     score<=[score(2:end,:);inf(1,size(score,2))];
score(~mins)=Inf;
[~,order]=sort(score(:));
best=Inf;
options=optimset('Display','off','MaxIter',450,'MaxFunEvals',900,'TolX',1e-9,'TolFun',1e-12);
tried=zeros(0,2);
for j=order.'
    if ~isfinite(score(j)) || size(tried,1)>=6, break; end
    z=seeds(j,:);
    if any(all(abs(tried-z)<[.03 .35],2)), continue; end
    tried(end+1,:)=z; %#ok<AGROW>
    [q,cost,exitflag]=fminsearch(@loss,z,options);
    if exitflag>0 && cost<best
        best=cost;
        optimum=q;
    end
end
if ~isfinite(best),return;end
[~,linear,v]=loss(optimum);
if osc
    b=[linear(1) hypot(linear(2),linear(3)) v atan2(-linear(3),linear(2))];
else
    b=[linear.' v];
end
se=nan(size(b)); status="ok";
if any(min(optimum-lo,hi-optimum)<1e-6)
    status="参数到达边界";
    return
end
% Local linearized covariance, assuming independent equal-variance errors.
J=zeros(numel(x),numel(b));
steps=abs(b);
if ~osc, steps(3)=span; end
steps=max(steps*1e-5,eps(abs(b))*32);
steps(1:2)=max(steps(1:2),1e-6);
if osc, steps(5)=1e-5; end
for ii=1:numel(b)
    plus=b; minus=b;
    plus(ii)=plus(ii)+steps(ii);
    minus(ii)=minus(ii)-steps(ii);
    J(:,ii)=(curve(x,plus,model,o.T)-curve(x,minus,model,o.T))/(plus(ii)-minus(ii));
end
norms=sqrt(sum(J.^2,1));
if any(norms==0) || rcond((J./norms).'*(J./norms))<1e-12
    status="参数难以区分";
    return
end
[~,U]=qr(J./norms,0);
se=sqrt(best/(numel(x)-numel(b))*sum((U\eye(numel(b))).^2,2)).'./norms;

    function [value,c,physical]=loss(z)
        if any(z<lo | z>hi)
            value=Inf;
            return
        end
        physical=[origin+z(1)/scale(1) scale(2)*exp(z(2))];
        H=basis(x,physical,model,o.T);
        D=[ones(size(x)) H];
        [Q,R]=qr(D,0);
        if rcond(R)<1e-12
            value=Inf;
            return
        end
        c=R\(Q.'*y);
        value=sum((y-D*c).^2);
    end
end

function H=basis(x,v,model,T)
a=v(1); w=v(2);
switch model
    case "gaussian"
        H=exp(-4*log(2)*((x-a)/w).^2);
    case "lorentzian"
        H=1./(1+4*((x-a)/w).^2);
    case "raman"
        q=hypot(x-a,w);
        H=(w./q).^2.*sin(pi*T*q).^2;
    otherwise
        decay=exp(-(x/w).^(1+(model=="gausscos")));
        H=decay.*[cos(2*pi*a*x) sin(2*pi*a*x)];
end
end

function y=curve(x,b,model,T)
if numel(b)>5 || endsWith(model,"poisson_scan"),y=peakCurve(x,b,model);return;end
if numel(b)==3
    y=b(1)+b(2)*exponentialShape(x,b(3),model);
    return
end
H=basis(x,b(3:4),model,T);
if numel(b)==5
    H=H*[cos(b(5));-sin(b(5))];
end
y=b(1)+b(2)*H;
end

function drawFits(F,data)
n=size(data,2)-1;
for first=[0 1:16:n]
    last=min(first+15,n);
    figure('Name',char("原子拟合 · "+F.Model),'Color','w')
    if first==0
        errorbar(F.X,F.MeanY,F.MeanSEM,'o','LineStyle','none','Color',[.2 .45 .72])
        hold on
        plot(F.X,F.MeanY,'.','Color',[.1 .3 .6])
        selected=n+1;
    else
        side=ceil(sqrt(last-first+1));
        tiledlayout(ceil((last-first+1)/side),side,'TileSpacing','compact','Padding','compact')
        selected=first:last;
    end
    for k=selected
        if first>0
            nexttile
            plot(F.X,data(:,k),'o','MarkerSize',3,'Color',[.15 .4 .68])
            hold on
        end
        if isfield(F,'PeakY')
            plot(F.FitX,F.PeakY(:,:,k)+F.Summary.Offset(k),'--')
        end
        plot(F.FitX,F.FitY(:,k),'-','Color',[.8 .25 .08],'LineWidth',1.5)
        grid on
        row=F.Summary(k,:);
        if row.Status~="ok"
            title(row.Trace+" · "+row.Status,'Interpreter','none')
        elseif endsWith(F.Model,"poisson_scan")
            title(sprintf('%s   mu= %s   R^2=%.4f',char(row.Trace),num2str(row{1,startsWith(row.Properties.VariableNames,'Mu') & ~endsWith(row.Properties.VariableNames,'SE')},'%.4g '),row.R2))
        elseif ismember(F.Model,["multigaussian","multilorentzian"])
            title(sprintf('%s   %d peaks   R^2=%.4f',char(row.Trace),F.Options.NumPeaks,row.R2))
        elseif isfield(F,'TimeOrigin')
            title(sprintf('%s   \\tau=%.5g   R^2=%.4f',char(row.Trace),row.Tau,row.R2))
        elseif ismember(F.Model,["dampedcos","gausscos"])
            title(sprintf('%s   f=%.6g   \\tau=%.4g',char(row.Trace),row.Frequency,row.Tau))
        elseif F.Model=="raman"
            title(sprintf('%s   f_0=%.7g   f_R=%.5g',char(row.Trace),row.Center,row.RabiFrequency))
        else
            title(sprintf('%s   f_0=%.7g   FWHM=%.5g',char(row.Trace),row.Center,row.FWHM))
        end
        if first==0
            if endsWith(F.Model,"poisson_scan"),xlabel('k');elseif isfield(F,'TimeOrigin') || any(F.Model==["dampedcos","gausscos"]),xlabel('时间');else,xlabel('频率');end
            ylabel('平均 P_{1→2} (%)')
        end
    end
end
end

function F = fit_atom_histogram(Xs, Y, model, varargin)
%FIT_ATOM_HISTOGRAM Two-component binned maximum likelihood, base MATLAB.
% F = fit_atom_count([],counts,'doublegaussian','Bins',50);
% F = fit_atom_count(centers,frequency,'doublepoisson','BinEdges',edges);
% Empty Xs selects individual observations, one column per site. Otherwise
% each column contains bin frequencies. The last fit uses mean frequencies.
p=inputParser;
addParameter(p,'Plot',true);
addParameter(p,'Normalization','count');
addParameter(p,'Bins',[]);
addParameter(p,'BinEdges',[]);
addParameter(p,'Checkpoint',[]);
parse(p,varargin{:});
o=p.Results;
checkpoint=o.Checkpoint;o=rmfield(o,'Checkpoint');
singleP=strcmp(model,'poisson');isP=singleP || strcmp(model,'doublepoisson');
validateattributes(Y,{'numeric'},{'real','2d','nonempty'})
Y=double(Y);
edges=double(o.BinEdges(:));
if ~isempty(edges)
    validateattributes(edges,{'double'},{'real','finite','increasing','vector'})
    assert(numel(edges)>1 && isempty(o.Bins),'AtomFit:Bins','BinEdges 与 Bins 不能同时使用。')
end
if isempty(Xs)
    if isvector(Y), Y=Y(:); end
    a=Y(isfinite(Y));
    assert(~isempty(a),'AtomFit:Empty','没有有效 count。')
    if isP
        assert(all(a>=0 & a==fix(a)),'AtomFit:Poisson','泊松分布需要非负整数 count。')
    end
    if isempty(edges)
        count=o.Bins;
        if isempty(count)
            if isP, count=min(256,max(a)-min(a)+1); else, count=50; end
        end
        validateattributes(count,{'numeric'},{'scalar','integer','positive','finite'})
        if isP
            step=ceil((max(a)-min(a)+1)/count);
            edges=(min(a)-.5:step:max(a)+step-.5).';
        else
            [~,edges]=histcounts(a,count);
            edges=edges(:);
        end
    end
    assert(min(a)>=edges(1) && max(a)<=edges(end),'AtomFit:Range','BinEdges 未覆盖全部原始 count。')
    data=zeros(numel(edges)-1,size(Y,2));
    for k=1:size(Y,2)
        data(:,k)=histcounts(Y(isfinite(Y(:,k)),k),edges).';
    end
    x=edges(1:end-1)+diff(edges)/2;
else
    validateattributes(Xs,{'numeric'},{'vector','finite','real','increasing'})
    assert(isempty(o.Bins),'AtomFit:Bins','已生成的直方图请传入 BinEdges 或等宽箱中心。')
    x=double(Xs(:));
    if isvector(Y), Y=Y(:); end
    data=Y;
    assert(size(data,1)==numel(x) && all(isfinite(data(:)) & data(:)>=0), ...
        'AtomFit:Histogram','每行对应一个箱，频数须为非负有限数。')
    if isempty(edges)
        dx=diff(x);
        assert(~isempty(dx) && max(abs(dx-median(dx)))<=1e-8*median(dx)+32*eps(max(abs(x))), ...
            'AtomFit:Bins','非等宽直方图请提供 BinEdges。')
        edges=[x(1)-dx(1)/2; x(1:end-1)+dx/2; x(end)+dx(end)/2];
    end
    assert(numel(edges)==numel(x)+1 && all(x>=edges(1:end-1) & x<=edges(2:end)), ...
        'AtomFit:Bins','箱边界和箱中心不一致。')
end
n=size(data,2);
F.Model=string(model);
F.Options=o;
F.Options.Normalization=validatestring(o.Normalization,{'count','probability','pdf'});
F.X=x; F.Y=data; F.BinEdges=edges;
F.MeanY=mean(data,2);
F.MeanSEM=std(data,0,2)/sqrt(n);
if n==1, F.MeanSEM(:)=NaN; end
allData=[data F.MeanY];
F.FitX=x;
F.Component1=nan(size(allData)); F.Component2=F.Component1;
values=nan(n+1,6); errors=values;
status=repmat("ok",n+1,1);
total=sum(allData,1).';
r2=nan(n+1,1); rmse=r2;
if isP
    % histcounts uses [left,right) except for the closed last bin.
    cut=max(0,ceil(edges));
    cut(end)=max(0,floor(edges(end))+1);
    assert(~any(any(data(diff(cut)==0,:)>0)),'AtomFit:Poisson','非空箱必须含非负整数。')
    x0=(cut(1:end-1)+cut(2:end)-1)/2;
else
    cut=edges; x0=x;
end
for k=1:n+1
    if ~isempty(checkpoint),checkpoint();end
    y=allData(:,k);
    if singleP
        if total(k)<=0,status(k)="有效箱不足";continue;end
        if isempty(Xs)
            if k<=n,raw=Y(:,k);else,raw=Y(:);end
            mu=mean(raw(isfinite(raw)));muSE=sqrt(mu/total(k));
        else
            if nnz(diff(cut)>0)<2,status(k)="有效箱不足";continue;end
            score=@(m)-sum(y.*log(max(poissonMass(m,cut,true),realmin)));
            [mu,~,exitCode]=fminbnd(score,0,cut(end),optimset('TolX',1e-10,'Display','off'));
            if exitCode<=0,status(k)="未收敛";continue;end
            if score(0)<=score(mu),mu=0;end
            step=max(1e-6,1e-5*mu);left=max(0,mu-step);
            pr=poissonMass(mu,cut,true);
            dp=(poissonMass(mu+step,cut,true)-poissonMass(left,cut,true))/(mu+step-left);
            good=pr>1e-12;
            info=total(k)*sum(dp(good).^2./pr(good));
            muSE=NaN;if info>0 && mu>0,muSE=1/sqrt(info);end
        end
        h1=total(k)*poissonMass(mu,cut,~isempty(Xs));h2=zeros(size(h1));
        pars=[mu sqrt(mu) 1 NaN NaN 0];err=nan(1,6);err(1)=muSE;
        if mu>0,err(2)=muSE/(2*sqrt(mu));end
        msg="ok";
    elseif total(k)<=0 || nnz(y)<3 || nnz(diff(cut)>0)<(6-2*isP)
        status(k)="有效箱不足";
        continue
    else
        [pars,err,h1,h2,msg]=mixtureFit(x0,y,cut,isP);
    end
    status(k)=msg;
    if isempty(pars), continue; end
    values(k,:)=pars; errors(k,:)=err;
    F.Component1(:,k)=h1; F.Component2(:,k)=h2;
    residual=y-h1-h2;
    rmse(k)=sqrt(mean(residual.^2));
    if var(y)>0, r2(k)=1-sum(residual.^2)/sum((y-mean(y)).^2); end
end
F.FitY=F.Component1+F.Component2;
F.Residual=allData-F.FitY;
labels=["ID"+string((0:n-1).');"Mean"];
fields={'Mu1','Sigma1','Weight1','Mu2','Sigma2','Weight2'};
F.Summary=[table(labels,total,status,r2,rmse,'VariableNames',{'Trace','N','Status','R2','RMSE'}), ...
    array2table(values,'VariableNames',fields),array2table(errors,'VariableNames',strcat(fields,'SE'))];
if singleP
    F.Summary=F.Summary(:,{'Trace','N','Status','R2','RMSE','Mu1','Sigma1','Mu1SE','Sigma1SE'});
    F.Summary.Properties.VariableNames(6:9)={'Mu','Sigma','MuSE','SigmaSE'};
end
F.Sites=F.Summary(1:n,:);
F.Mean=F.Summary(end,:);
if o.Plot, plotDistributions(F,allData); end
if nargout==0, disp(F.Summary); end
end

function pr=poissonMass(mu,cut,conditional)
C=zeros(size(cut));valid=cut>0;
C(valid)=gammainc(mu*ones(nnz(valid),1),cut(valid),'upper');
pr=max(diff(C),0);
if conditional,pr=pr/max(sum(pr),realmin);end
end

function [pars,err,h1,h2,msg]=mixtureFit(x,y,edges,isP)
% Conditional on the displayed bins, fit the observed multinomial frequencies.
pars=[]; err=nan(1,6); h1=[]; h2=[]; msg="未收敛";
N=sum(y);
w=y/N;
lo=edges(1); span=edges(end)-lo;
minSD=min(diff(edges))/4;
cw=cumsum(w); cm=cumsum(w.*x);
sep=(cm-cw*cm(end)).^2./max(cw.*(1-cw),eps);
sep(cw<=0 | cw>=1-1e-12)=0;
[~,split]=max(sep);
starts=unique([split,find(cw>=.2,1),find(cw>=.5,1),find(cw>=.8,1)]);
opts=optimset('Display','off','MaxIter',1400,'MaxFunEvals',2600,'TolX',1e-8,'TolFun',1e-9);
best=Inf;
for j=starts
    left=(1:numel(x)).'<=j;
    if ~any(y(~left)>0),continue;end
    alpha=sum(w(left));
    mu1=sum(w(left).*x(left))/alpha;
    mu2=sum(w(~left).*x(~left))/(1-alpha);
    guess=[(mu1-lo)/span (mu2-lo)/span log(alpha/(1-alpha))];
    if ~isP
        sd1=sqrt(sum(w(left).*(x(left)-mu1).^2)/alpha);
        sd2=sqrt(sum(w(~left).*(x(~left)-mu2).^2)/(1-alpha));
        guess=[guess log(max([sd1 sd2],2*minSD)/span)]; %#ok<AGROW>
    end
    [z,val,flag]=fminsearch(@loss,guess,opts);
    if flag>0 && val<best, opt=z; best=val; end
end
if ~isfinite(best),return;end
[prob,pars,h1,h2]=predict(opt);
msg="ok";
if min(pars([3 6]))<1e-4 || (~isP && min(pars([2 5]))<1.001*minSD) || ...
        opt(1)<1e-6 || opt(2)>1-1e-6 || opt(2)-opt(1)<1e-5
    msg="参数到达边界"; return
end
% Expected multinomial information and delta method. Average histogram
% represents one average site's count total, not the sum over all sites.
J=zeros(numel(x),numel(opt)); D=zeros(6,numel(opt));
for ii=1:numel(opt)
    step=zeros(size(opt)); step(ii)=1e-6;
    [p1,v1]=predict(opt+step); [p0,v0]=predict(opt-step);
    J(:,ii)=(p1-p0)/2e-6;
    D(:,ii)=(v1-v0).'/2e-6;
end
use=prob>1e-12;
info=N*(J(use,:).'*(J(use,:)./prob(use)));
if any(~isfinite(info(:))) || rcond(info)<1e-11
    msg="参数难以区分"; return
end
err=sqrt(max(0,diag((D/info)*D.'))).';

    function v=loss(z)
        if any(~isfinite(z)) || z(1)<0 || z(1)>=z(2) || z(2)>1 || abs(z(3))>16 || ...
                (~isP && any(z(4:5)<log(minSD/span) | z(4:5)>0))
            v=Inf; return
        end
        pr=predict(z);
        v=-sum(y.*log(max(pr,realmin)));
    end
    function [pr,b,c1,c2]=predict(z)
        mu=lo+span*z(1:2);
        mix=1/(1+exp(-z(3)));
        if isP
            sd=sqrt(mu);
            C=zeros(numel(edges),2);
            valid=edges>0;
            for j2=1:2
                C(valid,j2)=gammainc(mu(j2)*ones(nnz(valid),1),edges(valid),'upper');
            end
        else
            sd=span*exp(z(4:5));
            C=.5*erfc((mu-edges)./(sqrt(2)*sd));
        end
        mass=max(diff(C,1,1),0).*[mix 1-mix];
        mass=mass/sum(mass(:));
        pr=sum(mass,2);
        b=[mu(1) sd(1) mix mu(2) sd(2) 1-mix];
        c1=N*mass(:,1); c2=N*mass(:,2);
    end
end

function plotDistributions(F,data)
n=size(data,2)-1;
for first=[0 1:16:n]
    figure('Name',char("Count · "+F.Model),'Color','w','NumberTitle','off')
    if first==0
        ids=n+1;
    else
        ids=first:min(n,first+15);
        cols=ceil(sqrt(numel(ids)));
        tiledlayout(ceil(numel(ids)/cols),cols,'TileSpacing','compact','Padding','compact')
    end
    for id=ids
        if first>0,nexttile;end
        % Use supplied edges, including variable-width bins.
        stairsX=reshape([F.BinEdges(1:end-1).';F.BinEdges(2:end).'],[],1);
        [factor,yl]=histScale(data(:,id),F.BinEdges,F.Options.Normalization);
        stairsY=repelem(data(:,id).*factor,2);
        patch([stairsX(1);stairsX;stairsX(end)],[0;stairsY;0],[.8 .85 .9],'EdgeColor','none')
        hold on
        if F.Model~="poisson"
        plot(F.X,F.Component1(:,id).*factor,'--','Color',[.12 .45 .7],'LineWidth',1.3)
        plot(F.X,F.Component2(:,id).*factor,'--','Color',[.1 .55 .4],'LineWidth',1.3)
        end
        plot(F.X,F.FitY(:,id).*factor,'-','Color',[.8 .23 .1],'LineWidth',1.6)
        row=F.Summary(id,:);
        if row.Status=="ok" && F.Model=="poisson"
            title(sprintf('%s   mu=%.5g',char(row.Trace),row.Mu))
        elseif row.Status=="ok"
            title(sprintf('%s   \\mu_1=%.4g   \\mu_2=%.4g',char(row.Trace),row.Mu1,row.Mu2))
        else
            title(row.Trace+" · "+row.Status,'Interpreter','none')
        end
        if first==0
            xlabel('ROI count');ylabel(yl)
            if F.Model=="poisson"
                legend('Data','Fit','Location','best','Box','off')
            else
            legend('Data','Low','High','Total','Location','best','Box','off')
            end
        end
        box on
    end
end
end

function [b,se,atLimit,ok]=refineTrace(x,y,sd,start,seed,model,o,fields,known)
% Bounded nonlinear least squares. Fixed coefficients are omitted from the Jacobian.
lo=-inf(size(start));hi=-lo;initial=nan(size(start));
span=max(x)-min(x);
for j=1:numel(fields)
    name=fields{j};
    if strcmp(name,'Center')
        lim=o.CenterRange;if isempty(lim),lim=[min(x) max(x)];end
        lo(j)=lim(1);hi(j)=lim(2);
    elseif ismember(name,{'Frequency','RabiFrequency','Tau','FWHM'})
        lo(j)=eps;
        if ismember(name,{'Frequency','RabiFrequency'}) && ~isempty(o.FrequencyRange)
            lo(j)=o.FrequencyRange(1);hi(j)=o.FrequencyRange(2);
        end
    end
    if isfield(o.Limits,name)
        v=o.Limits.(name);assert(numel(v)==3,'\u9700\u8981\u521d\u503c\u3001\u4e0b\u9650\u548c\u4e0a\u9650')
        initial(j)=v(1);
        if isfinite(v(2)),lo(j)=v(2);end
        if isfinite(v(3)),hi(j)=v(3);end
    end
    if ismember(name,{'Frequency','RabiFrequency','Tau','FWHM'}),lo(j)=max(eps,lo(j));end
end
assert(all(lo<=hi & (isnan(initial) | (initial>=lo & initial<=hi))),'\u53c2\u6570\u8303\u56f4\u6216\u521d\u503c\u9519\u8bef')
free=lo<hi;best=Inf;b=start;ok=false;
se=nan(size(start));atLimit=false;
options=optimset('Display','off','MaxIter',1800,'MaxFunEvals',4000,'TolX',1e-7,'TolFun',1e-9);
for guess=[start;seed].'
    base=guess.';mask=isfinite(initial);base(mask)=initial(mask);
    base=max(lo,min(hi,base));
    scale=max(abs(base),1e-6);
    scale(1:2)=max(max(y)-min(y),1e-6);
    scale(strcmp(fields,'Center'))=span;
    if any(free)
        [z,val,flag]=fminsearch(@objective,ones(1,nnz(free)),options);
    else
        z=[];val=objective(z);flag=1;
    end
    if flag>0 && val<best,b=decode(z);best=val;ok=true;end
end
if ~ok,return;end
atLimit=any(free & min(abs(b-lo),abs(b-hi))<1e-5*scale);
J=zeros(numel(x),nnz(free));ii=0;
for j=find(free)
    ii=ii+1;h=1e-5*scale(j);
    if ismember(fields{j},{'Frequency','RabiFrequency','Tau','FWHM'}),h=min(h,b(j)/4);end
    plus=b;minus=b;plus(j)=b(j)+h;minus(j)=b(j)-h;
    J(:,ii)=(curve(x,plus,model,o.T)-curve(x,minus,model,o.T))./(2*h*sd);
end
se(~free)=0;
if any(free) && rank(J)==nnz(free)
    factor=1;if ~known,factor=best/(numel(x)-nnz(free));end
    se(free)=sqrt(sum(pinv(J).^2,2)*factor);
end
    function v=decode(z)
        v=base;
        if any(free),v(free)=base(free)+(z-1).*scale(free);end
        v=max(lo,min(hi,v));
    end
    function cost=objective(z)
        v=decode(z);
        penalty=0;
        if any(free)
            raw=base(free)+(z-1).*scale(free);
            penalty=sum(((raw-v(free))./scale(free)).^2);
        end
        cost=sum(((y-curve(x,v,model,o.T))./sd).^2)+penalty;
        if ~isfinite(cost),cost=realmax;end
    end
end

function [y,J]=peakCurve(x,b,model)
if endsWith(model,"poisson_scan")
    mu=b(3:2:end);a=b(2:2:end);
    g=exp(x.*log(mu)-mu-gammaln(x+1));
    y=b(1)+g*a.';
    if nargout>1
        J=ones(numel(x),numel(b));J(:,2:2:end)=g;
        J(:,3:2:end)=a.*g.*(x./mu-1);
    end
    return
end
a=b(2:3:end); w=b(4:3:end);
z=(x-b(3:3:end))./w;
if model=="multigaussian"
    g=exp(-4*log(2)*z.^2);
    d=8*log(2)*z.*g;
else
    g=1./(1+4*z.^2);
    d=8*z.*g.^2;
end
y=b(1)+g*a.';
if nargout>1
    J=ones(numel(x),numel(b));
    J(:,2:3:end)=g;
    J(:,3:3:end)=d.*(a./w);
    J(:,4:3:end)=J(:,3:3:end).*z;
end
end

function [b,se,flag,hit,gapSE]=solvePeaks(x,y,sd,seed,model,o,fields)
% Bounded, scaled Levenberg-Marquardt with an analytic Jacobian.
p=o.NumPeaks; m=numel(fields); c=3:3:m; w=c+1; a=c-1;
pois=endsWith(model,"poisson_scan");
if pois,c=3:2:m;w=[];a=c-1;end
b=[];se=[];flag="多峰拟合未收敛";hit=false;gapSE=nan(1,p-1);
[u,~,ix]=unique(x); v=accumarray(ix,y,[],@mean);
span=u(end)-u(1); step=median(diff(u)); amp=max(y)-min(y);
lo=-inf(1,m);hi=-lo;init=nan(1,m);
bounds=o.CenterRange;if isempty(bounds),bounds=[u(1) u(end)];end
lo(c)=bounds(1);hi(c)=bounds(2);if ~pois,lo(w)=min(diff(u))/10;end
for j=1:m
    if ~isfield(o.Limits,fields{j}),continue;end
    t=o.Limits.(fields{j});
    validateattributes(t,{'numeric'},{'real','vector','numel',3})
    init(j)=t(1);
    if isfinite(t(2)),lo(j)=t(2);end
    if isfinite(t(3)),hi(j)=t(3);end
end
if pois,lo(c)=max(lo(c),eps);end
assert(all(lo(w)>0 & hi(w)>0) && all(lo<=hi & (isnan(init) | (init>=lo & init<=hi))),...
    'AtomFit:Bounds','请检查各峰初值、上下限和正峰宽。')
free=lo<hi;
fixed=~free;init(fixed)=lo(fixed);
specified=init(c);specified=specified(isfinite(specified));
assert(all(diff(specified)>0),'AtomFit:Order','请按中心从小到大填写各峰初值。')
% Local extrema, then separated fallback candidates and a uniform start.
smoothV=conv([v(1);v;v(end)],[1 2 1]/4,'valid');
starts=[];
for direction=[1 -1 0]
    score=direction*(smoothV-median(v));
    if direction==0,score=abs(smoothV-median(v));end
    local=find(score>=[-Inf;score(1:end-1)] & score>=[score(2:end);-Inf]);
    [~,ord]=sort(score(local),'descend');
    [~,allIdx]=sort(score,'descend');
    ids=[];
    for k=[local(ord);allIdx].'
        if u(k)<bounds(1) || u(k)>bounds(2),continue;end
        if isempty(ids) || all(abs(u(k)-u(ids))>=min(2*step,span/(3*p)))
            ids(end+1)=k;
        end
        if numel(ids)==p,break;end
    end
    if numel(ids)==p,starts(end+1,:)=sort(u(ids)).';end
end
% Try splitting one broad extremum when peaks are unresolved.
if p==2
    [~,imax]=max(abs(smoothV-median(v)));
    half=abs(smoothV(imax)-median(v))/2;
    l=imax;h=imax;
    while l>1 && abs(smoothV(l)-median(v))>half,l=l-1;end
    while h<numel(u) && abs(smoothV(h)-median(v))>half,h=h+1;end
    starts(end+1,:)=u(l)+(u(h)-u(l))*[.25 .75];
end
starts=unique([starts;bounds(1)+diff(bounds)*(1:p)/(p+1)],'rows','stable');
guesses=seed;
for k=1:size(starts,1)
    t=zeros(1,m);t(c)=starts(k,:);
    mask=isfinite(init);t(mask)=init(mask);
    t=max(lo,min(hi,t));
    if any(diff(t(c))<=0),continue;end
    dist=diff(t(c));
    variants=[.45 1.05];if pois,variants=1;end
    for width=variants
        if ~pois,t(w)=max(step,width*min([Inf dist],[dist Inf]));end
        t(mask)=init(mask);t=max(lo,min(hi,t));
        [~,G]=peakCurve(x,t,model);
        linear=[1 a];linear=linear(free(linear) & ~mask(linear));
        t(linear)=0;
        if ~isempty(linear)
            t(linear)=(pinv(G(:,linear)./sd)*((y-peakCurve(x,t,model))./sd)).';
        end
        guesses(end+1,:)=t;
    end
end
best=Inf;scale=ones(1,m)*amp;scale([c w])=span;
for t=guesses.'
    t=t.';mask=isfinite(init);t(mask)=init(mask);t=max(lo,min(hi,t));
    if any(diff(t(c))<=0),continue;end
    lambda=1e-3;
    for iter=1:120
        [pred,J]=peakCurve(x,t,model);
        r=(y-pred)./sd;cost=r.'*r;
        if ~any(free),b=t;best=cost;break;end
        D=J(:,free)./sd.*scale(free);
        if ~isfinite(cost) || any(~isfinite(D(:))),break;end
        norms=sqrt(sum(D.^2,1));
        norms=max(norms,max([norms eps])*1e-6);
        U=D./norms;
        delta=((U.'*U+lambda*eye(nnz(free)))\(U.'*r))./norms.';
        trial=t;trial(free)=trial(free)+delta.'.*scale(free);
        trial=max(lo,min(hi,trial));
        value=sum(((y-peakCurve(x,trial,model))./sd).^2);
        if all(diff(trial(c))>0) && value<=cost
            t=trial;
            lambda=max(1e-12,lambda/3);
            if cost-value<=1e-10*max(cost,eps) || norm(delta)<1e-8
                if value<best,b=t;best=value;end
                break
            end
        else
            lambda=lambda*8;
            if lambda>1e14,break;end
        end
    end
end
if isempty(b),return;end
if ~any(free),se=zeros(1,m);gapSE=zeros(1,p-1);flag="ok";return;end
[~,J]=peakCurve(x,b,model);J=J(:,free)./sd;
if rank(J)<nnz(free)
    flag="多峰参数不可辨识";b=[];return
end
C=zeros(m);P=pinv(J);
C(free,free)=P*P.';
if isempty(o.Sigma),C=C*(best/(numel(y)-nnz(free)));end
se=sqrt(diag(C)).';
if p==1,hit=any(free & min(abs(b-lo),abs(b-hi))<1e-5*scale);flag="ok";return;end
cc=C(c,c);
gapSE=sqrt(max(0,diag(diff(diff(cc,1,1),1,2)))).';
hit=any(free & min(abs(b-lo),abs(b-hi))<1e-5*scale);
flag="ok";
end

function [factor,yl]=histScale(data,edges,mode)
factor=1;yl='Events';
if ~strcmp(mode,'count')
    factor=1/max(sum(data),realmin);yl='Probability';
    if strcmp(mode,'pdf'),factor=factor./diff(edges(:));yl='PDF';end
end
end

function [coef,se,hit,meta]=jointTraces(x,Y,sigma,coef,se,hit,fields,model,o,origin)
% Joint least squares. Independent solutions initialise the participating sites.
shared=ismember(fields,o.Shared);
ids=find(all(isfinite(coef(1:end-1,:)),2));
assert(numel(ids)>=2,'AtomFit:Shared','联合拟合需要至少两个可独立拟合的点位。')
n=numel(ids);m=numel(fields);index=zeros(n,m);b=[];lower=[];upper=[];scale=[];
span=max(x)-min(x);
for j=1:m
    name=fields{j};lo=-Inf;hi=Inf;step=max(median(abs(coef(ids,j))),1e-6);
    switch name
        case 'Center'
            step=span;lo=min(x);hi=max(x);
            if ~isempty(o.CenterRange),lo=o.CenterRange(1);hi=o.CenterRange(2);end
        case {'Frequency','RabiFrequency','Tau','FWHM'}
            lo=eps;
            if contains(name,'Frequency') && ~isempty(o.FrequencyRange)
                lo=o.FrequencyRange(1);hi=o.FrequencyRange(2);
            end
        case 'Phase'
            step=1;
    end
    if isfield(o.Limits,name)
        bounds=o.Limits.(name);
        if isfinite(bounds(2)),lo=bounds(2);end
        if isfinite(bounds(3)),hi=bounds(3);end
    end
    if ismember(name,{'Frequency','RabiFrequency','Tau','FWHM'}),lo=max(eps,lo);end
    init=coef(ids,j);
    if shared(j)
        if strcmp(name,'Phase'),init=angle(mean(exp(1i*init)));else,init=median(init);end
    end
    pos=numel(b)+(1:numel(init));index(:,j)=pos(:);
    b(pos)=min(hi,max(lo,init));lower(pos)=lo;upper(pos)=hi;scale(pos)=step;
end
free=upper>lower;
obs=Y(:,ids);mask=isfinite(obs);sd=ones(size(obs));
if ~isempty(sigma),sd=sigma(:,ids);end
xx=x-origin;
lambda=1e-3;ok=~any(free);r=resid(b);
for iter=1:120
    if ok,break;end
    J=jac(b);norms=max(sqrt(sum(J.^2,1)),eps);
    U=J./norms;
    d=-((U.'*U+lambda*eye(nnz(free)))\(U.'*r))./norms.';
    trial=b;trial(free)=trial(free)+d.'.*scale(free);
    trial=max(lower,min(upper,trial));rr=resid(trial);
    cost=r.'*r;newCost=rr.'*rr;
    if newCost<=cost
        ok=cost-newCost<1e-10*max(cost,eps) || norm(d)<1e-9;
        b=trial;r=rr;lambda=max(1e-12,lambda/3);
    else
        lambda=lambda*8;if lambda>1e14,break;end
    end
end
assert(ok,'AtomFit:Shared','联合拟合未收敛，请检查共享参数和初值。')
err=zeros(size(b));dof=numel(r)-nnz(free);
if any(free)
    J=jac(b);assert(rank(J)==nnz(free) && dof>0,'AtomFit:Shared','联合拟合参数不可辨识。')
    factor=1;if isempty(sigma),factor=(r.'*r)/dof;end
    err(free)=sqrt(sum(pinv(J).^2,2)*factor).'.*scale(free);
end
coef(ids,:)=b(index);se(ids,:)=err(index);
edge=free & min(abs(b-lower),abs(upper-b))<1e-5*scale;
hit(ids)=any(edge(index),2);
meta=struct('Shared',{fields(shared)},'SiteColumns',ids,'DOF',dof,'WeightedSSE',r.'*r);
    function res=resid(par)
        pred=nan(size(obs));
        for a=1:n,pred(:,a)=curve(xx,par(index(a,:)),model,o.T);end
        res=(obs(mask)-pred(mask))./sd(mask);
    end
    function out=jac(par)
        out=zeros(nnz(mask),nnz(free));k=0;
        for h=find(free)
            k=k+1;plus=par;minus=par;
            stepSize=scale(h)*1e-5;
            plus(h)=min(upper(h),par(h)+stepSize);minus(h)=max(lower(h),par(h)-stepSize);
            out(:,k)=(resid(plus)-resid(minus))*scale(h)/(plus(h)-minus(h));
        end
    end
end