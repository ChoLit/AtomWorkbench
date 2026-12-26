function H = plot_atom_count(Xs, P_1_2, mode, varargin)
%PLOT_ATOM_COUNT Plot atom-site probabilities and optional fit_atom_count fits.
%   H = plot_atom_count(Xs,P_1_2,'imagesc','XLabel','Detuning (MHz)');
%   H = plot_atom_count(Xs,P_1_2,'curves','Fit',F,'FitScope','all');
%   H = plot_atom_count(Xs,P_1_2,'both','Fit','raman','FitOptions',{'T',20});
% XTickMode and SiteTickMode default to 'auto'. Use 'all' for dense labels.
% Repeated X values share one numeric curve tick but are averaged for display.
% Each row is one scan group. Columns are sites ID0, ID1, ... .
% Heatmaps use physical X coordinates. XScale accepts linear or log.
% Curves use numeric Xs. The mean fit is fit to the pointwise mean.
if nargin < 3, mode = 'both'; end
mode = validatestring(mode,{'imagesc','curves','both'});
p = inputParser;
p.PartialMatching = false;
addParameter(p,'XScale','linear')
addParameter(p,'XLabel','VarList',@(v)ischar(v) || (isstring(v) && isscalar(v)))
addParameter(p,'Fit',[])
addParameter(p,'FitScope','mean')
addParameter(p,'FitOptions',{},@iscell)
addParameter(p,'CLim',[0 100])
addParameter(p,'Colormap','parula')
addParameter(p,'ShowSEM',false,@(v)islogical(v) && isscalar(v))
addParameter(p,'XTickMode','auto')
addParameter(p,'SiteTickMode','auto')
parse(p,varargin{:})
o = p.Results;
allX = strcmp(validatestring(o.XTickMode,{'auto','all'}),'all');
allSites = strcmp(validatestring(o.SiteTickMode,{'auto','all'}),'all');
scope = validatestring(o.FitScope,{'mean','sites','all'});
validateattributes(o.CLim,{'numeric'},{'real','finite','vector','numel',2,'increasing'})
validateattributes(Xs,{'numeric'},{'vector','real','finite','nonempty'})
validateattributes(P_1_2,{'numeric'},{'2d','real','nonempty'})
x = double(Xs(:));
Y = double(P_1_2);
if isvector(Y) && numel(Y)==numel(x), Y=Y(:); end
assert(size(Y,1)==numel(x),'AtomPlot:Shape','P_1_2 每行对应一个 Xs，每列对应一个点位。')
Y(~isfinite(Y)) = NaN;
n = size(Y,2);
F = o.Fit;
if ~isempty(F)
    assert(~strcmp(mode,'imagesc'),'AtomPlot:Mode','如需叠加拟合曲线，请选 curves 或 both。')
    if ischar(F) || (isstring(F) && isscalar(F))
        F = fit_atom_count(x,Y,F,o.FitOptions{:},'Plot',false);
    else
        assert(isstruct(F) && isscalar(F) && all(isfield(F,{'FitX','FitY','X','Y','Options'})), ...
            'AtomPlot:Fit','Fit 请提供 fit_atom_count 的返回值或模型名。')
        assert(isempty(o.FitOptions),'AtomPlot:Options','FitOptions 只用于按模型名重新拟合。')
        keep = true(size(x));
        bounds = F.Options.XRange;
        if ~isempty(bounds), keep = x>=bounds(1) & x<=bounds(2); end
        assert(isequal(x(keep),F.X(:)) && isequaln(Y(keep,:),F.Y) && ...
            isequal(size(F.FitY),[numel(F.FitX) n+1]),'AtomPlot:Mismatch', ...
            '拟合结果与当前扫描值或点位数据不一致，请检查 F。')
    end
else
    assert(isempty(o.FitOptions),'AtomPlot:Options','请指定 Fit 模型名。')
end

H.Fit = F;
H.MeanY = mean(Y,2,'omitnan');
H.NSites = sum(isfinite(Y),2);
H.MeanSEM = std(Y,0,2,'omitnan')./sqrt(H.NSites);
H.MeanSEM(H.NSites<2) = NaN;
[xs,order] = sort(x);
H.Order = order;
H.Figure = figure('Color','w','Name','Atom sites','NumberTitle','off');
H.Figure.Units='pixels';
screen=availableScreen(H.Figure);
H.Figure.Position(3:4)=min([940 540+240*strcmp(mode,'both')],screen);
movegui(H.Figure,'center')
if strcmp(mode,'both')
    tiledlayout(2,1)
end

if ~strcmp(mode,'curves')
    if strcmp(mode,'both'), ax=nexttile; else, ax=axes('Parent',H.Figure); end
    H.MapAxes = ax;
    scale=validatestring(o.XScale,{'linear','log'});
    [H.Image,axisX,H.Edges]=atom_heatmap(ax,x,0:n-1,Y,scale);
    H.MapX=axisX;
    set(ax,'Color',[.94 .95 .96],'TickDir','out','Box','on')
    colormap(ax,o.Colormap)
    caxis(ax,double(o.CLim(:).'))
    H.Colorbar = colorbar(ax);
    H.Colorbar.Label.String = 'P_{1→2} (%)';
    xlabel(ax,o.XLabel,'Interpreter','none')
    ylabel(ax,'Atom site')
    title(ax,'P_{1→2} by site')
end

if ~strcmp(mode,'imagesc')
    if strcmp(mode,'both'), ax=nexttile; else, ax=axes('Parent',H.Figure); end
    H.CurveAxes = ax;
    hold(ax,'on')
    colors = parula(n+2);
    H.SiteData = gobjects(n,1);
    H.SiteFit = gobjects(n,1);
    H.MeanFit = gobjects(0);
    showSites = ~isempty(F) && ~strcmp(scope,'mean');
    showMean = ~isempty(F) && ~strcmp(scope,'sites');
    for j=1:n
        rgb = .24+.68*colors(j,:);
        H.SiteData(j) = plot(ax,x,Y(:,j),'.','Color',rgb,'MarkerSize',9, ...
            'DisplayName',sprintf('ID %d',j-1));
        if showSites && any(isfinite(F.FitY(:,j)))
            H.SiteFit(j) = plot(ax,F.FitX,F.FitY(:,j),'-','Color',rgb, ...
                'LineWidth',.85,'DisplayName',sprintf('ID %d fit',j-1));
        end
    end
    keys = H.SiteData(1);
    labels = {'Site data'};
    j = find(isgraphics(H.SiteFit),1);
    if ~isempty(j)
        keys(end+1) = H.SiteFit(j);
        labels{end+1} = 'Site fits';
    end
    if showMean && any(isfinite(F.FitY(:,end)))
        H.MeanFit = plot(ax,F.FitX,F.FitY(:,end),'-','LineWidth',2.2,'Color',[.79 .15 .10]);
    end
    if o.ShowSEM
        errorbar(ax,x,H.MeanY,H.MeanSEM,'LineStyle','none','Color',[.12 .15 .21], ...
            'CapSize',4,'HandleVisibility','off')
    end
    H.MeanData = plot(ax,x,H.MeanY,'o','MarkerEdgeColor',[.08 .12 .18], ...
        'MarkerFaceColor','w','LineWidth',1.3,'MarkerSize',5);
    keys(end+1) = H.MeanData;
    labels{end+1} = 'Mean';
    if ~isempty(H.MeanFit)
        keys(end+1) = H.MeanFit;
        labels{end+1} = 'Mean fit';
    elseif showMean
        warning('AtomPlot:NoMeanFit','平均曲线无有效拟合，请检查 F.Mean.Status。')
    end
    grid(ax,'on')
    set(ax,'TickDir','out','Box','on','GridAlpha',.14)
    xlabel(ax,o.XLabel,'Interpreter','none')
    ylabel(ax,'P_{1→2} (%)')
    title(ax,'Site data and mean')
    legend(ax,keys,labels,'Location','northoutside','Orientation','horizontal','NumColumns',min(3,numel(keys)),'Box','off')
    hold(ax,'off')
    % Include the full scan even when the end groups have no valid readings.
    xx=x; yy=Y(:);
    if o.ShowSEM, yy=[yy;H.MeanY-H.MeanSEM;H.MeanY+H.MeanSEM]; end
    if ~isempty(F)
        xx=[xx;F.FitX(:)];
        if showSites, yy=[yy;reshape(F.FitY(:,1:n),[],1)]; end
        if showMean, yy=[yy;F.FitY(:,end)]; end
    end
    padLimits(ax,xx,'XLim')
    padLimits(ax,yy,'YLim')
    if allX
        vals=unique(xs);
        xticks(ax,vals); xticklabels(ax,scanLabels(vals)); xtickangle(ax,45)
    end
end
if isfield(H,'MapAxes')
    map=H.MapAxes;
    labels=scanLabels(axisX);
    drawnow nocallbacks
    H.Figure.SizeChangedFcn=@(~,~)mapTicks(map,axisX,labels,n,allX,allSites);
    mapTicks(map,axisX,labels,n,allX,allSites)
end
end

function dims=availableScreen(fig)
r=groot;
pos=hgconvertunits(fig,r.ScreenSize,r.Units,'pixels',fig);
dims=max([320 260],pos(3:4)-[60 150]);
end

function padLimits(ax,v,prop)
v=v(isfinite(v));
if isempty(v),return;end
lo=min(v); hi=max(v);
pad=max((hi-lo)*.055,8*eps(max(abs(v))));
if hi==lo,pad=max(.5,abs(lo)*.02);end
lims=[lo-pad hi+pad];
if all(isfinite(lims)), ax.(prop)=lims; end
end

function labels=scanLabels(x)
% Increase precision only if two distinct scan values would look identical.
for digits=[7 10 12 15 17]
    labels=cellstr(compose(sprintf('%%.%dg',digits),x));
    if ~any(diff(x)~=0 & strcmp(labels(1:end-1),labels(2:end))),break;end
end
end

function mapTicks(ax,x,labels,n,allX,allSites)
if ~isgraphics(ax),return;end
sz=getpixelposition(ax);
px=ax.FontSize*get(groot,'ScreenPixelsPerInch')/72;
pitch=px*(1.3+.62*max(cellfun(@numel,labels)));
nx=numel(x); ny=n;
if ~allX,nx=tickCount(nx,sz(3),pitch);end
if ~allSites,ny=tickCount(ny,sz(4),1.35*px);end
idx=round(linspace(1,numel(x),nx));
angle=0;
if pitch*nx>sz(3) && nx>1,angle=45;end
set(ax,'XTick',x(idx),'XTickLabel',labels(idx),'XTickLabelRotation',angle,...
    'YTick',round(linspace(0,n-1,ny)))
end

function count=tickCount(total,span,pitch)
% Keep at least one full label width between neighbouring tick centres.
stride=max(1,ceil(total*pitch/max(span,1)));
count=max(min(2,total),1+floor((total-1)/stride));
end
