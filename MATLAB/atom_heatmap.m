function [img,x,edges]=atom_heatmap(ax,x,ids,z,scale)
% True scan coordinates. Gaps wider than a typical step remain empty.
x=double(x(:));ids=double(ids(:));
assert(all(isfinite(x)) && numel(x)==size(z,1) && numel(ids)==size(z,2),'Invalid heatmap data')
[x,~,g]=unique(x);
if numel(x)<size(z,1)
    tmp=nan(numel(x),numel(ids));
    for k=1:numel(x),tmp(k,:)=mean(z(g==k,:),1,'omitnan');end
    z=tmp;
else
    z(g,:)=z;
end
u=x;
if strcmp(scale,'log')
    assert(all(x>0),'对数坐标要求所有扫描值大于零。')
    u=log10(x);
end
if numel(x)==1
    h=.5;
else
    d=diff(u);h=min([d;Inf],[Inf;d])/2;h=min(h,median(d)/2);
end
edges=[u-h u+h];if strcmp(scale,'log'),edges=10.^edges;end
if strcmp(scale,'linear') && all(diff(ids)==1) && numel(x)>1 && all(abs(diff(x)-median(diff(x)))<=32*eps(max(abs(x))))
    img=imagesc(ax,x,ids,z.');img.AlphaData=double(isfinite(z.'));
else
    [ii,jj,val]=findValues(z);
    if isempty(val)
        % An entirely masked scan still needs a valid graphics handle.
        lo=NaN;hi=NaN;y=NaN;val=NaN;
    else
        lo=edges(ii,1);hi=edges(ii,2);y=ids(jj(:));
    end
    img=patch(ax,'Vertices',[lo y-.5;hi y-.5;hi y+.5;lo y+.5],...
        'Faces',bsxfun(@plus,(1:numel(y))',numel(y)*(0:3)),...
        'FaceVertexCData',val,'FaceColor','flat','EdgeColor','none');
end
set(ax,'XScale',scale,'YDir','normal','XLim',[edges(1,1) edges(end,2)],'YLim',[min(ids)-.5 max(ids)+.5])
end
function [i,j,v]=findValues(z)
[i,j]=find(isfinite(z));v=reshape(z(isfinite(z)),[],1);
end
