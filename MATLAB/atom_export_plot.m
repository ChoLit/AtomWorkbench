function variable=atom_export_plot(ax,file,openEditor)
%ATOM_EXPORT_PLOT Export one axes as a standalone editable function and MAT.
% name=atom_export_plot(ax,'my_scan.m',false) also publishes the data in base.
assert(isscalar(ax) && isgraphics(ax,'axes'),'请右键选择要导出的坐标轴。')
variable='';
D=snapshot(ax); % Freeze the displayed data before the save dialog allows live updates.
if nargin<3,openEditor=nargin<2;end
interactive=nargin<2 || isempty(file);
if interactive
    [name,folder]=uiputfile('*.m','保存绘图函数和配套数据',['atom_plot_' datestr(now,'yyyymmdd_HHMMSS') '.m']);
    if isequal(name,0),return;end
    file=fullfile(folder,name);
end
[folder,base,ext]=fileparts(char(file));
assert(isvarname(base) && (isempty(ext) || strcmpi(ext,'.m')),...
    '请使用有效 MATLAB 函数名，如 my_scan.m，文件名不能包含空格或减号。')
if isempty(folder),folder=pwd;end
[ok,attr]=fileattrib(folder);assert(ok && attr.directory,'保存目录不存在。')
folder=attr.Name;file=fullfile(folder,[base '.m']);dataFile=fullfile(folder,[base '_data.mat']);
if isfile(dataFile)
    if ~interactive,error('配套 MAT 已存在，请换一个文件名。');end
    answer=questdlg(['覆盖配套文件 ' dataFile ' ？'],'导出绘图','覆盖','取消','取消');
    if ~strcmp(answer,'覆盖'),return;end
elseif ~interactive && isfile(file)
    error('绘图文件已存在，请换一个文件名。')
end
publish=~isdeployed && ~isappdata(groot,'AtomWorkbenchIsolated');
if publish,variable=atom_workspace_name('AWPlot');end
D.File=file;D.DataFile=dataFile;D.Code=makeCode(D,base,variable);
tempM=[tempname(folder) '.m'];tempData=[tempname(folder) '.mat'];
clean=onCleanup(@()discard(tempM,tempData));
save(tempData,'D','-v7.3')
fid=fopen(tempM,'w','n','UTF-8');assert(fid>=0,'无法写入绘图文件。')
closer=onCleanup(@()fclose(fid));
fprintf(fid,'%s',D.Code);clear closer
movefile(tempData,dataFile,'f');movefile(tempM,file,'f');
if publish
    assignin('base',variable,D)
    fprintf('已导出 %s 及工作区变量 %s。修改数据后运行 %s(%s)。\n',file,variable,base,variable)
    if openEditor,edit(file);end
end
end

function discard(varargin)
for i=1:nargin
    if isfile(varargin{i}),delete(varargin{i});end
end
end

function p=props(obj,names)
p=struct;
for key=strsplit(names)
    k=key{1};
    if ~isprop(obj,k),continue;end
    value=obj.(k);
    if isenum(value),value=char(value);end
    if isnumeric(value) || islogical(value) || ischar(value) || isstring(value) || iscellstr(value)
        p.(k)=value;
    end
end
end

function D=snapshot(ax)
D=struct;
D.Axes=props(ax,['FontName FontSize FontWeight LineWidth XScale YScale XDir YDir ' ...
    'XGrid YGrid XMinorGrid YMinorGrid GridAlpha Box TickDir TickLabelInterpreter ' ...
    'Color XColor YColor XLim YLim CLim XTickLabelRotation YTickLabelRotation']);
for prefix={'X','Y'}
    for suffix={'Tick','TickLabel'}
        k=[prefix{1} suffix{1}];
        if strcmp(ax.([k 'Mode']),'manual'),D.Axes.(k)=ax.(k);end
    end
end
if strcmp(ax.DataAspectRatioMode,'manual'),D.Axes.DataAspectRatio=ax.DataAspectRatio;end
D.Colormap=colormap(ax);
labels='String Interpreter FontName FontSize FontWeight Color';
for k={'Title','XLabel','YLabel'},D.(k{1})=props(ax.(k{1}),labels);end
D.Colorbar=[];D.Legend=[];
if ~isempty(ax.Colorbar) && strcmp(ax.Colorbar.Visible,'on')
    D.Colorbar=props(ax.Colorbar.Label,labels);
end
if ~isempty(ax.Legend) && strcmp(ax.Legend.Visible,'on')
    D.Legend=props(ax.Legend,'Location Orientation Interpreter FontSize Box NumColumns');
    if strcmp(D.Legend.Location,'none'),D.Legend.Location='best';end
end
D.Series={};objects=flipud(allchild(ax));
lineStyle='Color LineStyle LineWidth Marker MarkerSize MarkerFaceColor MarkerEdgeColor';
for j=1:numel(objects)
    h=objects(j);
    if ~isprop(h,'Type') || ~isprop(h,'Visible') || strcmp(h.Visible,'off'),continue;end
    typ=lower(char(h.Type));
    switch typ
        case {'line','stair'}
            data='XData YData';style=lineStyle;
        case 'errorbar'
            data='XData YData YNegativeDelta YPositiveDelta XNegativeDelta XPositiveDelta';
            style=[lineStyle ' CapSize'];
        case 'constantline'
            data='Value';style='Color LineStyle LineWidth Label Interpreter LabelVerticalAlignment LabelHorizontalAlignment';
            typ=[char(h.InterceptAxis) 'line'];
        case 'bar'
            data='XData YData';style='BarWidth BaseValue FaceColor EdgeColor FaceAlpha LineWidth';
        case 'histogram'
            data='Data BinEdges';style='Normalization FaceColor FaceAlpha EdgeColor EdgeAlpha LineWidth DisplayStyle';
        case 'scatter'
            data='XData YData SizeData CData';style='Marker MarkerFaceColor MarkerEdgeColor MarkerFaceAlpha MarkerEdgeAlpha LineWidth';
        case 'image'
            data='XData YData CData AlphaData';style='CDataMapping AlphaDataMapping';
        case 'patch'
            data='Faces Vertices FaceVertexCData';style='FaceColor EdgeColor FaceAlpha LineWidth CDataMapping';
        case 'text'
            if isequal(h,ax.Title) || isequal(h,ax.XLabel) || isequal(h,ax.YLabel) || isequal(h,ax.ZLabel) || isempty(h.String),continue;end
            data='String Units Position';style='HorizontalAlignment VerticalAlignment FontName FontSize FontWeight Color Interpreter Rotation';
        otherwise
            continue
    end
    s=props(h,data);s.Type=typ;
    s.Style=props(h,[style ' DisplayName Tag HandleVisibility']);
    D.Series{end+1}=s;
end
assert(~isempty(D.Series),'当前图没有可导出的图层。')
end

function code=makeCode(D,base,variable)
lines={sprintf('function [fig,ax,h] = %s(D)',base),...
    '% Press Run to load the adjacent MAT file. No workbench is required.',...
    '% Pass a modified data structure to draw your own version.'};
if ~isempty(variable),lines{end+1}=sprintf('%% Example: [fig,ax,h] = %s(%s);',base,variable);end
lines=[lines,{'if nargin==0',...
    sprintf('    data=load(fullfile(fileparts(mfilename(''fullpath'')),''%s_data.mat''),''D'');',base),...
    '    D=data.D;', 'end','',...
    'fig=figure(''Color'',''w'');','ax=axes(''Parent'',fig);hold(ax,''on'');',...
    'h=gobjects(numel(D.Series),1);','colormap(ax,D.Colormap);'}];
for i=1:numel(D.Series)
    s=D.Series{i};
    switch s.Type
        case 'line',call='plot(ax,s.XData,s.YData)';
        case 'stair',call='stairs(ax,s.XData,s.YData)';
        case 'bar',call='bar(ax,s.XData,s.YData)';
        case 'errorbar'
            if isempty(s.XNegativeDelta) && isempty(s.XPositiveDelta)
                call='errorbar(ax,s.XData,s.YData,s.YNegativeDelta,s.YPositiveDelta)';
            else
                call='errorbar(ax,s.XData,s.YData,s.YNegativeDelta,s.YPositiveDelta,s.XNegativeDelta,s.XPositiveDelta)';
            end
        case 'histogram',call='histogram(ax,s.Data,s.BinEdges)';
        case 'scatter',call='scatter(ax,s.XData,s.YData,s.SizeData,s.CData)';
        case 'image',call='image(ax,''XData'',s.XData,''YData'',s.YData,''CData'',s.CData,''AlphaData'',s.AlphaData)';
        case 'patch',call='patch(ax,''Vertices'',s.Vertices,''Faces'',s.Faces,''FaceVertexCData'',s.FaceVertexCData)';
        case 'xline',call='xline(ax,s.Value)';
        case 'yline',call='yline(ax,s.Value)';
        case 'text',call='text(ax,''Units'',s.Units,''Position'',s.Position,''String'',s.String)';
        otherwise,error('Unsupported plot object.')
    end
    title=s.Type;
    if isfield(s.Style,'DisplayName') && ~isempty(s.Style.DisplayName)
        title=[title '  ' regexprep(char(s.Style.DisplayName),'[\r\n]+',' ')];
    end
    lines=[lines,{'',sprintf('%% Layer %d: %s',i,title),sprintf('s=D.Series{%d};',i),...
        sprintf('h(%d)=%s;',i,call),sprintf('set(h(%d),s.Style);',i)}]; %#ok<AGROW>
end
lines=[lines,{'','% Change limits, labels and fonts here.',...
    'set(ax,D.Axes);','set(ax.Title,D.Title);','set(ax.XLabel,D.XLabel);','set(ax.YLabel,D.YLabel);',...
    'if ~isempty(D.Colorbar), cb=colorbar(ax);set(cb.Label,D.Colorbar);end',...
    'if ~isempty(D.Legend), lg=legend(ax,''show'');set(lg,D.Legend);end',...
    '% Example: set(ax,''FontSize'',12); xlim(ax,''auto''); ylim(ax,''auto'');',...
    '% Example for a curve: set(h(1),''LineWidth'',2,''Color'',[0 .35 .7]);',...
    '% Example: exportgraphics(ax,''figure.png'',''Resolution'',300);','end',''}];
code=strjoin(lines,newline);
end
