function atom_rearrangement_view(t,axesList,gridTable,xlab,rare,cmap,scale)
% Shared F2-success cohort, one selected follow-up frame.
a=axesList(1);h=axesList(2);s=axesList(3);
x=t.VarList;frame=t.Frame(1);
if any(x<=0),scale='linear';end
for ax=[a s]
    ax.Visible='on';hold(ax,'on');ax.XScale=scale;
    grid(ax,'on');ax.GridAlpha=.14;ax.Box='on';
    xlabel(ax,xlab,'Interpreter','none');ylabel(ax,'概率 (%)')
    ylim(ax,[-2 104])
    if max(x)>min(x)
        limits=[min(x) max(x)];if strcmp(scale,'log'),limits=log10(limits);end
        limits=limits+[-.10 .10]*diff(limits);
        if strcmp(scale,'log'),limits=10.^limits;end
        xlim(ax,limits)
    end
    if numel(unique(x))<=9,ax.XTick=unique(x);end
end
plot(a,x,t.RearrangementPct,'o-','Color',[.04 .34 .71],'MarkerFaceColor','w','LineWidth',1.6)
title(a,'F2 重排列成功率')
if numel(x)<=8
    for i=1:numel(x)
        v=t.RearrangementPct(i);
        text(a,x(i),v+8-16*(v>88),sprintf('%.1f%%',v),'FontSize',8,'Color',[.04 .29 .59],...
            'HorizontalAlignment','center','Interpreter','none')
    end
end
if isnan(frame)
    s.Visible='off';text(s,.5,.5,'当前周期只有 F2，无后续帧','Units','normalized','HorizontalAlignment','center')
else
    title(s,sprintf('F2 → F%d   留存与端到端成功率',frame))
    names={'单原子','整阵列','端到端'};styles={'o-','s--','^:'};
    ys=[t.AtomSurvivalPct t.ArraySurvivalPct t.EndToEndPct];
    for i=1:3
        plot(s,x,ys(:,i),styles{i},'LineWidth',1.4,'MarkerSize',4,'DisplayName',names{i})
    end
    legend(s,'Location','best','Box','off','FontSize',8)
    keys=string(t.Properties.VariableNames);keys=keys(endsWith(keys,'_N'));
    den=t{:,cellstr(keys)};keys=extractBefore(keys,'_N');ids=str2double(extractAfter(keys,'ID'));
    show=sum(den,1)>double(~rare);
    if ~any(show),show=sum(den,1)>0;end
    if any(show)
        ids=ids(show);den=den(:,show);z=t{:,cellstr(keys(show))};n=numel(ids);
        atom_heatmap(h,x,1:n,z,scale);h.Visible='on';h.Color=[.94 .95 .97];h.Box='on';
        h.YDir='reverse';h.YTick=1:max(1,ceil(n/10)):n;h.YTickLabel=string(ids(h.YTick));
        if numel(unique(x))<=9,h.XTick=unique(x);end
        xlabel(h,xlab,'Interpreter','none');ylabel(h,'ID')
        low=min(90,max(0,5*floor(min(z(isfinite(z)))/5)));
        px=getpixelposition(h);detail=px(4)/n>=30;
        caption=sprintf('F%d 原位留存率 (%%)  ·  色阶 %d–100',frame,low);
        if detail,caption=[caption '  ·  (N)'];end
        title(h,caption,'FontSize',9)
        colormap(h,cmap);caxis(h,[low 100])
        if px(4)/n>=16 && n<=8 && numel(x)<=8 && numel(unique(x))==numel(x)
            for i=1:numel(x)
                for j=1:n
                    if ~den(i,j),continue;end
                    color=cmap(1+round((size(cmap,1)-1)*(z(i,j)-low)/(100-low)),:);
                    fg=double(color*[.299;.587;.114]<.52)*[1 1 1];
                    label=sprintf('%.1f',z(i,j));
                    if detail,label=sprintf('%s\n(%d)',label,den(i,j));end
                    text(h,x(i),j,label,'Tag','arrCell','UserData',{label,sprintf('%.1f',z(i,j)),n},...
                        'HorizontalAlignment','center','Color',fg,'FontSize',8,'Interpreter','none')
                end
            end
        else
            title(h,sprintf('F%d 原位留存率 (%%)',frame));colorbar(h);
        end
    else
        text(h,.5,.5,'无可配对的原子','Units','normalized','HorizontalAlignment','center')
    end
end
gridTable.Data=[num2cell(x) cellstr(compose('%d/%d',t.SuccessShots,t.TotalShots)) ...
    cellstr(compose('%.2f',[t.RearrangementPct t.AtomSurvivalPct t.ArraySurvivalPct t.EndToEndPct]))];
gridTable.ColumnName={'变量','成功/总数','成功%','单原子%','整阵列%','端到端%'};
gridTable.FontSize=8+(gridTable.Position(3)>410);
gridTable.ColumnWidth={43 68 54 62 62 62};gridTable.Visible='on';
end
