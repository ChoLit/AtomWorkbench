function t=atom_rearrangement(r,ids,rule,count)
% F2 success and paired later-frame survival, before any shot gate.
% Pass the unfiltered result and original site IDs, or a workbench item.
if nargin<3,rule='filled';end
if nargin<4,count=[];end
assert(ismember(string(rule),["filled","strict","varlist","fixed"]),'未知的重排列判据。')
byCount=ismember(string(rule),["varlist","fixed"]);
if isfield(r,'R')
    item=r;r=item.R;
    if nargin<2 || isempty(ids)
        ids=r.ID;
        if isfield(item,'Filter'),ids=setdiff(ids,sscanf(strrep(strrep(item.Filter{2},',',' '),'，',' '),'%f'),'stable');end
    end
    if isfield(item,'Original'),r=item.Original;end
elseif nargin<2 || isempty(ids)
    ids=r.ID;
end
t=table();
if byCount,ids=r.ID;end
if r.Cycle<2 || isempty(ids),return;end
if strcmp(rule,'fixed')
    assert(isscalar(count) && ismember(count,0:numel(ids)),'固定数量必须是 0 到全阵列点位数之间的整数。')
elseif strcmp(rule,'varlist')
    assert(all(ismember(r.X(:),0:numel(ids))),'VarList 必须是 0 到全阵列点位数之间的整数，请切换判据。')
end
[ok,cols]=ismember(ids,r.ID);
assert(all(ok) && numel(unique(ids))==numel(ids),'分析点位 ID 无效。')
frames=3:r.Cycle;
if isempty(frames),frames=NaN;end
out=nan(numel(r.Groups)*numel(frames),16+3*numel(ids));
for j=1:numel(r.Groups)
    g=r.Groups(j);shot=g.Shot(:);phase=g.Frame(:);
    total=numel(unique(shot));base=find(phase==2);b=g.Bits(base,cols);
    goal=numel(ids);
    if strcmp(rule,'fixed'),goal=count;elseif strcmp(rule,'varlist'),goal=r.X(j);end
    good=all(isfinite(b),2);passed=sum(b==1,2)==goal;
    if strcmp(rule,'strict')
        good=all(isfinite(g.Bits(base,:)),2);
        passed=passed & sum(g.Bits(base,:)==1,2)==goal;
    end
    success=base(good & passed);n=numel(success);
    for k=1:numel(frames)
        ix=(j-1)*numel(frames)+k;
        out(ix,1:8)=[r.X(j) frames(k) total total-numel(base) nnz(~good) n 100*n/total goal];
        if isnan(frames(k)),continue;end
        later=find(phase==frames(k));
        [~,a,h]=intersect(shot(success),shot(later));
        initial=g.Bits(success(a),cols)==1;z=g.Bits(later(h),cols);
        valid=sum(initial & isfinite(z),1);retained=sum(initial & z==1,1);
        paired=nnz(all(~initial | isfinite(z),2));complete=nnz(all(~initial | z==1,2));
        out(ix,9:end)=[paired n-paired sum(valid) sum(retained) complete ...
            100*sum(retained)/sum(valid) 100*complete/paired 100*complete/total 100*retained./valid valid retained];
        if goal==0,out(ix,13)=0;out(ix,15:16)=NaN;end
    end
end
names={'VarList','Frame','TotalShots','MissingF2','InvalidF2','SuccessShots','RearrangementPct',...
    'TargetSites','PairedSuccessShots','MissingLater','InitialAtoms','RetainedAtoms','CompleteShots',...
    'AtomSurvivalPct','ArraySurvivalPct','EndToEndPct'};
keys="ID"+ids(:).';
t=array2table(out,'VariableNames',[names cellstr([keys keys+"_N" keys+"_Kept"])]);
t.Rule=repmat(string(rule),height(t),1);
end
