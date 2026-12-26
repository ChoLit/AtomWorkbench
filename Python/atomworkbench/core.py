"""Offline analysis. Frame numbers start at 1, ROI coordinates at 0."""
from pathlib import Path
from collections import defaultdict
import csv, json, re, os, tempfile, zipfile, io
from decimal import Decimal, InvalidOperation
from uuid import uuid4
import numpy as np
from .site_fits import KEYS, derivatives
from .realtime_fit import MODELS, fit_curve, fit_histogram
from .peaks import detect_bright_peaks

def read_json(p):
    return json.loads(p.read_text(encoding='utf-8-sig')) if p.is_file() else {}

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def threshold_auto(c):
    result=[]
    for col in np.asarray(c).T:
        v,n=np.unique(col,return_counts=True)
        if len(v)<2:
            raise ValueError('单峰或数据不足，请指定阈值')
        p=n/n.sum()
        w=p.cumsum()[:-1]
        i=np.argmax(((p*v).cumsum()[:-1]-w*(v@p))**2/(w*(1-w)))
        result.append((v[i]+v[i+1])/2)
    return np.array(result)

def scan_arrays(x,y):
    x=np.asarray(x,float)
    y=np.asarray(y,float)
    if x.ndim>2 or (x.ndim==2 and 1 not in x.shape) or not x.size:
        raise ValueError('Xs 必须是非空向量')
    x=x.ravel()
    if y.ndim==1:
        y=y[:,None]
    if y.ndim!=2 or y.shape[0]!=len(x) or not y.shape[1]:
        raise ValueError(f'数据应为 {len(x)} 行（扫描值）× 点位数，实际形状 {y.shape}。请检查是否需转置。')
    return x,y

def heatmap(x,y,scale='linear'):
    x,y=scan_arrays(x,y)
    if not np.isfinite(x).all():
        raise ValueError('横坐标无效')
    xs,order,g=np.unique(x,return_index=True,return_inverse=True)
    if len(xs)==len(x):
        z=y[order]
    else:
        # One pass over all samples, including irregular scans and repeated X.
        z=np.zeros((len(xs),y.shape[1]))
        count=np.zeros(z.shape,dtype=np.int64)
        valid=np.isfinite(y)
        np.add.at(z,g,np.where(valid,y,0))
        np.add.at(count,g,valid)
        z[count==0]=np.nan
        np.divide(z,count,out=z,where=count>0)
    if scale not in ('linear','log') or (scale=='log' and np.any(xs<=0)):
        raise ValueError('对数轴要求全部变量大于零')
    u=np.log10(xs) if scale=='log' else xs
    d=np.diff(u)
    h=np.minimum(np.minimum(np.r_[d,np.inf],np.r_[np.inf,d]),np.median(d))/2 if len(d) else .5
    bounds=np.column_stack([u-h,u+h])
    return xs,10**bounds if scale=='log' else bounds,z

def average(y,axis=1):
    y=np.asarray(y,float)
    with np.errstate(invalid='ignore',divide='ignore'):
        return np.nansum(y,axis=axis)/np.isfinite(y).sum(axis=axis)

def positive_int(value,label):
    # CSV metadata can be text. Reject fractions before any integer conversion.
    try:
        n=Decimal(str(value))
        if n.is_finite() and 1<=n<=np.iinfo(np.int64).max and n==n.to_integral_value():
            return int(n)
    except (InvalidOperation,ValueError):
        pass
    raise ValueError(f'{label}必须为正整数')

def frame_pair(pair,cycle):
    if not isinstance(pair,(tuple,list,np.ndarray)) or np.ndim(pair)!=1 or len(pair)!=2:
        raise ValueError('请指定两个帧号')
    a,b=(positive_int(k,'帧号') for k in pair)
    if max(a,b)>cycle or (cycle>1 and a==b):
        raise ValueError('帧对与周期不匹配')
    return a,b

IMAGE_EXTENSIONS={'.tif','.tiff','.png','.bmp'}
VARIABLE_DIR=re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?:_\d+)?')

def indexed_rows(path,meta,cfg=None):
    """Validate indices per physical table. Replacement groups may reuse global IDs."""
    seen=set()
    values={}
    pending=[]
    with path.open(encoding='utf-8-sig',newline='') as f:
        rd=csv.reader(f)
        head=next(rd,[])
        il,iv,ix=[head.index(k) for k in ('local_index','var_index','var_value')]
        ig=head.index('global_index') if 'global_index' in head else None
        for row in rd:
            if not row:continue
            if len(row)!=len(head):raise ValueError(f'{path} 第 {rd.line_num} 行不完整')
            if ig is not None:
                gid=int(row[ig])
                if gid<1 or gid in seen:raise ValueError(f'{path} 全局帧号重复或无效 {gid}')
                seen.add(gid)
            vi=int(row[iv])
            if vi<0 or (cfg and vi!=cfg['var_index']):raise ValueError(f'{path} 变量编号不符')
            x=float(row[ix].strip() or 'nan')
            if np.isinf(x):raise ValueError(f'{path} 变量值无效')
            if np.isfinite(x):
                if values.setdefault(vi,x)!=x or (cfg and x!=cfg['var_value']):
                    raise ValueError(f'{path} 变量编号 {vi} 对应的值不一致')
            pending.append((vi,int(row[il]),row))
    if not pending:raise ValueError(f'{path} 尚无完整数据')
    variables=meta.get('variables') or []
    for vi,local,row in pending:
        if vi not in values:
            x=float(cfg['var_value'] if cfg else variables[vi] if vi<len(variables) else vi)
            if not np.isfinite(x):raise ValueError(f'{path} 变量值无效')
            values[vi]=x
        yield head,row,values[vi],vi,local

def batch_atom_count(folder,source='auto',cycle=None,pair=None,roi=None,width=None,threshold=None,sites=25):
    from PIL import Image
    root=Path(folder).resolve()
    if root.name.lower()=='images' and (root.parent/'experiment.json').exists():root=root.parent
    meta=read_json(root/'experiment.json')
    base=root/'images' if (root/'images').is_dir() else root
    numeric=sorted(d for d in base.iterdir() if VARIABLE_DIR.fullmatch(d.name) and d.is_dir())
    sub=[d for d in numeric if (d/'group.json').is_file()]
    if sub or meta.get('storage_layout')=='variable-folders-v1':
        missing=[d.name for d in numeric if d not in sub]
        if missing:raise ValueError('变量目录缺少 group.json：'+', '.join(missing))
        if not sub:raise ValueError('尚无完整变量目录')
    info=[read_json(d/'group.json') for d in sub]
    first=info[0] if info else meta
    if cycle is None:cycle=first.get('cycle',meta.get('cycle',3 if meta else 1))
    cycle=positive_int(cycle,'周期')
    if pair is None:pair=(max(1,min(2,cycle-1)),min(3,cycle))
    pair=frame_pair(pair,cycle)
    tables=sub or [root]
    cal=sorted(rows(root/'ROI.csv'),key=lambda v:int(v['id'])) if (root/'ROI.csv').exists() else []
    saved_roi=first.get('roi') or [[float(r['x']),float(r['y'])] for r in cal]
    saved_width=positive_int(first.get('width',cal[0]['width_px'] if cal else 5),'ROI 边长')
    width=saved_width if width is None else positive_int(width,'ROI 边长')
    if width%2==0:raise ValueError('ROI 边长必须为正奇数')
    if roi is None:roi=saved_roi
    if width!=saved_width or not np.array_equal(roi,saved_roi):
        if source in ('occupancy','counts'):raise ValueError('更改 ROI 或边长需要原图，不能使用旧表')
        if source=='auto':source='images'
    if source=='auto':
        source=next((s for s,f in [('occupancy','occupancy.csv'),('counts','roi_counts.csv')] if (s!='occupancy' or threshold is None) and all((d/f).exists() for d in tables)),'images')
    if source not in ('occupancy','counts','images'):raise ValueError('数据源无效')
    if source=='occupancy' and threshold is not None:raise ValueError('更改阈值需要 counts 或原图')
    ids=None
    groups=defaultdict(list)
    for d,cfg in zip(sub,info):
        if cfg.get('cycle')!=first.get('cycle'):raise ValueError('各组周期不一致')
        if source!='images' and any(cfg.get(k)!=first.get(k) for k in ['roi','width']):raise ValueError('各组 ROI 不一致')
        if source=='occupancy' and cfg.get('threshold')!=first.get('threshold'):raise ValueError('各组阈值不同，请重新分析积分')
        if float(re.sub(r'_\d+$','',d.name))!=cfg['var_value']:raise ValueError('变量目录与组内设置不一致')
    if source!='images':
        for d in tables:
            file=d/('occupancy.csv' if source=='occupancy' else 'roi_counts.csv')
            cfg=info[sub.index(d)] if sub else None
            cols=None
            for head,row,x,vi,local in indexed_rows(file,meta,cfg):
                if cols is None:
                    cols=sorted((int(k[2:]),i) for i,k in enumerate(head) if re.fullmatch('ID[0-9]+',k))
                    keys=[k for k,i in cols]
                    if not keys or len(set(keys))!=len(keys) or (ids is not None and keys!=ids):raise ValueError('ID 列缺失或各组不一致')
                    ids=keys
                groups[x,d.name,vi].append((local,[row[j] for _,j in cols]))
    else:
        def frame(p):
            with Image.open(p) as im:
                ar=np.asarray(im,float)
                if ar.ndim!=2:raise ValueError('只支持灰度图像')
                return ar
        dirs=sub or ([root] if (root/'frames.csv').is_file() else numeric or [base])
        for d in dirs:
            manifest=d/'frames.csv'
            if manifest.exists():
                cfg=info[sub.index(d)] if sub else None
                for head,row,x,vi,local in indexed_rows(manifest,meta,cfg):
                    name=row[head.index('filename')]
                    if not name:raise ValueError('本次实验未保存原图')
                    fn=Path(name)
                    resolved=next((q for q in (d/fn,root/fn,base/fn) if q.is_file()),None)
                    if resolved is None:raise ValueError(f'帧索引对应的原图不存在：{name}')
                    groups[x,d.name,vi].append((local,resolved))
            else:
                x=float(re.sub(r'_\d+$','',d.name)) if d!=base else 0.
                files=sorted([f for f in d.iterdir() if f.suffix.lower() in IMAGE_EXTENSIONS],key=lambda f:[int(t) if t.isdigit() else t for t in re.split(r'(\d+)',f.name)])
                for j,f in enumerate(files,1):groups[x,d.name,0].append((j,f))
        if not groups:raise ValueError('没有图像')
        if not len(roi):
            files=[f for v in groups.values() for _,f in v]
            ref=sum(frame(files[i]) for i in np.linspace(0,len(files)-1,min(60,len(files)),dtype=int))
            roi=detect_bright_peaks(ref,sites)
            roi=roi[np.lexsort((roi[:,1],roi[:,0]))]
        ids=[int(r['id']) for r in cal] if len(cal)==len(roi) else list(range(len(roi)))
        cx,cy=np.rint(np.asarray(roi)).astype(int).T
        delta=np.arange(width)-width//2
        xx=cx[:,None,None]+delta;yy=cy[:,None,None]+delta[:,None]
        for key,items in groups.items():
            for i,(idx,f) in enumerate(items):
                im=frame(f)
                if xx.min()<0 or yy.min()<0 or xx.max()>=im.shape[1] or yy.max()>=im.shape[0]:raise ValueError('ROI 越界')
                items[i]=(idx,im[yy,xx].sum((1,2)))
    if not groups:raise ValueError('尚无数据')
    keys=sorted(groups)
    x=np.array([k[0] for k in keys])
    index=[];values=[]
    for j,k in enumerate(keys):
        ordered=sorted(groups[k],key=lambda z:z[0])
        local=[i for i,_ in ordered]
        if min(local)<1 or len(set(local))!=len(local):raise ValueError('局部帧号重复或无效')
        index.extend((j,i) for i in local);values.extend(v for _,v in ordered)
    index=np.asarray(index,int);v=np.asarray(values,float)
    if not np.isfinite(v).all():raise ValueError('数据含无效值')
    lim=np.array([]);counts=np.empty((0,len(ids)))
    if source=='occupancy':
        if not np.isin(v,[0,1]).all():raise ValueError('占据值应为 0 或 1')
        bits=v.astype(bool)
    else:
        counts=v
        if threshold is None:
            threshold=first.get('threshold')
            if threshold is None and (root/'Threshold.csv').exists():
                t={int(r['id']):float(r['threshold']) for r in rows(root/'Threshold.csv')}
                threshold=[t[i] for i in ids]
        if threshold is None or isinstance(threshold,str) and threshold=='auto':threshold=threshold_auto(v)
        lim=np.asarray(threshold,float)
        if not np.isfinite(lim).all() or lim.shape not in ((),(len(ids),),(len(ids),cycle)):raise ValueError('阈值维度错误')
        bits=v>(lim[:,(index[:,1]-1)%cycle].T if lim.ndim==2 else lim)
    data=dict(root=str(root),name=root.name,note='',source=source,status=meta.get('status',''),cycle=cycle,
              roi=np.asarray(roi),width=width,threshold=lim,ID=np.array(ids),Xs=x,index=index,bits=bits,counts=counts)
    return analyze(data,pair)

METRICS={'P_1_2':'条件存活率 · P_1_2','P1':'第一选定帧占据率 · P1','P2':'第二选定帧占据率 · P2',
         'Count1':'第一选定帧平均 count','Count2':'第二选定帧平均 count','P2-P1':'占据率差（后−前）',
         'Count2-Count1':'平均积分差（后−前）','Count2/Count1':'平均积分比（后/前）'}

def add_metrics(d):
    d['P2-P1']=d['P2']-d['P1']
    c=d['counts']
    for k,frame in enumerate(d['pair'],1):
        out=np.full_like(d['P1'],np.nan,dtype=float)
        if c.size:
            mask=(d['index'][:,1]-1)%d['cycle']==frame-1
            group=d['index'][mask,0]
            n=np.bincount(group,minlength=len(out))
            sums=np.zeros_like(out)
            np.add.at(sums,group,c[mask])
            np.divide(sums,n[:,None],where=n[:,None]>0,out=out)
        d[f'Count{k}']=out
    d['Count2-Count1']=d['Count2']-d['Count1']
    d['Count2/Count1']=np.divide(d['Count2'],d['Count1'],where=d['Count1']!=0,out=np.full_like(out,np.nan))
    return d

def analyze(data,pair):
    d=dict(data);c=positive_int(d['cycle'],'周期')
    a,b=frame_pair(pair,c)
    d['pair']=[a,b];d['fits']={}
    result=np.full((3,len(d['Xs']),len(d['ID'])),np.nan)
    for j in range(len(d['Xs'])):
        mask=d['index'][:,0]==j
        t=d['index'][mask,1]-1;bits=d['bits'][mask]
        i1,i2=[np.flatnonzero(t%c==k-1) for k in pair]
        for k,i in enumerate([i1,i2]):
            if len(i):result[k,j]=100*bits[i].mean(0)
        _,p,q=np.intersect1d(t[i1]//c,t[i2]//c,return_indices=True)
        if c>1:
            before,after=bits[i1[p]],bits[i2[q]]
            with np.errstate(invalid='ignore'):result[2,j]=100*(before&after).sum(0)/before.sum(0)
    d['P1'],d['P2'],d['P_1_2']=result
    return retain_fits(data,add_metrics(d))

def select_sites(data,ids=None):
    """Select original site IDs in acquisition order. None or [] restores all."""
    return _filtered(data,ids,data.get('gate'))

def rearrangement_rows(data,rule='filled',count=None):
    """F2 success before shot filtering; follow each shot's occupied sites for count rules."""
    if data['cycle']<2:return []
    if rule not in ('varlist','fixed','filled','strict'):raise ValueError('未知的重排列判据')
    idx=data.get('all_index',data['index'])
    bits=data.get('all_bits',data['bits'])
    full=data.get('all_ID',data['ID'])
    by_count=rule in ('varlist','fixed')
    ids=full if by_count else data['ID']
    if rule=='fixed' and (not isinstance(count,(int,np.integer)) or not 0<=count<=len(full)):
        raise ValueError('固定数量必须为 0 到全阵列点位数之间的整数')
    if rule=='varlist' and not all(np.isfinite(x) and 0<=x<=len(full) and int(x)==x for x in data['Xs']):
        raise ValueError('VarList 必须是 0 到全阵列点位数之间的整数，请切换判据')
    cols=np.flatnonzero(np.isin(full,ids))
    if not len(cols) or not np.array_equal(full[cols],ids):raise ValueError('目标 ID 不匹配')
    shots,phase=np.divmod(idx[:,1]-1,data['cycle'])
    phase+=1
    def pct(n,m):return 100*int(n)/int(m) if m else np.nan
    rows=[]
    for j,x in enumerate(data['Xs']):
        ix=np.flatnonzero(idx[:,0]==j)
        total=len(np.unique(shots[ix]))
        ref=ix[phase[ix]==2]
        b=bits[np.ix_(ref,cols)]
        goal=int(x) if rule=='varlist' else int(count) if rule=='fixed' else len(ids)
        tested=b if rule=='filled' else bits[ref]
        valid_base=np.isfinite(tested).all(axis=1)
        passed=(b==1).sum(axis=1)==goal if by_count else (b==1).all(axis=1)
        if rule=='strict':passed &= (tested==1).sum(axis=1)==goal
        success=ref[valid_base & passed]
        n=len(success)
        summary=dict(VarList=x,TotalShots=total,MissingF2=total-len(ref),
                     InvalidF2=int((~valid_base).sum()),SuccessShots=n,
                     RearrangementPct=pct(n,total),TargetSites=goal,Rule=rule)
        if data['cycle']==2:
            rows.append(dict(summary,Frame=np.nan))
            continue
        for frame in range(3,data['cycle']+1):
            later=ix[phase[ix]==frame]
            _,i,k=np.intersect1d(shots[success],shots[later],return_indices=True,assume_unique=True)
            initial=bits[np.ix_(success[i],cols)]==1
            z=bits[np.ix_(later[k],cols)]
            valid=initial & np.isfinite(z);retained=initial & (z==1)
            paired=int((~initial|valid).all(axis=1).sum())
            complete=int((~initial|retained).all(axis=1).sum()) if goal else 0
            row=dict(summary,Frame=frame,PairedSuccessShots=paired,MissingLater=n-paired,
                     InitialAtoms=int(valid.sum()),RetainedAtoms=int(retained.sum()),CompleteShots=complete,
                     AtomSurvivalPct=pct(retained.sum(),valid.sum()),ArraySurvivalPct=pct(complete,paired) if goal else np.nan,
                     EndToEndPct=pct(complete,total) if goal else np.nan)
            row.update({f'ID{key}':pct(num,den) for key,num,den in zip(ids,retained.sum(0),valid.sum(0))})
            row.update({f'ID{key}_N':int(v) for key,v in zip(ids,valid.sum(0))})
            row.update({f'ID{key}_Kept':int(v) for key,v in zip(ids,retained.sum(0))})
            rows.append(row)
    return rows

def filter_atoms(data,count=None,base=2,target=None,scope='all'):
    """Require an exact population, 'varlist', or 'filled' selected sites. None disables."""
    gate=None
    if count is not None:
        base=positive_int(base,'基准帧')
        target=positive_int(base+1 if target is None else target,'目标帧')
        if not base<target<=data['cycle']:raise ValueError('需要有效的基准帧和更晚的目标帧')
        if scope not in ('all','sites'):raise ValueError('计数范围应为 all 或 sites')
        if count=='filled':scope='sites'
        if count not in ('varlist','filled') and (not isinstance(count,(int,np.integer)) or count<0):
            raise ValueError('原子数应为非负整数或 varlist')
        gate=dict(count=count,base=base,target=target,scope=scope)
    return _filtered(data,data['ID'],gate)

def _filtered(data,ids,gate):
    full=data.get('all_ID',data['ID'])
    requested=np.atleast_1d([] if ids is None else ids)
    if requested.size and (requested.ndim!=1 or requested.dtype.kind not in 'iuf' or
                           not np.isin(requested,full).all()):
        raise ValueError(f"{data['name']} 缺少指定点位，请检查原始 ID。")
    mask=np.isin(full,requested) if requested.size else np.ones(len(full),bool)
    if np.array_equal(full[mask],data['ID']) and gate==data.get('gate'):return data
    d=dict(data,fit_options={},fits={})
    pair=d.pop('original_pair',d['pair'])
    d.pop('gate',None);d.pop('retention',None)
    # Store only source arrays for offline recovery, never old fit results.
    for key in ('ID','bits','counts','roi','threshold','index'):
        values=d.pop('all_'+key,d[key])
        if mask.all() and not gate:
            d[key]=values
            continue
        d['all_'+key]=values
        if key=='index':d[key]=values
        elif key in ('bits','counts'):
            d[key]=values[:,mask]
        elif values.ndim and len(values)==len(full):
            d[key]=values[mask]
        elif values.ndim and values.size:
            raise ValueError(f'{key} 与点位数量不匹配')
        else:d[key]=values
    if gate:
        d.update(gate=gate,original_pair=pair)
        pair=[gate['base'],gate['target']]
        _gate_shots(d)
    return analyze(d,pair)

def _gate_shots(d):
    cfg=d['gate'];base=cfg['base'];cycle=d['cycle'];goal=cfg['count']
    if goal=='filled':goal=len(d['ID'])
    goals=d['Xs'] if goal=='varlist' else np.full(len(d['Xs']),goal)
    if not np.all(np.isfinite(goals)&(goals>=0)&(goals==np.floor(goals))):
        raise ValueError('用作原子数的 VarList 值必须是非负整数')
    idx=d['index'];phase=(idx[:,1]-1)%cycle+1;shot=(idx[:,1]-1)//cycle
    count_bits=d['all_bits'] if cfg['scope']=='all' else d['bits']
    selected=np.zeros(len(idx),bool);rows=[]
    for j,n in enumerate(goals):
        ix=np.flatnonzero(idx[:,0]==j)
        ref=ix[phase[ix]==base]
        ref=ref[np.isfinite(count_bits[ref]).all(axis=1)]
        accepted=ref[count_bits[ref].sum(axis=1)==n]
        selected[ix]=np.isin(shot[ix],shot[accepted])
        for frame in range(base+1,cycle+1):
            later=ix[phase[ix]==frame]
            _,p,q=np.intersect1d(shot[accepted],shot[later],return_indices=True)
            before,after=d['bits'][accepted[p]],d['bits'][later[q]]
            initial=(before==1)&np.isfinite(after)
            den=initial.sum(axis=0);num=(initial&(after==1)).sum(axis=0)
            rates=np.divide(100.*num,den,out=np.full(len(den),np.nan),where=den>0)
            total=den.sum()
            rows.append([d['Xs'][j],n,base,frame,len(ref),len(accepted),len(p),total,num.sum(),
                         100*num.sum()/total if total else np.nan,*rates])
    d['retention']=np.asarray(rows,float)
    for key in ('index','bits','counts'):
        if len(d[key]):d[key]=d[key][selected]

def retention_rows(data):
    fields=['VarList','TargetCount','BaseFrame','Frame','BaseShots','MatchedShots','PairedShots',
            'InitialAtoms','RetainedAtoms','SurvivalPct',*(f'ID{k}' for k in data['ID'])]
    return [dict(zip(fields,row),CountScope=data['gate']['scope'],MatchPct=100*row[5]/row[4] if row[4] else np.nan)
            for row in data.get('retention',[])]

def retain_fits(old,new):
    """Keep only results whose actual fit inputs and site identities still match."""
    if old and old.get('fits') and all(np.array_equal(old[k],new[k]) for k in ('Xs','ID','pair')) and old['cycle']==new['cycle']:
        new['fits']={k:f for k,f in old['fits'].items()
                     if k in METRICS and k in old and np.array_equal(old[k],new[k],equal_nan=True)}
    return new

def fit_atom_count(x,y,model='gaussian',T=None,frequency=None,peaks=2,*,_previous=None):
    """Return one fit per column followed by the fit of the pointwise mean."""
    x,y=scan_arrays(x,y)
    model={'doublegaussian_scan':'multigaussian','doublelorentzian':'multilorentzian'}.get(model,model)
    m=MODELS.index(model)
    if m in (8,9):raise ValueError('请用 histogram 分析计数直方图')
    out=[]
    old=None
    if _previous is not None:
        px,py,prior=_previous
        if np.array_equal(px,x) and py.shape==y.shape and len(prior)==y.shape[1]+1:
            old=np.column_stack([py,average(py)])
    for i,col in enumerate(np.column_stack([y,average(y)]).T):
        if old is not None and np.array_equal(col,old[:,i],equal_nan=True):
            out.append(prior[i])
            continue
        valid=np.isfinite(x)&np.isfinite(col)
        u,v=x[valid],col[valid]
        try:
            grid,curve,_,values,*_=fit_curve(u,v,m,T,frequency,peaks)
            params={k:w for k,w in zip(KEYS,values) if w!=''}
            if params['FitStatus']=='ok':
                jac=derivatives(u,m,params)
                J=np.column_stack(list(jac.values()))
                scale=np.linalg.norm(J,axis=0)
                dof=len(v)-len(jac)
                if dof>0 and np.all(scale>0):
                    _,sv,V=np.linalg.svd(J/scale,full_matrices=False)
                    if sv[-1]>sv[0]*1.e-9:
                        rss=max(0.,1-params['R2'])*np.sum((v-v.mean())**2)
                        se=np.sqrt((rss/dof)*np.sum((V.T/sv)**2,axis=1))/scale
                        params.update({k+'SE':w for k,w in zip(jac,se)})
                        params['RMSE']=np.sqrt(rss/len(v))
            out.append(dict(x=grid.tolist(),y=curve.tolist(),params=params))
        except (ValueError,ArithmeticError,np.linalg.LinAlgError) as exc:
            out.append(dict(x=[],y=[],params={'FitStatus':str(exc),'ModelKey':model}))
    return out

def histogram(values,model='doublegaussian',bins=50,normalization='count'):
    values=np.asarray(values,float).ravel();values=values[np.isfinite(values)]
    if not len(values):raise ValueError('没有有效积分')
    if model in ('poisson','doublepoisson'):
        if np.any(values<0) or np.any(values!=np.floor(values)):raise ValueError('泊松分布要求非负整数')
        step=max(1,int(np.ceil((np.ptp(values)+1)/bins)))
        bins=np.arange(values.min(),values.max()+step+1,step)-.5
    y,e=np.histogram(values,bins=bins);x=(e[1:]+e[:-1])/2
    scale={'count':1.,'probability':1/len(values),'pdf':1/len(values)/np.diff(e)}[normalization]
    if model=='poisson':
        from scipy.special import pdtr
        mu=values.mean()
        curve=np.diff(pdtr(np.maximum(0,np.floor(e)),mu))
        if e[0]<0:curve[0]+=np.exp(-mu)
        par={'Mu':mu};curve*=len(values)
    else:
        _,curve,_,ps,*_=fit_histogram(e,y,MODELS.index(model))
        par={k:v for k,v in zip(KEYS,ps) if v!=''}
    return x,y*scale,curve*scale,par

def site_summary(y):
    """Equal-weight site means and sample SEM. One site has no SEM estimate."""
    y=np.asarray(y,float)
    finite=np.isfinite(y)
    n=finite.sum(axis=1)
    values=np.where(finite,y,np.nan)
    mu=average(values)
    ss=np.nansum((values-mu[:,None])**2,axis=1)
    sem=np.sqrt(np.divide(ss,n*(n-1),out=np.full_like(ss,np.nan),where=n>1))
    return mu,sem

def scan_rows(d,metric=None,layout='wide'):
    if layout=='long':
        yield ['VarList','ID','P1','P2','P_1_2','Note']
        for j,x in enumerate(d['Xs']):
            for i,key in enumerate(d['ID']):
                yield [x,key,d['P1'][j,i],d['P2'][j,i],d['P_1_2'][j,i],d.get('note','')]
        return
    if layout!='wide':raise ValueError('导出格式应为 wide 或 long')
    a,b=d['pair']
    if metric is None:metric='P1' if d['cycle']==1 else 'P_1_2'
    labels={'P_1_2':f'F{a} → F{b}  存活率 (%)','P1':f'F{a}  占据率 (%)','P2':f'F{b}  占据率 (%)',
            'Count1':f'F{a}  平均 count','Count2':f'F{b}  平均 count','P2-P1':'占据率差 (百分点)',
            'Count2-Count1':'平均积分差','Count2/Count1':'平均积分比'}
    if metric not in labels:raise ValueError('无效扫描指标')
    if 'Count' in metric and not d['counts'].size:raise ValueError('缺少积分数据，请选择 ROI 积分或原图并重新读取')
    x,y=scan_arrays(d['Xs'],d[metric])
    if len(d['ID'])!=y.shape[1]:raise ValueError('点位 ID 与扫描矩阵列数不一致')
    mu,sem=site_summary(y)
    yield ['VarList','Mean','SEM',*(f'ID{int(k)}' for k in d['ID']),'Metric','Note']
    for j,value in enumerate(x):
        yield [value,*(v if np.isfinite(v) else 'NaN' for v in (mu[j],sem[j],*y[j])),labels[metric],d.get('note','')]

def export_csv(d,path,metric=None,*,layout='wide'):
    """MATLAB-style scan table by default. Use layout='long' for the old format."""
    records=scan_rows(d,metric,layout)
    header=next(records)
    with open(path,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(records)

def export_scans(items,path,metric):
    """Archive one wide CSV per checked scan without merging different X grids."""
    path=Path(path)
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:tmp=Path(f.name)
    try:
        with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
            for j,d in enumerate(items,1):
                name=re.sub(r'[<>:"/\\|?*\x00-\x1f]','_',d['name'])[:100]
                with z.open(f'{j:03d}_{name}_scan.csv','w') as raw:
                    with io.TextIOWrapper(raw,encoding='utf-8-sig',newline='') as out:
                        csv.writer(out).writerows(scan_rows(d,metric))
        os.replace(tmp,path)
    finally:tmp.unlink(missing_ok=True)

def project_settings(settings,count):
    result=dict(active=0 if count else -1,checked=[],metric=0,scale=0,xlabel='VarList')
    if settings is not None:
        if not isinstance(settings,dict):raise ValueError('项目设置格式无效')
        result.update(settings)
    for field,size in [('active',count),('metric',len(METRICS)),('scale',2)]:
        v=result[field]
        if type(v) is not int or not (-1 if field=='active' else 0)<=v<size:
            raise ValueError(f'项目设置 {field} 越界')
    if not isinstance(result['checked'],list) or any(type(i) is not int or not 0<=i<count for i in result['checked']):
        raise ValueError('项目比较组号无效')
    if not isinstance(result['xlabel'],str):raise ValueError('横轴标签无效')
    return result

def _project_index(z):
    info=json.loads(z.read('index.json'))
    if not isinstance(info,dict) or info.get('version')!=1 or not isinstance(info.get('names'),list):
        raise ValueError('不支持该项目格式')
    names=info['names']
    if not all(isinstance(n,str) for n in names):raise ValueError('项目名称无效')
    info['settings']=project_settings(info.get('settings'),len(names))
    # Old archives have no UUID. The ZIP directory also identifies their content
    # without decompressing each dataset.
    info['revision']=(info.get('archive_id'),tuple((i.filename,i.CRC,i.file_size) for i in z.infolist()))
    return info

def check_revision(current,expected):
    if expected is not None and current!=expected:
        raise ValueError('项目文件已被替换，请在新窗口重新打开，避免混入不同版本的数据。')

def save_project(path,items,settings=None,*,expected_revision=None):
    path=Path(path)
    items=list(items)
    settings=project_settings(settings,len(items))
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:tmp=Path(f.name)
    try:
        with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
            z.writestr('index.json',json.dumps(dict(version=1,archive_id=uuid4().hex,names=[d['name'] for d in items],settings=settings),ensure_ascii=False))
            for i,d in enumerate(items):
                arrays={k:v for k,v in d.items() if isinstance(v,np.ndarray)}
                metadata=json.dumps({k:v for k,v in d.items() if k not in arrays},ensure_ascii=False,
                                    default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item())
                with z.open(str(i)+'.npz','w',force_zip64=True) as f:np.savez(f,metadata=metadata,**arrays)
        revision=project_index(tmp)['revision']
        if expected_revision is not None:check_revision(project_index(path)['revision'],expected_revision)
        os.replace(tmp,path)
        return revision
    finally:tmp.unlink(missing_ok=True)

def project_index(path):
    with zipfile.ZipFile(path) as z:return _project_index(z)

def load_dataset(path,index,*,expected_revision=None):
    with zipfile.ZipFile(path) as z:
        info=_project_index(z)
        check_revision(info['revision'],expected_revision)
        if not 0<=index<len(info['names']):raise ValueError('项目组号无效')
        payload=z.read(str(index)+'.npz')
    with np.load(io.BytesIO(payload),allow_pickle=False) as block:
        d=dict(json.loads(str(block['metadata'])),**{k:block[k] for k in block.files if k!='metadata'})
        return d if all(k in d for k in METRICS) else add_metrics(d)
