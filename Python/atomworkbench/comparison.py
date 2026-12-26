"""Compare independent scans using each experiment's own X grid and site IDs."""
import numpy as np
from .core import average,site_summary
from .site_fits import derivatives
from .realtime_fit import MODELS

def usable(fit):
    if not fit or fit['params'].get('FitStatus')!='ok':
        return False
    x,y=np.asarray(fit['x']),np.asarray(fit['y'])
    return x.ndim==1 and x.size>=2 and x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all()

def fitted_values(x,fit):
    # Evaluate the fitted basis at the measured X, not the nearest display pixel.
    p=fit['params']
    model=MODELS.index(p['ModelKey'])
    basis=derivatives(x,model,p)
    return p['Offset']+sum(p[k]*a for k,a in basis.items() if k.endswith('Amplitude'))

def site_error(data,metric,col):
    # Independent binomial trials, using only eligible paired shots for survival.
    if metric not in ('P1','P2','P_1_2'):return None
    idx=data['index'];phase=(idx[:,1]-1)%data['cycle']+1
    if not len(idx):return np.full(len(data['Xs']),np.nan)
    number=data['pair'][int(metric=='P2')]
    mask=phase==number
    if metric=='P_1_2':
        shots=(idx[:,1]-1)//data['cycle']
        key=idx[:,0]*(shots.max()+1)+shots
        mask &= data['bits'][:,col] & np.isin(key,key[phase==data['pair'][1]])
    n=np.bincount(idx[mask,0],minlength=len(data['Xs']))
    p=data[metric][:,col]/100
    with np.errstate(invalid='ignore',divide='ignore'):
        return 100*np.sqrt(p*(1-p)/n)

def series(data,metric,site=None,errors=False):
    y=data[metric]
    se=None
    if site is None:
        col=-1
        if errors:values,se=site_summary(y)
        else:values=average(y)
    else:
        matches=np.flatnonzero(data['ID']==site)
        if not matches.size:return None
        col=int(matches[0]);values=y[:,col]
        if errors:se=site_error(data,metric,col)
    fits=data['fits'].get(metric,[])
    fit=fits[col] if len(fits)==y.shape[1]+1 else None
    return data['Xs'],values,se,fit if usable(fit) else None

def summarize(values):
    v=values[np.isfinite(values)]
    mu=v.mean() if v.size else np.nan
    sd=v.std(ddof=1) if v.size>1 else np.nan
    return dict(N=len(v),Mean=mu,SD=sd,RSD_pct=100*sd/abs(mu) if mu else np.nan)

def parameters(data,metric,key):
    fits=data['fits'].get(metric,[])
    vals=np.full(len(data['ID']),np.nan)
    for i,f in enumerate(fits[:-1]):
        if f['params'].get('FitStatus')=='ok':
            vals[i]=f['params'].get(key,np.nan)
    return vals
