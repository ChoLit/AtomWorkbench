"""Site-by-site scan fits and local least-squares standard errors."""
import numpy as np
from .realtime_fit import fit_curve, MODELS, EXTRA, NAMES

KEYS=['Offset','Amplitude','Center','FWHM','Tau','R2']+EXTRA
TITLES={'Center':'中心','FWHM':'半高全宽','Tau':'时间常数 τ','Frequency':'频率','Phase':'相位','RabiFrequency':'Rabi 频率','Offset':'背景','Amplitude':'振幅','R2':'R²'}

def derivatives(x,m,p):
    # Columns for free parameters only. Fixed pulse time and time origin are excluded.
    jac={'Offset':np.ones_like(x)}
    if m in (0,1,10,11):
        for i in range(int(p.get('PeakCount') or 1)):
            key=f'Peak{i+1}' if m>=10 else ''
            a,c,w=[p[key+k] for k in ('Amplitude','Center','FWHM')]
            d=(x-c)/w
            if m in (0,10):
                b=np.exp(-4*np.log(2)*d*d)
                dc=a*8*np.log(2)*d*b/w
            else:
                b=1/(1+4*d*d)
                dc=a*8*d*b*b/w
            jac.update({key+'Center':dc,key+'FWHM':d*dc,key+'Amplitude':b})
    elif m in (2,3,4):
        t=(x-p['TimeOrigin'])/p['Tau']
        e=np.exp(t if m==4 else -t)
        jac['Tau']=p['Amplitude']*e*t/p['Tau']*(1 if m==2 else -1)
        jac['Amplitude']=1-e if m==3 else e
    elif m in (5,6):
        z=(x/p['Tau'])**(m-4)
        angle=2*np.pi*x*p['Frequency']+p['Phase']
        b=np.exp(-z)*np.cos(angle)
        phase=-p['Amplitude']*np.exp(-z)*np.sin(angle)
        jac.update(Frequency=2*np.pi*x*phase,Phase=phase,Tau=p['Amplitude']*b*z*(m-4)/p['Tau'],Amplitude=b)
    elif m==7:
        r=p['RabiFrequency']
        d=x-p['Center']
        q=np.hypot(d,r)
        k=np.pi*p['PulseTime']
        b=(r/q*np.sin(k*q))**2
        slope=(r/q)**2*k*np.sin(2*k*q)-2*b/q
        jac.update(Center=-p['Amplitude']*slope*d/q,RabiFrequency=p['Amplitude']*(slope*r/q+2*b/r),Amplitude=b)
    return jac

def site_fit(x,y,m,options):
    use=np.isfinite(x)&np.isfinite(y)
    x,y=x[use],y[use]
    p=dict(zip(KEYS,fit_curve(x,y,m,*options)[3]))
    p={k:v for k,v in p.items() if v!=''}
    if p['FitStatus']!='ok':return p
    try:
        with np.errstate(all='raise',under='ignore'):
            jac=derivatives(x,m,p)
            J=np.column_stack(list(jac.values()))
            scale=np.linalg.norm(J,axis=0)
            dof=len(x)-len(jac)
            if dof<=0 or min(scale)<=0:raise ValueError()
            _,s,V=np.linalg.svd(J/scale,full_matrices=False)
            if s[-1]<s[0]*1e-9:raise ValueError()
            variance=max(0.,1-p['R2'])*np.sum((y-y.mean())**2)/dof
            errors=np.sqrt(variance*np.sum((V.T/s)**2,axis=1))/scale
            p.update({key+'SE':v for key,v in zip(jac,errors)})
    except (ValueError,FloatingPointError,np.linalg.LinAlgError):
        p['FitStatus']='参数相关或采样不足，无法估计误差'
    return p

