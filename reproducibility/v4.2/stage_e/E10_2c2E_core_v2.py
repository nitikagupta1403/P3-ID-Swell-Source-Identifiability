"""E10.2c.2E core module: forward model, noise replay (Stage B seeds), record extension, coverage scenarios,
and the Stage E inversion (imperfect spatial prior, observation-based initialisation, data-derived nuisance bounds).
Truth (source position, release time, kappa, envelope, background, amplitude, noise-free peaks) is used only to
generate data and to construct scenario masks (scenario_mask, pulse_width, extend_record), never inside the inversion.
Requires numpy, scipy, pandas.
"""
import numpy as np, pandas as pd, time
from scipy.optimize import least_squares
from scipy.stats import chi2
g=9.81; RE=6371.0; X0=(-50.0,180.0); F0=0.04; EPS=1e-4
DFB=0.009765625; FB=np.array([0.0390625,0.048828125,0.05859375,0.068359375]); C=4*np.pi*1e3/g/3600.0
FP0=0.055; SIG0=12.0; K=50; DISTS=[3000.,4500.,6000.]; KAP=12
fn=FB[:,None]+DFB*((np.arange(K)+0.5)/K-0.5)[None,:]
def Wf(fp): w=fn**-5*np.exp(-1.25*(fp/fn)**4); return w/w.sum(1,keepdims=True)   # envelope normalised WITHIN each bin
W0=Wf(FP0)
def dest(lat,lon,d_km,brg_deg):
    la,lo,b=np.radians(lat),np.radians(lon),np.radians(brg_deg); dd=d_km/RE
    la2=np.arcsin(np.sin(la)*np.cos(dd)+np.cos(la)*np.sin(dd)*np.cos(b))
    lo2=lo+np.arctan2(np.sin(b)*np.sin(dd)*np.cos(la),np.cos(dd)-np.sin(la)*np.sin(la2))
    return np.degrees(la2),np.degrees(lo2)
def gcd(a1,o1,a2,o2):
    a1,o1,a2,o2=map(np.radians,(a1,o1,a2,o2))
    return RE*2*np.arcsin(np.sqrt(np.sin((a2-a1)/2)**2+np.cos(a1)*np.cos(a2)*np.sin((o2-o1)/2)**2))
def subarr(R,tau,kappa): return tau+kappa*np.log2(fn/F0)[None]+C*fn[None]*R[:,None,None]
def Eb(a,t,W,sig): return (W[:,:,None]*np.exp(-(t[...,None,:]-a[...,None])**2/(2*sig**2))).sum(-2)
def newton_pk(a,t,W,sig):
    for _ in range(10):
        d=t[...,None]-a; e=W[None]*np.exp(-d**2/(2*sig**2))
        d1=(e*(-d/sig**2)).sum(-1); d2=(e*(d**2/sig**4-1/sig**2)).sum(-1)
        t=t-np.clip(d1/np.where(d2<0,d2,-1e-9),-2,2)
    return t
def scan_pk(a,W,sig):
    lo=a.min(-1)-4*sig; hi=a.max(-1)+4*sig
    tg=lo[...,None]+np.linspace(0,1,801)[None,None,:]*(hi-lo)[...,None]
    return newton_pk(a,np.take_along_axis(tg,Eb(a,tg,W,sig).argmax(-1)[...,None],-1)[...,0],W,sig)
def global_pk(a,t0,W,sig):
    ta=newton_pk(a,t0,W,sig); tb=newton_pk(a,(W[None]*a).sum(-1),W,sig)
    Ea=Eb(a,ta[...,None],W,sig)[...,0]; Ebb=Eb(a,tb[...,None],W,sig)[...,0]; t=np.where(Ebb>Ea,tb,ta)
    if (np.abs(ta-tb)>1.0).any():
        tc=scan_pk(a,W,sig); Ec=Eb(a,tc[...,None],W,sig)[...,0]; Et=Eb(a,t[...,None],W,sig)[...,0]; t=np.where(Ec>Et+1e-15,tc,t)
    return t
def rec_for(s): brg=[0.0]*3 if s==0 else list(np.linspace(-s/2,s/2,3)); return [dest(*X0,d,b) for d,b in zip(DISTS,brg)]
def loc(p): return dest(*X0,np.hypot(p[0],p[1]),np.degrees(np.arctan2(p[0],p[1])))
def ranges(p,rec): la,lo=loc(p); return np.array([gcd(la,lo,*r) for r in rec])
def fit_mimic(s,kappa):
    rec=rec_for(s); R0=ranges((0,0),rec); T=scan_pk(subarr(R0,0,kappa),W0,SIG0)
    def rc(p): d=T-scan_pk(subarr(ranges(p,rec),0,0),W0,SIG0); return d-d.mean(),d.mean()
    def res(p): return np.append(rc(p)[0].ravel(),EPS*np.hypot(*p)/1000)
    starts=[(0,0)]+[(r*np.sin(np.radians(b)),r*np.cos(np.radians(b))) for r in (600,1200) for b in range(0,360,90)]
    sol=min((least_squares(res,np.array(s0,float),x_scale=500,diff_step=1e-3) for s0 in starts),key=lambda z:z.cost)
    d,tau=rc(sol.x); return np.array([sol.x[0],sol.x[1],tau])
def peaks_from(series,t,mask):
    s=np.where(mask,series,-np.inf); j=s.argmax(-1); L=s.shape[-1]
    th=np.take_along_axis(t,j[...,None],-1)[...,0]
    jm=np.clip(j,1,L-2); y=[np.take_along_axis(s,(jm+o)[...,None],-1)[...,0] for o in (-1,0,1)]
    ok=np.isfinite(y[0])&np.isfinite(y[2])&(j==jm); den=y[0]-2*y[1]+y[2]
    off=np.where(ok&(den<0),0.5*(y[0]-y[2])/np.where(den<0,den,-1),0.0)
    return th,th+np.clip(off,-0.5,0.5)
class Problem:
    def __init__(s_,spread,low):
        s_.rec=rec_for(spread); s_.pT=np.array([0,0,0,KAP],float)
        pm=fit_mimic(spread,KAP); s_.pM=np.array([pm[0],pm[1],pm[2],0.0])
        aT=s_.arr(s_.pT); aM=s_.arr(s_.pM)
        tpk=scan_pk(aT,W0,SIG0); speak=np.array([[Eb(aT[i:i+1,j:j+1],np.array([[[tpk[i,j]]]]),W0[j:j+1],SIG0)[0,0,0] for j in range(4)] for i in range(3)])
        s_.speak=speak; s_.B=speak/np.array([low,low,3.8,1.9])[None,:]
        both=np.concatenate([aT,aM],-1); s_.los=both.min(-1)-4*SIG0; s_.his=both.max(-1)+4*SIG0
        s_.lo0=s_.los.min(); s_.L=int(np.ceil(s_.his.max()-s_.lo0))+2; s_.pk0=tpk
    def arr(s_,p): return subarr(ranges(p[:2],s_.rec),p[2],p[3])
    def times(s_,ph):
        t=np.floor(s_.lo0)+np.arange(s_.L)+ph; tt=np.broadcast_to(t,(3,4,s_.L))
        return tt,(tt>=s_.los[...,None])&(tt<=s_.his[...,None])
    def simulate(s_,gen,rng):
        ph=rng.uniform(); tt,mk=s_.times(ph); p=s_.pT if gen=='T' else s_.pM
        mu=Eb(s_.arr(p),tt,W0,SIG0)+s_.B[...,None]; E=mu*chi2.rvs(62,size=mu.shape,random_state=rng)/62
        return dict(t=tt,mask=mk,E=E,tpk=peaks_from(E,tt,mk)[1])
CONFIG_ORDER=[(0,2),(0,30),(90,2),(90,30),(180,2),(180,30)]
def replay_evH1(spread,low,n):
    ci=CONFIG_ORDER.index((spread,low)); P=Problem(spread,low); rng=np.random.default_rng(20261218+100*ci); out=[]
    for setname,gen in [('cal','M'),('evH0','M'),('evH1','T')]:
        for r_ in range(500):
            d=P.simulate(gen,rng)
            if setname=='evH1' and r_<n: out.append((r_,d))
        if setname=='evH1': break
    return P,out
# ---------------- Stage C model: theta = (east, north, tau, kappa, fp, sigma_t) ----------------
BND6=np.array([[-3000,3000],[-3000,3000],[-72,72],[-36,36],[0.045,0.070],[4,36]],float)
XS6=np.array([500,500,5,5,0.005,5.])
ABND=(0.2,5.0)
def model_parts(P,th,tt):
    W=Wf(th[4]); sig=th[5]; a=P.arr(th[:4]); return a,W,sig,Eb(a,tt,W,sig)      # S: unit-normalised pulse per receiver-bin
def profile_amp(S,E,B,mask,iters=12):
    """MLE of positive amplitude per receiver-bin for mu=A*S+B under chi2_62 (gamma k=31) noise; Newton on the score, clipped to bounds."""
    A=np.ones(S.shape[:2])
    for _ in range(iters):
        mu=A[...,None]*S+B[...,None]
        g1=np.where(mask,31*(E-mu)/mu**2*S,0).sum(-1)
        h=np.where(mask,31*S**2*(2*E-mu)/mu**3,0).sum(-1)    # minus second derivative of loglik
        A=np.clip(A+g1/np.maximum(h,1e-12),*ABND)
    return A
def spec_resid(P,d,th,free_amp):
    a,W,sig,S=model_parts(P,th,d['t'])
    A=profile_amp(S,d['E'],P.B,d['mask']) if free_amp else np.ones(S.shape[:2])
    mu=(A[...,None]*S+P.B[...,None])[d['mask']]; E=d['E'][d['mask']]; z=E/mu
    return np.sign(E-mu)*np.sqrt(np.maximum(62*(z-1-np.log(z)),0)),mu,A
def timing_resid(P,d,th,st):
    a=P.arr(th[:4]); W=Wf(th[4]); pk=global_pk(a,st['t'],W,th[5])
    if np.all(np.isfinite(pk)): st['t']=pk
    return np.r_[(d['tpk']-pk).ravel(),EPS*np.hypot(*th[:2])/1000]
def fitC(P,d,stat,x0,free_idx,fixed,free_amp=False):
    th0=np.array(x0,float); fi=np.array(free_idx); lb=BND6[fi,0]; ub=BND6[fi,1]
    def unpack(q): th=th0.copy(); th[fi]=q
    def unpack(q):
        th=th0.copy(); th[fi]=q
        for k,v in fixed.items(): th[k]=v
        return th
    st={'t':P.pk0}
    res=(lambda q: timing_resid(P,d,unpack(q),st)) if stat=='timing' else (lambda q: spec_resid(P,d,unpack(q),free_amp)[0])
    q0=np.clip(th0[fi],lb+1e-6,ub-1e-6)
    sol=least_squares(res,q0,bounds=(lb,ub),method='trf',x_scale=XS6[fi],diff_step=1e-4,max_nfev=400,xtol=1e-10,ftol=1e-12,gtol=1e-10)
    th=unpack(sol.x)
    if stat=='timing': f=float(2*sol.cost)
    else:
        _,mu,A=spec_resid(P,d,th,free_amp); E=d['E'][d['mask']]; f=float(np.sum(31*(np.log(mu)+E/mu)))
    atb=bool(np.any(np.isclose(sol.x,lb,rtol=0,atol=1e-3*(ub-lb))|np.isclose(sol.x,ub,rtol=0,atol=1e-3*(ub-lb))))
    out=dict(th=th,f=f,status='converged' if sol.status>0 else 'maxit',nfev=sol.nfev,at_bound=atb)
    if stat=='spectrum' and free_amp:
        A=spec_resid(P,d,th,True)[2]; out['A']=A; out['amp_at_bound']=int(np.sum(np.isclose(A,ABND[0])|np.isclose(A,ABND[1])))
    return out
ENV_STARTS=[(0.050,8.),(0.050,24.),(0.062,8.),(0.062,24.)]
def best_of(P,d,stat,loc_start,free_idx,fixed,free_amp=False,env_starts=ENV_STARTS):
    fits=[fitC(P,d,stat,np.r_[loc_start[:4],fp,sg],free_idx,fixed,free_amp) for fp,sg in env_starts]
    return min(fits,key=lambda z:z['f'])

# =====================================================================================
# Stage E (E10.2c.2E): restricted temporal coverage, inversion with an imperfect spatial
# prior and observation-based initialisation.
# =====================================================================================
import os, time, json

def nll_bins(A,B,S,E,m):
    mu=A[...,None]*S+B[...,None]; return 31*np.where(m,np.log(mu)+E/mu,0).sum(-1)

# ---- E9 whole-record placements (37 target records, lowest bin 0.0390625 Hz, primary window):
# PRE9 = hours from record start to the observed lowest-bin peak; LEN9 = record length (h).
PRE9=np.array([17.9919, 115.9919, 14.9919, 72.9919, 4.9919, 87.9919, -0.0081, 13.9919, 18.9919, 11.9919, 21.9919, 22.9919, 14.9919, 25.9919, 11.9919, 27.9919, 14.9919, 9.9919, 13.9919, 112.9919, 21.0, 25.0, 21.0, 10.0, 21.0, 10.0, 11.0, 21.9919, 2.9919, 5.9919, 10.9919, 22.9919, 7.0, 9.9919, 15.9919, 11.9919, 12.9919])
LEN9=np.array([98.0, 135.0, 137.0, 102.0, 106.0, 140.0, 84.0, 131.0, 107.0, 108.0, 138.0, 57.0, 63.0, 146.0, 131.0, 129.0, 121.0, 132.0, 123.0, 123.0, 73.0, 73.0, 62.0, 51.0, 46.0, 55.0, 65.0, 65.0, 93.0, 114.0, 120.0, 130.0, 130.0, 121.0, 122.0, 136.0, 138.0])

# ---- seeds (all recorded in outputs)
SEED_EXT0=20261223      # extension noise:   SEED_EXT0 + 1000*geometry + rep
SEED_E2R0=20261221      # E9 record draws:   SEED_E2R0 + 1000*geometry + rep
SEED_PRIOR0=20261222    # prior centre:      SEED_PRIOR0 + 1000*geometry + rep
MINH=6                  # minimum retained hours for a receiver-bin to be used (both methods)
CEN_OFF,HALF,GSTEP=1500.,3000.,250.
XK=np.log2(FB/F0)
ENV_DENSE=[(fp,sg) for fp in (0.047,0.055,0.063,0.069) for sg in (5.,12.,24.,34.)]

# ---------------------------------------------------------------- record extension
def extend_record(P,d,g,r_):
    """Keep every original sample exactly; add samples before/after with a separate seeded stream,
    same forward model (true source) and same chi2_62 noise model."""
    t=d['t'][0,0]; L=len(t)
    need_lo=min(P.pk0[:,0].min()-PRE9.max()-2, P.los.min())
    need_hi=max(P.pk0[:,0].max()-PRE9.min()+LEN9.max()+2, P.his.max())
    npre=int(max(0,np.ceil(t[0]-need_lo))); npost=int(max(0,np.ceil(need_hi-t[-1])))
    tpre=t[0]-np.arange(npre,0,-1.0); tpost=t[-1]+np.arange(1.0,npost+1)
    seed=SEED_EXT0+1000*g+r_; rng=np.random.default_rng(seed); aT=P.arr(P.pT)
    def sim(tv):
        tt=np.broadcast_to(tv,(3,4,len(tv))); mu=Eb(aT,tt,W0,SIG0)+P.B[...,None]
        return mu*chi2.rvs(62,size=mu.shape,random_state=rng)/62
    Epre=sim(tpre); Epost=sim(tpost)          # draw order: prefix block, then suffix block
    tt=np.concatenate([tpre,t,tpost]); E=np.concatenate([Epre,d['E'],Epost],-1)
    assert np.array_equal(E[...,npre:npre+L],d['E']) and np.array_equal(tt[npre:npre+L],t)
    mo=np.zeros((3,4,len(tt)),bool); mo[...,npre:npre+L]=d['mask']
    return dict(t=np.broadcast_to(tt,(3,4,len(tt))).copy(),E=E,mask_orig=mo,seed=seed,npre=npre,npost=npost,L_orig=L)

def pulse_width(P):
    """RMS width of each noise-free bin pulse (used only to construct E1/E3 scenarios)."""
    aT=P.arr(P.pT); tg=P.pk0[...,None]+np.linspace(-200,200,4001)[None,None,:]
    w=Eb(aT,tg,W0,SIG0); m=(w*tg).sum(-1)/w.sum(-1); return np.sqrt((w*(tg-m[...,None])**2).sum(-1)/w.sum(-1))

# ---------------------------------------------------------------- scenario masks (truth used ONLY here)
SCENARIOS=['E0-original','E0-extended','E1','E2r','E3']
def scenario_mask(scen,P,x,g,r_,seff):
    t=x['t']; info=dict(e9_records='',record_start='',record_end='')
    if scen=='E0-original': keep=x['mask_orig'].copy()
    elif scen=='E0-extended': keep=np.ones_like(x['mask_orig'])
    elif scen=='E1':
        st=np.full((3,4),-np.inf); st[:,:2]=P.pk0[:,:2]-2*seff[:,:2]; keep=t>=st[...,None]
    elif scen=='E3':
        st=np.full((3,4),-np.inf); st[:,0]=P.pk0[:,0]+6; st[:,1]=P.pk0[:,1]-2*seff[:,1]; keep=t>=st[...,None]
    elif scen=='E2r':
        k=np.random.default_rng(SEED_E2R0+1000*g+r_).integers(0,len(PRE9),3)
        s0=P.pk0[:,0]-PRE9[k]; e0=s0+LEN9[k]
        keep=(t>=s0[:,None,None])&(t<=e0[:,None,None])
        info=dict(e9_records=';'.join(map(str,k)),record_start=';'.join(f'{v:.2f}' for v in s0),record_end=';'.join(f'{v:.2f}' for v in e0),
                  ext_binds=int(np.sum((s0<t[0,0,0])|(e0>t[0,0,-1]))))
    keep=keep&(keep.sum(-1,keepdims=True)>=MINH)
    return keep,info

def observed_peaks(E,t,keep):
    """Hourly argmax inside the retained record; parabolic refinement only for interior maxima.
    obs_edge = observed maximum at the first or last retained sample."""
    s=np.where(keep,E,-np.inf); j=s.argmax(-1); has=keep.any(-1)
    first=keep.argmax(-1); last=keep.shape[-1]-1-keep[...,::-1].argmax(-1)
    th,tr=peaks_from(E,t,keep); edge=has&((j==first)|(j==last))
    assert not np.any(edge&(np.abs(tr-th)>0)), 'refinement applied at a record boundary'
    t_first=np.take_along_axis(t,first[...,None],-1)[...,0]; t_last=np.take_along_axis(t,last[...,None],-1)[...,0]
    return tr,edge,has,t_first,t_last

def coverage_rows(scen,P,x,keep,g,r_,info):
    tr,edge,has,tf,tl=observed_peaks(x['E'],x['t'],keep); out=[]
    for i in range(3):
        for j in range(4):
            h=bool(has[i,j]); excl=h and not (tf[i,j]<=P.pk0[i,j]<=tl[i,j])
            out.append(dict(bearing_spread_deg=g,rep=r_,scenario=scen,receiver=i,bin=j,bin_hz=FB[j],retained=h,n_retained_h=int(keep[i,j].sum()),
                pre_h_obs_peak=float(tr[i,j]-tf[i,j]) if h else np.nan,post_h_obs_peak=float(tl[i,j]-tr[i,j]) if h else np.nan,
                pre_h_true_peak=float(P.pk0[i,j]-tf[i,j]) if h else np.nan,post_h_true_peak=float(tl[i,j]-P.pk0[i,j]) if h else np.nan,
                true_peak_excluded=bool(excl),obs_edge_max=bool(edge[i,j]),ext_binds=info.get('ext_binds',0)))
    return out

# ---------------------------------------------------------------- inversion (no truth below this line)
def prior_centre(g,r_): return np.random.default_rng(SEED_PRIOR0+1000*g+r_).uniform(-CEN_OFF,CEN_OFF,2)
def smax(a,W,sig):
    c=(W[None]*a).sum(-1); tpk=global_pk(a,c,W,sig); return Eb(a,tpk[...,None],W,sig)[...,0],tpk
def prof2(S,E,m,A0,B0,Alo,Ahi,Blo,Bhi,iters=40):
    A=A0.copy(); B=B0.copy(); f=nll_bins(A,B,S,E,m)
    for _ in range(iters):
        mu=A[...,None]*S+B[...,None]; r=np.where(m,31*(E-mu)/mu**2,0); w=np.where(m,31/mu**2,0)
        gA=(r*S).sum(-1); gB=r.sum(-1); IAA=(w*S*S).sum(-1); IAB=(w*S).sum(-1); IBB=w.sum(-1)
        det=IAA*IBB-IAB**2; det=np.where(det>0,det,1e-300); dA=(IBB*gA-IAB*gB)/det; dB=(IAA*gB-IAB*gA)/det
        st=np.ones_like(A)
        for _ in range(10):
            An=np.clip(A+st*dA,Alo,Ahi); Bn=np.clip(B+st*dB,Blo,Bhi); fn_=nll_bins(An,Bn,S,E,m); ok=fn_<=f+1e-12
            if ok.all(): break
            st=np.where(ok,st,st/2)
        A=np.where(ok,An,A); B=np.where(ok,Bn,B); f=np.where(ok,fn_,f)
    return A,B
def nuis_bounds(E,keep):
    """Amplitude = peak height (energy units) of the full model pulse; background = constant level.
    Both bounded from the RETAINED observed energy only:
      background in [1e-3*median, max], amplitude in [1e-3*median, 10*max] per receiver-bin."""
    Em=np.where(keep,E,np.nan); has=keep.any(-1)
    with np.errstate(all='ignore'):
        med=np.nanmedian(np.where(has[...,None],Em,1.0),-1); mx=np.nanmax(np.where(has[...,None],Em,1.0),-1); p20=np.nanpercentile(np.where(has[...,None],Em,1.0),20,-1)
    Blo=np.where(has,1e-3*med,1.); Bhi=np.where(has,mx,1.); Alo=Blo.copy(); Ahi=np.where(has,10*mx,1.)
    B0=np.where(has,np.clip(p20,Blo,Bhi),1.); A0=np.where(has,np.clip(mx-B0,Alo,Ahi),1.)
    return dict(Blo=Blo,Bhi=Bhi,Alo=Alo,Ahi=Ahi,B0=B0,A0=A0)
def m2_eval(P,x,keep,nb,th):
    a=P.arr(th[:4]); W=Wf(th[4]); sig=th[5]; S=Eb(a,x['t'],W,sig); sm,tpk=smax(a,W,sig); Sn=S/np.maximum(sm,1e-300)[...,None]
    A,B=prof2(Sn,x['E'],keep,nb['A0'],nb['B0'],nb['Alo'],nb['Ahi'],nb['Blo'],nb['Bhi'])
    mu=(A[...,None]*Sn+B[...,None])[keep]; Em=x['E'][keep]; z=Em/mu
    return np.sign(Em-mu)*np.sqrt(np.maximum(62*(z-1-np.log(z)),0)),float(np.sum(31*(np.log(mu)+Em/mu))),A,B,tpk
def bounds_th(cen,x,keep):
    tt=x['t'][keep]; return (np.array([cen[0]-HALF,cen[1]-HALF,tt.min()-400,-36,0.045,4.]),np.array([cen[0]+HALF,cen[1]+HALF,tt.max(),36,0.070,36.]))
def grid_init(P,obs,use,cen):
    ge=np.arange(-HALF,HALF+1,GSTEP); EE,NN=np.meshgrid(cen[0]+ge,cen[1]+ge,indexing='ij'); EE,NN=EE.ravel(),NN.ravel()
    la,lo=loc((EE,NN)); R=np.array([gcd(la,lo,*r) for r in P.rec])
    ii,jj=np.where(use); X=np.c_[np.ones(len(ii)),XK[jj]]; y=obs[ii,jj][:,None]-C*FB[jj][:,None]*R[ii]
    beta=np.linalg.pinv(X)@y; sse=((y-X@beta)**2).sum(0)
    return EE,NN,beta[0],beta[1],sse
PNAMES=['east','north','tau','kappa','fp','sigma']
def bound_flags(x,lb,ub):
    tol=1e-3*(ub-lb); return [bool((x[i]-lb[i]<tol[i]) or (ub[i]-x[i]<tol[i])) for i in range(6)]
def lsq(fun,x0,lb,ub,xs):
    return least_squares(fun,np.clip(x0,lb+1e-6*(ub-lb),ub-1e-6*(ub-lb)),bounds=(lb,ub),method='trf',x_scale=xs,diff_step=1e-4,max_nfev=400,xtol=1e-10,ftol=1e-12,gtol=1e-10)
def fit_M2(P,x,keep,cen,obs,use_init,ncell=3,envs=ENV_STARTS):
    lb,ub=bounds_th(cen,x,keep); nb=nuis_bounds(x['E'],keep); t0=time.time()
    EE,NN,TAU,KAP_,_=grid_init(P,obs,use_init,cen); nll=np.empty(len(EE))
    for k in range(len(EE)):
        nll[k]=m2_eval(P,x,keep,nb,np.clip(np.array([EE[k],NN[k],TAU[k],KAP_[k],0.0575,20.]),lb,ub))[1]
    tg_=time.time()-t0; best=None; t1=time.time()
    for k in np.argsort(nll)[:ncell]:
        for fp,sg in envs:
            s=lsq(lambda q: m2_eval(P,x,keep,nb,q)[0],np.array([EE[k],NN[k],TAU[k],KAP_[k],fp,sg]),lb,ub,XS6)
            f=m2_eval(P,x,keep,nb,s.x)[1]
            if best is None or f<best[1]: best=(s,f)
    s,f=best; _,_,A,B,tpk=m2_eval(P,x,keep,nb,s.x)
    return dict(th=s.x,f=f,status=int(s.status),nfev=int(s.nfev),bflags=bound_flags(s.x,lb,ub),A=A,B=B,tpk=tpk,nb=nb,t_grid=tg_,t_local=time.time()-t1)
def fit_M1(P,x,keep,cen,obs,use,known_shape,ncell=3,envs=None):
    lb,ub=bounds_th(cen,x,keep); t0=time.time(); EE,NN,TAU,KAP_,sse=grid_init(P,obs,use,cen); tg_=time.time()-t0
    fi=[0,1,2,3] if known_shape else [0,1,2,3,4,5]
    if envs is None: envs=[(FP0,SIG0)] if known_shape else ENV_STARTS
    best=None; t1=time.time()
    for k in np.argsort(sse)[:ncell]:
        for fp,sg in envs:
            th0=np.array([EE[k],NN[k],TAU[k],KAP_[k],fp,sg]); st={}
            def res(q,th0=th0,st=st):
                th=th0.copy(); th[fi]=q; a=P.arr(th[:4]); W=Wf(th[4])
                if 't' not in st: st['t']=(W[None]*a).sum(-1)
                pk=global_pk(a,st['t'],W,th[5])
                if np.all(np.isfinite(pk)): st['t']=pk
                return (obs-pk)[use]
            s=lsq(res,th0[fi],lb[fi],ub[fi],XS6[fi]); f=float(2*s.cost)
            if best is None or f<best[1]: th=th0.copy(); th[fi]=s.x; best=(s,f,th)
    s,f,th=best; bf=bound_flags(th,lb,ub)
    if known_shape: bf[4]=bf[5]=False
    return dict(th=th,f=f,status=int(s.status),nfev=int(s.nfev),bflags=bf,t_grid=tg_,t_local=time.time()-t1)
def prefit_ok(use,nfree): return bool((use.sum(1)>=2).all() and use.sum()>nfree)
def accept(z):
    conv=z['status']>0; thb=any(z['bflags'][:4])
    return conv and not thb, ('' if conv and not thb else ('nonconverged' if not conv else 'theta_at_bound:'+'|'.join(n for n,b in zip(PNAMES[:4],z['bflags'][:4]) if b)))

# =====================================================================================
# v2 (2026-12-18): deterministic, state-free peak operator; M1 evaluation budget with fallback.
# Definitions below override the v1 inversion functions of the same name. Data generation
# (Problem, replay_evH1, extend_record, scenario masks, truth peaks) is unchanged.
# =====================================================================================
def _gslope(A,Wm,sig,t):
    d=A-t[:,None]; return (Wm*d*np.exp(-d**2/(2*sig**2))).sum(-1)
def _bisect(A,Wm,sig,lo,hi,iters=48):
    for _ in range(iters):
        m=0.5*(lo+hi); pos=_gslope(A,Wm,sig,m)>0; lo=np.where(pos,m,lo); hi=np.where(pos,hi,m)
    return 0.5*(lo+hi)
def peak_op(a,W,sig):
    """Global maximum time of each receiver-bin pulse f(t)=sum_k W_k exp(-(t-a_k)^2/(2 sig^2)); no state.
    Search interval [min a_k, max a_k]. Span < 2*sig: unimodal -> bisection on f' over the span.
    Otherwise, for those receiver-bins only: grid of step sig/8 over the span, then bisection on f' around the best grid point."""
    sh=a.shape[:-1]; A=a.reshape(-1,a.shape[-1]); Wm=np.broadcast_to(W[None],a.shape).reshape(A.shape)
    lo=A.min(-1); hi=A.max(-1); uni=(hi-lo)<2*sig; t=np.empty_like(lo)
    if uni.any(): t[uni]=_bisect(A[uni],Wm[uni],sig,lo[uni],hi[uni])
    mm=~uni
    if mm.any():
        Am,Wmm,L,H=A[mm],Wm[mm],lo[mm],hi[mm]; step=sig/8.; n=int(np.ceil((H-L).max()/step))+1
        tg=L[:,None]+np.minimum(np.arange(n)[None,:]*step,(H-L)[:,None])
        f=(Wmm[:,None,:]*np.exp(-(tg[...,None]-Am[:,None,:])**2/(2*sig**2))).sum(-1); j=f.argmax(-1)
        tj=np.take_along_axis(tg,j[:,None],-1)[:,0]; t[mm]=_bisect(Am,Wmm,sig,np.maximum(tj-step,L),np.minimum(tj+step,H))
    return t.reshape(sh)
def smax(a,W,sig):          # M2 pulse normalisation now uses the same peak operator
    tpk=peak_op(a,W,sig); return Eb(a,tpk[...,None],W,sig)[...,0],tpk
M1_BUDGET,M1_FALLBACK=100,400
def _fit_M1_once(P,x,keep,cen,obs,use,known_shape,ncell,envs,max_nfev):
    lb,ub=bounds_th(cen,x,keep); t0=time.time(); EE,NN,TAU,KAP_,sse=grid_init(P,obs,use,cen); tg_=time.time()-t0
    fi=[0,1,2,3] if known_shape else [0,1,2,3,4,5]
    if envs is None: envs=[(FP0,SIG0)] if known_shape else ENV_DENSE
    best=None; st=[]; t1=time.time()
    for k in np.argsort(sse)[:ncell]:
        for fp,sg in envs:
            th0=np.array([EE[k],NN[k],TAU[k],KAP_[k],fp,sg])
            def res(q,th0=th0):
                th=th0.copy(); th[fi]=q; return (obs-peak_op(P.arr(th[:4]),Wf(th[4]),th[5]))[use]
            s=least_squares(res,np.clip(th0[fi],lb[fi]+1e-6*(ub[fi]-lb[fi]),ub[fi]-1e-6*(ub[fi]-lb[fi])),bounds=(lb[fi],ub[fi]),method='trf',
                            x_scale=XS6[fi],diff_step=1e-4,max_nfev=max_nfev,xtol=1e-10,ftol=1e-12,gtol=1e-10)
            st.append(int(s.status)); f=float(2*s.cost)
            if best is None or f<best[1]: th=th0.copy(); th[fi]=s.x; best=(s,f,th)
    s,f,th=best; bf=bound_flags(th,lb,ub)
    if known_shape: bf[4]=bf[5]=False
    return dict(th=th,f=f,status=int(s.status),nfev=int(s.nfev),bflags=bf,t_grid=tg_,t_local=time.time()-t1,
                n_starts=len(st),n_starts_hit_limit=int(sum(v==0 for v in st)),budget_used=max_nfev)
def fit_M1(P,x,keep,cen,obs,use,known_shape,ncell=8,envs=None,budget=None):
    """State-free M1. Budget M1_BUDGET per start; if the winning start exhausted it (status 0), the whole multistart is repeated at M1_FALLBACK."""
    b=M1_BUDGET if budget is None else budget
    z=_fit_M1_once(P,x,keep,cen,obs,use,known_shape,ncell,envs,b); z['fallback']=False
    if z['status']==0 and b<M1_FALLBACK:
        t=z['t_grid']+z['t_local']; z=_fit_M1_once(P,x,keep,cen,obs,use,known_shape,ncell,envs,M1_FALLBACK); z['fallback']=True; z['t_local']+=t
    return z
