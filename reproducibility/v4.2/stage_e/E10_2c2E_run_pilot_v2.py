"""E10.2c.2E pilot continuation with implementation v2 (E10_2c2E_core_v2.py).

Approved scope: 180 deg, realisations 5-19 (completes the 40-realisation pilot). Nothing else.
  python3 E10_2c2E_run_pilot_v2.py
Configuration identical to the v1 pilot: same seeds (noise replay, extension, E9 draws, prior centres), same observation
masks, same multistart (M2: 3 grid cells x 4 envelope starts; M1-A: 8 cells; M1-C: 8 cells x 16 envelope starts).
v2 differences: deterministic state-free peak operator (also used for M2 pulse normalisation); M1 budget 100 evaluations per
start with automatic fallback to 400 when the winning start exhausts its budget; a screened M1 fit reuses the naive fit
when the two peak masks are identical.

Outputs (separate, versioned; original pilot files are never written):
  E10_2c2E_pilotv2_fits.csv, E10_2c2E_pilotv2_nuisance.csv, E10_2c2E_pilotv2_coverage.csv,
  E10_2c2E_pilotv2_timing.txt, E10_2c2E_pilotv2_manifest.json (SHA-256 of the original pilot files, before and after)
Saved after every realisation. On restart the checkpoint is validated completely before resuming; any inconsistency stops the run.
"""
import os, sys, time, json, hashlib, numpy as np, pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from E10_2c2E_core_v2 import *

IMPL='v2'; GEOM=180; REPS=list(range(5,20))
FITS,NUIS,COVP,TIMING,MANIFEST=('E10_2c2E_pilotv2_fits.csv','E10_2c2E_pilotv2_nuisance.csv','E10_2c2E_pilotv2_coverage.csv',
                                'E10_2c2E_pilotv2_timing.txt','E10_2c2E_pilotv2_manifest.json')
ORIGINAL=['E10_2c2E_pilot_fits.csv','E10_2c2E_pilot_nuisance.csv','E10_2c2E_pilot_coverage.csv']
KEY=['bearing_spread_deg','rep','scenario','method']; METHODS=['M2','M1-A-naive','M1-C-naive','M1-A-screened','M1-C-screened']

def sha(f): return hashlib.sha256(open(f,'rb').read()).hexdigest() if os.path.exists(f) else None
orig_hash={f:sha(f) for f in ORIGINAL}
for f in (FITS,NUIS,COVP): assert f not in ORIGINAL

# ---------------- complete checkpoint validation
def validate_checkpoint():
    if not os.path.exists(FITS):
        for f in (NUIS,COVP): assert not os.path.exists(f), f'{f} exists without {FITS}: inconsistent checkpoint'
        return [],[],[],set()
    F=pd.read_csv(FITS); N=pd.read_csv(NUIS) if os.path.exists(NUIS) else pd.DataFrame(columns=['bearing_spread_deg','rep'])
    C=pd.read_csv(COVP) if os.path.exists(COVP) else pd.DataFrame(columns=['bearing_spread_deg','rep'])
    errs=[]
    if (F.impl_version!=IMPL).any(): errs.append('rows from another implementation version')
    if F.duplicated(KEY).any(): errs.append('duplicate fit keys')
    reps=set(zip(F.bearing_spread_deg,F.rep))
    for g,r_ in sorted(reps):
        f=F[(F.bearing_spread_deg==g)&(F.rep==r_)]
        if g!=GEOM or r_ not in REPS: errs.append(f'unexpected realisation {g}/{r_}')
        if len(f)!=25 or set(f.scenario)!=set(SCENARIOS) or set(f.method)!=set(METHODS): errs.append(f'{g}/{r_}: incomplete fit rows ({len(f)})')
        c=C[(C.bearing_spread_deg==g)&(C.rep==r_)]
        if len(c)!=60: errs.append(f'{g}/{r_}: coverage rows {len(c)} != 60')
        n=N[(N.bearing_spread_deg==g)&(N.rep==r_)]; m2=f[(f.method=='M2')&f.prefit_ok.astype(bool)]
        if len(n)!=int(m2.n_bins_retained.sum()): errs.append(f'{g}/{r_}: nuisance rows {len(n)} != retained M2 bins {int(m2.n_bins_retained.sum())}')
        # seeds recorded must equal the seeds the configuration implies
        if not np.allclose(f.prior_east,prior_centre(g,r_)[0]) or not np.allclose(f.prior_north,prior_centre(g,r_)[1]): errs.append(f'{g}/{r_}: prior centre mismatch')
        if (f.ext_seed!=SEED_EXT0+1000*g+r_).any(): errs.append(f'{g}/{r_}: extension seed mismatch')
    extra=(set(zip(N.bearing_spread_deg,N.rep))|set(zip(C.bearing_spread_deg,C.rep)))-reps
    if extra: errs.append(f'nuisance/coverage rows for realisations without fits: {sorted(extra)}')
    if errs: raise SystemExit('CHECKPOINT VALIDATION FAILED - nothing was run:\n  '+'\n  '.join(errs))
    print(f'checkpoint valid: {len(reps)} completed realisations {sorted(r for _,r in reps)}')
    return F.to_dict('records'),N.to_dict('records'),C.to_dict('records'),reps
rows,nrows,crows,done=validate_checkpoint()

# ---------------- fits
T0=time.time(); per=[]
P,D=replay_evH1(GEOM,2,max(REPS)+1); D=dict(D); seff=pulse_width(P)
for r_ in REPS:
    if (GEOM,r_) in done: continue
    g=GEOM; d=D[r_]; tr0=time.time(); x=extend_record(P,d,g,r_); cen=prior_centre(g,r_)
    for scen in SCENARIOS:
        keep,info=scenario_mask(scen,P,x,g,r_,seff); cr=coverage_rows(scen,P,x,keep,g,r_,info); crows+=cr
        obs,edge,has,tf,tl=observed_peaks(x['E'],x['t'],keep); excl=np.array([c['true_peak_excluded'] for c in cr]).reshape(3,4)
        base=dict(impl_version=IMPL,bearing_spread_deg=g,rep=r_,scenario=scen,prior_east=cen[0],prior_north=cen[1],ext_seed=x['seed'],ext_pre_h=x['npre'],ext_post_h=x['npost'],
                  e9_records=info['e9_records'],record_start=info['record_start'],record_end=info['record_end'],
                  n_bins_retained=int(has.sum()),n_obs_edge_max=int(edge.sum()),n_true_peak_excluded=int(excl.sum()),n_retained_samples=int(keep.sum()))
        t0=time.time()
        if (has.sum(1)>=2).all():
            z=fit_M2(P,x,keep,cen,obs,has); th=z['th']; ok,why=accept(z); m=has; nb=z['nb']
            Br=(z['B']/P.B)[m]; Ar=(z['A']/P.speak)[m]
            ab=((z['A']<=nb['Alo']*(1+1e-9))|(z['A']>=nb['Ahi']*(1-1e-9)))&m; bb=((z['B']<=nb['Blo']*(1+1e-9))|(z['B']>=nb['Bhi']*(1-1e-9)))&m
            tmin=np.where(keep,x['t'],np.inf).min(-1); tmax=np.where(keep,x['t'],-np.inf).max(-1)
            out=dict(method='M2',prefit_ok=True,accepted=ok,reject_reason=why,status=z['status'],nfev=z['nfev'],objective=z['f'],
                east_km=th[0],north_km=th[1],tau_h=th[2],kappa=th[3],fp_hz=th[4],sigma_t_h=th[5],**{f'at_bound_{n}':b for n,b in zip(PNAMES,z['bflags'])},
                loc_err_km=float(gcd(*loc(th[:2]),*X0)),kappa_abs_err=abs(th[3]-KAP),sigma_abs_err=abs(th[5]-SIG0),fp_abs_err=abs(th[4]-FP0),
                n_amp_at_bound=int(ab.sum()),n_bg_at_bound=int(bb.sum()),
                bg_ratio_med=float(np.median(Br)),bg_ratio_min=float(Br.min()),bg_ratio_max=float(Br.max()),bg_abs_logratio_med=float(np.median(np.abs(np.log(Br)))),
                amp_ratio_med=float(np.median(Ar)),amp_ratio_min=float(Ar.min()),amp_ratio_max=float(Ar.max()),
                true_bg_inside_bounds=int(np.sum(m&(P.B>=nb['Blo'])&(P.B<=nb['Bhi']))),true_amp_inside_bounds=int(np.sum(m&(P.speak>=nb['Alo'])&(P.speak<=nb['Ahi']))),
                n_model_peak_outside_record=int(np.sum(m&((z['tpk']<tmin)|(z['tpk']>tmax)))),t_grid_s=z['t_grid'],t_local_s=z['t_local'])
            for i in range(3):
                for j in range(4):
                    if m[i,j]: nrows.append(dict(impl_version=IMPL,bearing_spread_deg=g,rep=r_,scenario=scen,receiver=i,bin=j,bin_hz=FB[j],A=z['A'][i,j],A_true=P.speak[i,j],
                        A_lo=nb['Alo'][i,j],A_hi=nb['Ahi'][i,j],B=z['B'][i,j],B_true=P.B[i,j],B_lo=nb['Blo'][i,j],B_hi=nb['Bhi'][i,j],model_peak=z['tpk'][i,j],
                        true_peak=P.pk0[i,j],record_first=tmin[i,j],record_last=tmax[i,j],obs_edge_max=bool(edge[i,j]),true_peak_excluded=bool(excl[i,j])))
        else: out=dict(method='M2',prefit_ok=False,accepted=False,reject_reason='prefit_coverage')
        rows.append({**base,**out,'sec':time.time()-t0})
        for shape,known,nfree in (('M1-A',True,4),('M1-C',False,6)):
            cache={}
            for nm,use in (('naive',has),('screened',has&~edge)):
                t0=time.time(); lab=f'{shape}-{nm}'
                if prefit_ok(use,nfree):
                    k=use.tobytes(); reused=k in cache
                    z=cache[k] if reused else fit_M1(P,x,keep,cen,obs,use,known,ncell=8,envs=None if known else ENV_DENSE)
                    cache[k]=z; th=z['th']; ok,why=accept(z)
                    out=dict(method=lab,prefit_ok=True,accepted=ok,reject_reason=why,status=z['status'],nfev=z['nfev'],objective=z['f'],
                        east_km=th[0],north_km=th[1],tau_h=th[2],kappa=th[3],fp_hz=th[4],sigma_t_h=th[5],**{f'at_bound_{n}':b for n,b in zip(PNAMES,z['bflags'])},
                        loc_err_km=float(gcd(*loc(th[:2]),*X0)),kappa_abs_err=abs(th[3]-KAP),sigma_abs_err=abs(th[5]-SIG0),fp_abs_err=abs(th[4]-FP0),
                        n_peaks_used=int(use.sum()),n_edge_peaks_used=int((use&edge).sum()),t_grid_s=z['t_grid'],t_local_s=z['t_local'],
                        budget_used=z['budget_used'],fallback=z['fallback'],best_start_hit_limit=z['status']==0,
                        n_starts=z['n_starts'],n_starts_hit_limit=z['n_starts_hit_limit'],reused_from_naive=reused)
                else: out=dict(method=lab,prefit_ok=False,accepted=False,reject_reason='prefit_peaks',n_peaks_used=int(use.sum()))
                rows.append({**base,**out,'sec':0.0 if out.get('reused_from_naive') else time.time()-t0})
    pd.DataFrame(rows).to_csv(FITS,index=False); pd.DataFrame(nrows).to_csv(NUIS,index=False); pd.DataFrame(crows).to_csv(COVP,index=False)
    per.append(time.time()-tr0); print(f'{g} deg rep {r_}: {per[-1]:.0f} s (elapsed {time.time()-T0:.0f} s)',flush=True)

after={f:sha(f) for f in ORIGINAL}; assert after==orig_hash, 'ORIGINAL PILOT FILES CHANGED'
json.dump(dict(impl_version=IMPL,geometry=GEOM,reps=REPS,original_sha256_before=orig_hash,original_sha256_after=after,
               m1_budget=M1_BUDGET,m1_fallback=M1_FALLBACK),open(MANIFEST,'w'),indent=1)
F=pd.DataFrame(rows)
with open(TIMING,'w') as fh:
    fh.write(f'impl {IMPL}; realisations run this session: {len(per)}; mean {np.mean(per) if per else 0:.1f} s per realisation; total {time.time()-T0:.0f} s\n')
    fh.write(F.groupby(['scenario','method']).sec.agg(['mean','max']).round(2).to_string()+'\n')
    m1=F[F.method.str.startswith('M1')&F.prefit_ok.astype(bool)]
    fh.write(f"M1 fits: {len(m1)}; fallbacks to 400: {int(m1.fallback.fillna(False).astype(bool).sum())}; reused screened fits: {int(m1.reused_from_naive.fillna(False).astype(bool).sum())}\n")
print(open(TIMING).read()); print('original pilot files unchanged (SHA-256 verified)')
