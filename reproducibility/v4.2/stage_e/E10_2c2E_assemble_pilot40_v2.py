"""Assemble the consistent 40-realisation E10.2c.2E pilot under implementation v2.
Inputs (same folder):
  E10_2c2E_pilot_fits.csv            original v1 pilot (25 realisations; read only)
  E10_2c2E_v2_verification.csv       verified v2 refits of those 25 realisations
  E10_2c2E_pilotv2_fits.csv          v2 continuation (180 deg, reps 5-19)
Output: E10_2c2E_pilot40_v2_fits.csv  (+ a printed completeness check)

For the first 25 realisations, the v2-verified fields replace the v1 values:
  accepted, reject_reason, status, objective, east_km, north_km, kappa, fp_hz, sigma_t_h, loc_err_km (+ derived |errors|),
  fallback, n_starts_hit_limit, reused_from_naive, best_start_hit_limit, sec (cloud runtime), bg_ratio_med (M2).
The verification did not store tau_h, per-parameter bound flags, nfev or the remaining M2 nuisance summaries; those keep
their v1 values and are listed in the column 'fields_from_v1'. The verification showed v1 and v2 agree to <=0.0045 km in
location, <=4.4e-4 in kappa, <=5e-6 in objective and identically in every acceptance decision.
"""
import pandas as pd, numpy as np
KEY=['bearing_spread_deg','rep','scenario','method']; KAP,SIG0,FP0=12,12.0,0.055
V1=pd.read_csv('E10_2c2E_pilot_fits.csv'); VER=pd.read_csv('E10_2c2E_v2_verification.csv'); CONT=pd.read_csv('E10_2c2E_pilotv2_fits.csv')
VER=VER[VER.version=='v2'].rename(columns={'geom':'bearing_spread_deg','reused':'reused_from_naive','best_hit_limit':'best_start_hit_limit'})
assert not VER.duplicated(KEY).any() and not V1.duplicated(KEY).any() and not CONT.duplicated(KEY).any()
over=['accepted','reject_reason','status','objective','east_km','north_km','kappa','fp_hz','sigma_t_h','loc_err_km','fallback','n_starts_hit_limit',
      'reused_from_naive','best_start_hit_limit','sec','bg_ratio_med']
A=V1.merge(VER[KEY+[c for c in over if c in VER.columns]],on=KEY,how='left',suffixes=('_v1',''),indicator=True)
assert (A._merge=='both').all(), 'some original rows have no verified v2 refit'
# the v2-verified value is used wherever the verification stored the field (columns with suffix _v1 are the superseded v1 values)
A['kappa_abs_err']=(A.kappa-KAP).abs(); A['sigma_abs_err']=(A.sigma_t_h-SIG0).abs(); A['fp_abs_err']=(A.fp_hz-FP0).abs()
A['impl_version']='v2-verified'; A['fields_from_v1']='tau_h;at_bound_*;nfev;t_grid_s;t_local_s;M2 nuisance summaries except bg_ratio_med'
# drop only the superseded v1 copies of the overridden fields (the provenance column 'fields_from_v1' also ends in _v1 and must be kept)
A=A.drop(columns=[c+'_v1' for c in over if c+'_v1' in A.columns]+['_merge'])
CONT=CONT.assign(fields_from_v1='none')
OUT=pd.concat([A,CONT],ignore_index=True,sort=False)
n=OUT.groupby('bearing_spread_deg').rep.nunique().to_dict(); per=OUT.groupby(['bearing_spread_deg','rep']).size()
print('realisations per geometry:',n,'| rows per realisation:',sorted(per.unique()),'| duplicate keys:',int(OUT.duplicated(KEY).sum()))
assert OUT.fields_from_v1.notna().all() and (OUT.fields_from_v1!='').all(), 'provenance labels missing'
assert n=={90:20,180:20} and set(per.unique())=={25} and not OUT.duplicated(KEY).any(), 'pilot not complete/consistent'
OUT.to_csv('E10_2c2E_pilot40_v2_fits.csv',index=False); print('written E10_2c2E_pilot40_v2_fits.csv',len(OUT),'rows')
