# ARCHIVE (verbatim copy, not re-run): analysis cell that produced E10_2c2E_pilot40_paired.csv
# Source: run notebook cell index 300. Depends on variables defined in earlier notebook cells (d: pilot-40 fits table with columns kerr, acc, ok250; SC: scenario order).
# Bootstrap: 5000 resamples of realisations within each geometry x scenario cell; 95% percentile intervals; seed 20261218.

rng=np.random.default_rng(20261218)
P=[]
w=d.pivot_table(index=['bearing_spread_deg','scenario','rep'],columns='method',values=['loc_err_km','kerr','acc','ok250'],aggfunc='first')
for ref in ['M1-A-screened','M1-C-screened']:
    for (g,s),x in w.groupby(level=[0,1]):
        a=x['ok250']['M2'].astype(bool).values; b=x['ok250'][ref].astype(bool).values
        j=(x['acc']['M2'].astype(bool)&x['acc'][ref].astype(bool)).values
        dl=(x['loc_err_km']['M2']-x['loc_err_km'][ref]).values[j]; dk=(x['kerr']['M2']-x['kerr'][ref]).values[j]
        bs=lambda v: np.percentile([np.median(rng.choice(v,len(v))) for _ in range(5000)],[2.5,97.5])
        dfrac=a.mean()-b.mean(); bf=[ (lambda i:(a[i].mean()-b[i].mean()))(rng.integers(0,len(a),len(a))) for _ in range(5000)]
        P.append(dict(geom=g,scenario=s,comparator=ref,n_pairs=len(a),diff_frac250=dfrac,diff_frac250_lo=np.percentile(bf,2.5),diff_frac250_hi=np.percentile(bf,97.5),
                      M2_only_ok=int((a&~b).sum()),ref_only_ok=int((~a&b).sum()),n_joint_acc=int(j.sum()),
                      med_dloc=np.median(dl),dloc_lo=bs(dl)[0],dloc_hi=bs(dl)[1],M2_closer=int((dl<0).sum()),med_dkappa=np.median(dk),dk_lo=bs(dk)[0],dk_hi=bs(dk)[1]))
PP=pd.DataFrame(P); PP['scenario']=pd.Categorical(PP.scenario,SC,ordered=True); PP=PP.sort_values(['comparator','geom','scenario'])
PP.to_csv('E10_2c2E_pilot40_paired.csv',index=False)
print(PP.round(2).to_string(index=False))
c=d[d.method.str.startswith('M1-C')&d.acc]
print('\nM1-C accepted fits with sigma_t at bound:',int(c.at_bound_sigma.astype(bool).sum()),'of',len(c),'| fp at bound:',int(c.at_bound_fp.astype(bool).sum()))
print('M1-C sigma_t values:',c.sigma_t_h.round(2).value_counts().head(4).to_dict(),'| fp:',c.fp_hz.round(4).value_counts().head(4).to_dict())
m=d[(d.method=='M2')]
print('M2 sigma/fp at bound:',int(m.at_bound_sigma.astype(bool).sum()),int(m.at_bound_fp.astype(bool).sum()),'| amp/bg at bound total:',int(m.n_amp_at_bound.sum()),int(m.n_bg_at_bound.sum()),'| true bg/amp inside bounds all:',m.true_bg_inside_bounds.all(),m.true_amp_inside_bounds.all())
print('M2 accepted fits with loc_err>100 km:',m[m.loc_err_km>100][['bearing_spread_deg','rep','scenario','loc_err_km']].to_string(index=False))
print('fallbacks in 40:',d.fallback.fillna(False).astype(bool).sum(),'| winning start hit limit:',d.best_start_hit_limit.fillna(False).astype(bool).sum())

