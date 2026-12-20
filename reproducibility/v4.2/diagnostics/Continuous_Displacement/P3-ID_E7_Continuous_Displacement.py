"""Read-only postprocessing of archived factorial coordinates; no simulations/resampling.
Usage: python P3-ID_E7_Continuous_Displacement.py --input-dir p3_collection --output-dir p3_displacement
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd

R=6371.0
KEY=['source_id','arm','receiver_id']
CONFIGS=['A','B','C','D']

def unit(lat,lon):
    p,l=np.deg2rad(lat),np.deg2rad(lon)
    return np.column_stack([np.cos(p)*np.cos(l),np.cos(p)*np.sin(l),np.sin(p)])

def summary(d,label):
    rows=[]
    for name,g in [('all',d),*list(d.groupby('arm'))]:
        for config,h in g.groupby('configuration'):
            distance=h.recomputed_geographic_error_km
            time=h.recomputed_signed_time_error_h
            rows.append(dict(population=label,arm=name,configuration=config,
                             records=len(h),sources=h.source_id.nunique(),
                             geographic_min_km=distance.min(),geographic_q25_km=distance.quantile(.25),
                             geographic_median_km=distance.median(),geographic_q75_km=distance.quantile(.75),
                             geographic_p90_km=distance.quantile(.9),geographic_max_km=distance.max(),
                             absolute_time_q25_h=time.abs().quantile(.25),
                             absolute_time_median_h=time.abs().median(),
                             absolute_time_q75_h=time.abs().quantile(.75),
                             absolute_time_p90_h=time.abs().quantile(.9),
                             signed_time_median_h=time.median(),early_release_count=int((time<0).sum())))
    return rows

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input-dir',required=True,type=Path)
    ap.add_argument('--output-dir',required=True,type=Path)
    args=ap.parse_args();source=args.input_dir/'factorial_records.csv'
    out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    x=pd.read_csv(source);x=x[x['mode'].eq('end_to_end')].copy()
    assert len(x)==768 and not x.duplicated(KEY+['configuration']).any()
    assert set(x.configuration)==set(CONFIGS)
    x=x[x.accepted_for_occupancy].copy()
    assert len(x)==573
    coord=['reference_lat_deg','reference_lon_deg','source_hat_lat_deg','source_hat_lon_deg']
    assert np.isfinite(x[coord]).all().all()
    assert (x[['reference_lat_deg','source_hat_lat_deg']].abs()<=90).all().all()
    u=unit(x.reference_lat_deg,x.reference_lon_deg);v=unit(x.source_hat_lat_deg,x.source_hat_lon_deg)
    x['recomputed_geographic_error_km']=R*np.arctan2(np.linalg.norm(np.cross(u,v),axis=1),np.einsum('ij,ij->i',u,v))
    x['recomputed_signed_time_error_h']=x.release_time_hat_h-x.reference_release_time_h
    geo_diff=(x.recomputed_geographic_error_km-x.geographic_error_km).abs().max()
    time_diff=(x.recomputed_signed_time_error_h-x.signed_time_error_h).abs().max()
    assert geo_diff<1e-8 and time_diff<1e-8
    assert np.allclose(x.recomputed_signed_time_error_h.abs(),x.abs_time_error_h,rtol=1e-12,atol=1e-10)
    cnt=x.groupby(KEY).configuration.nunique();common=cnt.index[cnt==4]
    ad=x[x.configuration.isin(['A','D'])].groupby(KEY).configuration.nunique()
    assert set(common)==set(ad.index[ad==2]) and len(common)==105
    x['common_all_four']=pd.MultiIndex.from_frame(x[KEY]).isin(common)
    y=x[x.common_all_four].copy()
    assert len(y)==420 and y.drop_duplicates(KEY).arm.value_counts().to_dict()=={'control':53,'joint':52}
    for field in ['reference_lat_deg','reference_lon_deg','reference_release_time_h','window_start_h','window_stop_h','bearing_hat_deg']:
        assert (y.groupby(KEY)[field].nunique()==1).all(),field
    columns=KEY+['configuration','common_all_four','window_start_h','window_stop_h']+coord+['reference_release_time_h','release_time_hat_h','geographic_error_km','recomputed_geographic_error_km','signed_time_error_h','recomputed_signed_time_error_h']
    x[columns].to_csv(out/'P3-ID_E7_continuous_records.csv',index=False)
    pd.DataFrame(summary(x,'own_accepted')+summary(y,'common_all_four')).to_csv(out/'P3-ID_E7_continuous_summary.csv',index=False)
    g=y.pivot(index=KEY,columns='configuration',values='recomputed_geographic_error_km')
    t=y.pivot(index=KEY,columns='configuration',values='recomputed_signed_time_error_h')
    pair=pd.DataFrame(index=g.index)
    for c in CONFIGS:
        pair['geographic_'+c+'_km']=g[c]
        pair['signed_time_'+c+'_h']=t[c]
    pair['geographic_D_minus_A_km']=g.D-g.A
    pair['absolute_time_D_minus_A_h']=t.D.abs()-t.A.abs()
    pair.reset_index().to_csv(out/'P3-ID_E7_continuous_common_pairs.csv',index=False)
    rows=[]
    for arm,z in [('all',pair),*list(pair.groupby(level='arm'))]:
        dis=z.geographic_D_minus_A_km;dt=z.absolute_time_D_minus_A_h
        rows.append(dict(arm=arm,n=len(z),geographic_worsened=int((dis>0).sum()),
                         geographic_improved=int((dis<0).sum()),geographic_unchanged=int((dis==0).sum()),
                         median_paired_geographic_increase_km=dis.median(),
                         absolute_time_worsened=int((dt>0).sum()),
                         absolute_time_improved=int((dt<0).sum()),
                         absolute_time_unchanged=int((dt==0).sum()),median_paired_absolute_time_increase_h=dt.median(),
                         D_earlier_than_reference=int((z.signed_time_D_h<0).sum())))
    pd.DataFrame(rows).to_csv(out/'P3-ID_E7_continuous_paired_summary.csv',index=False)
    (out/'P3-ID_E7_continuous_checks.json').write_text(json.dumps(dict(input_file=source.name,sha256=hashlib.sha256(source.read_bytes()).hexdigest(),earth_radius_km=R,accepted_config_records=len(x),common_keys=len(common),geo_max_difference_km=float(geo_diff),time_max_difference_h=float(time_diff)),indent=2))
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':main()
