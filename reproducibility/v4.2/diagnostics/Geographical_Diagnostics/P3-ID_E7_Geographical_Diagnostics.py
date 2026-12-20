"""Deterministic audit of frozen occupancy and thinning metrics; no simulations/resampling.
Usage: python P3-ID_E7_Geographical_Diagnostics.py --input-dir p3_collection --output-dir p3_geography
"""
import argparse, hashlib, json, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd

SCALES=[.25,1,2.5,5,10]
ARMS=['control','joint']
CONFIGS=['A','D']
KEY=['source_id','receiver_id']
COMPARISONS=[('eligible','accepted'),('accepted','reconstructed'),('eligible','reconstructed'),('common_ref','common_rec')]
INPUTS=['factorial_records.csv','E7_3a_source_manifest.csv','E7_3a5_results.zip','E7_3b1_change_metrics.csv','E7_3b2_metrics.csv','E7_3b2_maps.csv']

def idset(d):
    return set(d[KEY].itertuples(index=False,name=None))

def restrict(d,ids):
    return d[[k in ids for k in d[KEY].itertuples(index=False,name=None)]]

def member(d,kind,scale):
    p='reference' if kind=='reference' else 'source_hat'
    t='reference_release_time_h' if kind=='reference' else 'release_time_hat_h'
    lat,lon,h=d[p+'_lat_deg'],d[p+'_lon_deg'],d[t]
    assert np.isfinite(np.c_[lat,lon,h]).all() and (abs(lat)<=90).all()
    return set(zip(d.source_id,np.minimum(np.floor((lat+90)/scale),180/scale-1).astype(int),
                   np.floor(((lon+180)%360)/scale).astype(int),np.floor(h/24).astype(int)))

def cells(m,keep=None):
    return {r[1:] for r in m if keep is None or r[0] in keep}

def count(c):
    return Counter(x[:2] for x in c)

def occupancy(a,b):
    x,y=set(count(a)),set(count(b))
    return dict(reference_count=len(a),comparison_count=len(b),count_ratio=len(b)/len(a),
                cell_day_jaccard=len(a&b)/len(a|b),spatial_jaccard=len(x&y)/len(x|y),
                missed=len(a-b),false=len(b-a),shared_cell_days=len(a&b),union_cell_days=len(a|b),
                shared_spatial_cells=len(x&y),union_spatial_cells=len(x|y),
                reference_spatial_cells=len(x),reconstructed_spatial_cells=len(y))

def change(a,b,c,d):
    p,q,r,s=map(count,[a,b,c,d])
    keys=sorted(set(p)|set(q)|set(r)|set(s))
    ref=np.array([q[k]-p[k] for k in keys]); rec=np.array([s[k]-r[k] for k in keys])
    den=len(a)+len(b)
    return dict(reference_control=len(a),reference_joint=len(b),target_control=len(c),target_joint=len(d),
                reference_net=int(ref.sum()),target_net=int(rec.sum()),
                normalized_change_error=float(np.abs(rec-ref).sum()/den),
                false_increase=int(((ref<=0)&(rec>0)).sum()),false_decrease=int(((ref>=0)&(rec<0)).sum()),
                sign_agreement=float((np.sign(ref[ref!=0])==np.sign(rec[ref!=0])).mean()) if any(ref!=0) else np.nan)

def compare(actual,expected,keys):
    a=pd.DataFrame(actual)[expected.columns].sort_values(keys).reset_index(drop=True)
    b=expected.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-12)
    return len(b)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input-dir',required=True,type=Path)
    ap.add_argument('--output-dir',required=True,type=Path)
    args=ap.parse_args(); root=args.input_dir; out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    f=pd.read_csv(root/INPUTS[0]);f=f[f['mode'].eq('end_to_end') & f.configuration.isin(CONFIGS)]
    m=pd.read_csv(root/INPUTS[1]);ids=set(m.source_id)
    assert len(m)==32 and len(f)==384 and not f.duplicated(KEY+['arm','configuration']).any()
    assert set(f.source_id)==ids
    assert len(f[f.window_eligible])==384
    southern=sorted(m.source_id[m.center_lat_deg < -50])
    removed=set(southern[::2]);keep=ids-removed
    assert len(southern)==16 and len(removed)==8
    z=zipfile.ZipFile(root/INPUTS[2])
    def archived(name): return pd.read_csv(z.open('E7_3a5_results/'+name+'.csv'))
    archive_metrics=archived('occupancy_metrics')
    archive_members=archived('source_cell_membership')
    archive_regional=archived('regional_differences')
    archive_change=pd.read_csv(root/INPUTS[3])
    archive_loss=pd.read_csv(root/INPUTS[4])
    archive_lossmaps=pd.read_csv(root/INPUTS[5])

    occ=[]; memb=[]; regional=[]; changes=[]; losses=[]; loss_maps=[]
    for scale in SCALES:
        store={}
        for arm in ARMS:
            subset=f[f.arm.eq(arm)]
            common=set.intersection(*(idset(subset[subset.configuration.eq(cfg)&subset.accepted_for_occupancy]) for cfg in CONFIGS))
            for cfg in CONFIGS:
                g=subset[subset.configuration.eq(cfg)]
                accept=g[g.accepted_for_occupancy]; matched=restrict(accept,common)
                s={'eligible':member(g[g.window_eligible],'reference',scale),
                   'accepted':member(accept,'reference',scale),'reconstructed':member(accept,'reconstructed',scale),
                   'common_ref':member(matched,'reference',scale),'common_rec':member(matched,'reconstructed',scale)}
                store[(arm,cfg)]=s
                for name,items in s.items():
                    for sid,i,j,k in items: memb.append(dict(arm=arm,configuration=cfg,scale=scale,dataset=name,source_id=sid,lat_bin=i,lon_bin=j,day=k))
                for a,b in COMPARISONS:
                    p,q=cells(s[a]),cells(s[b]);label=a+'__'+b
                    occ.append(dict(arm=arm,configuration=cfg,scale=scale,comparison=label,**occupancy(p,q)))
                    cp,cq=count(p),count(q)
                    for i,j in cp.keys()|cq.keys():
                        regional.append(dict(arm=arm,configuration=cfg,scale=scale,comparison=label,lat_bin=i,lon_bin=j,reference_days=cp[i,j],comparison_days=cq[i,j],difference=cq[i,j]-cp[i,j]))
                for mode in ['operational','common']:
                    for ref in ['eligible','accepted']:
                        sm=s[ref] if mode=='operational' else s['common_ref']
                        rm=s['reconstructed'] if mode=='operational' else s['common_rec']
                        p,q=cells(sm),cells(rm);pl,ql=p-cells(sm,keep),q-cells(rm,keep)
                        a,b=count(pl),count(ql)
                        keys=set(count(p))|set(count(q))
                        spatial_overlap=sum(min(a[k],b[k]) for k in keys)
                        exact_overlap=len(pl&ql)
                        assert exact_overlap<=spatial_overlap
                        losses.append(dict(scale=scale,arm=arm,configuration=cfg,mode=mode,reference=ref,
                                           reference_loss=len(pl),reconstructed_loss=len(ql),
                                           loss_ratio=len(ql)/len(pl),normalized_change_error=sum(abs(a[k]-b[k]) for k in keys)/len(pl),
                                           overlap_loss=spatial_overlap,exact_lost_cell_day_overlap=exact_overlap,
                                           exact_loss_jaccard=exact_overlap/len(pl|ql)))
                        for i,j in keys:
                            loss_maps.append(dict(scale=scale,arm=arm,configuration=cfg,mode=mode,reference=ref,lat=-90+i*scale,lon=-180+j*scale,reference_change=-a[i,j],reconstructed_change=-b[i,j]))
            assert store[(arm,'A')]['common_ref']==store[(arm,'D')]['common_ref']
        for cfg in CONFIGS:
            for a,b in COMPARISONS[:3]:
                p,q,r,s=[cells(store[(arm,cfg)][ds]) for ds in [a,b] for arm in ARMS]
                changes.append(dict(configuration=cfg,scale=scale,comparison=a+'__'+b,**change(p,q,r,s)))
            group=f[f.configuration.eq(cfg)&f.accepted_for_occupancy]
            both=set.intersection(*(idset(group[group.arm.eq(arm)]) for arm in ARMS))
            p,q,r,s=[cells(member(restrict(group[group.arm.eq(arm)],both),kind,scale)) for kind in ['reference','reconstructed'] for arm in ARMS]
            changes.append(dict(configuration=cfg,scale=scale,comparison='matched_accepted__reconstructed',**change(p,q,r,s)))
    verified={}
    verified['occupancy_metrics_rows']=compare(occ,archive_metrics,['arm','configuration','scale','comparison'])
    verified['source_membership_rows']=compare(memb,archive_members,list(archive_members.columns))
    verified['regional_difference_rows']=compare(regional,archive_regional,['arm','configuration','scale','comparison','lat_bin','lon_bin'])
    verified['change_metrics_rows']=compare(changes,archive_change,['configuration','scale','comparison'])
    verified['thinning_metrics_rows']=compare(losses,archive_loss,['scale','arm','configuration','mode','reference'])
    verified['thinning_map_rows']=compare(loss_maps,archive_lossmaps,['scale','arm','configuration','mode','reference','lat','lon'])
    res=archived('resampling_sensitivity')
    assert len(res)==10 and (res.valid_replicates==10000).all()
    # A subset of disjoint sets cannot overlap; no new bootstrap draws.
    for row in occ:
        if row['scale']==.25 and row['comparison']=='accepted__reconstructed':
            assert row['reference_count']==row['comparison_count'] and row['shared_cell_days']==0
    for name,rows in [('occupancy',occ),('change',changes),('thinning',losses)]:
        pd.DataFrame(rows).to_csv(out/('P3-ID_E7_geography_'+name+'.csv'),index=False)
    hashes={name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in INPUTS}
    (out/'P3-ID_E7_geography_checks.json').write_text(json.dumps(dict(verified=verified,removed_sources=sorted(removed),sha256=hashes),indent=2))
    print(verified)
    print('Removed:',sorted(removed))
    print(pd.DataFrame(occ).query("scale==10 and comparison in ['accepted__reconstructed','common_ref__common_rec']").to_string(index=False))
    print(pd.DataFrame(losses).query("scale==10 and mode=='operational' and reference=='eligible'").to_string(index=False))

if __name__=='__main__':main()
