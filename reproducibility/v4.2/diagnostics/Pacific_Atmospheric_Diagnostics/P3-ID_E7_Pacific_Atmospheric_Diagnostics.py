"""Check existing 2015 Pacific fit and atmospheric samples; no storm tracking or resampling.
Usage: python P3-ID_E7_Pacific_Atmospheric_Diagnostics.py --input-dir p3_collection --output-dir p3_pacific
Requires numpy, pandas and system libnetcdf (read-only C API). No new data download.
"""
import argparse, ctypes as C, ctypes.util, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd

INPUTS=['E7_4b2_directional_diagnostics.csv','E7_4c4e1_matched.csv.gz','E7_4c4e3_samples.csv.gz',
        'E7_4c4e3_summary.csv','E7_4c4e4_geometry.csv.gz','ERA5_Pacific_20150422_20150505.nc']
EPOCH=pd.Timestamp('2015-04-22')
K=9.81*3600/(4*np.pi*1000)
R=6371.0
BUOY=(-19.4,-85.1)
CAV=(-52.0,-144.0) # Cavaleri et al. (2022), section 3 and Fig. 3, point B at 27 Apr 00 UTC
CAV_TIME=pd.Timestamp('2015-04-27')

def nc_arrays(path):
    lib=C.CDLL(ctypes.util.find_library('netcdf'))
    lib.nc_strerror.restype=C.c_char_p
    def check(code):
        if code: raise RuntimeError(lib.nc_strerror(code).decode())
    n=C.c_int();check(lib.nc_open(str(path).encode(),0,C.byref(n)))
    def get(name):
        v=C.c_int();check(lib.nc_inq_varid(n,name.encode(),C.byref(v)))
        nd=C.c_int();dim=(C.c_int*32)()
        check(lib.nc_inq_var(n,v,None,None,C.byref(nd),dim,None))
        shape=[]
        for d in dim[:nd.value]:
            size=C.c_size_t();check(lib.nc_inq_dimlen(n,d,C.byref(size)));shape.append(size.value)
        a=np.empty(shape,dtype='float64')
        check(lib.nc_get_var_double(n,v,a.ctypes.data_as(C.POINTER(C.c_double))))
        return a
    try:
        yield get
    finally:check(lib.nc_close(n))

def compare(a,b,abs_tol=1e-8):
    a=np.asarray(a,float);b=np.asarray(b,float)
    np.testing.assert_allclose(a,b,atol=abs_tol,rtol=0,equal_nan=True)
    return float(np.max(np.abs(a[np.isfinite(a)]-b[np.isfinite(a)]),initial=0))

def dt_hours(s):
    return (pd.to_datetime(s,format='mixed')-EPOCH).dt.total_seconds().to_numpy()/3600

def destination(distance,bearing):
    p,l=np.deg2rad(BUOY); theta=np.deg2rad(bearing); d=distance/R
    y=np.arcsin(np.sin(p)*np.cos(d)+np.cos(p)*np.sin(d)*np.cos(theta))
    x=l+np.arctan2(np.sin(theta)*np.sin(d)*np.cos(p),np.cos(d)-np.sin(p)*np.sin(y))
    return float(np.rad2deg(y)),float(np.rad2deg(x)%360)

def distance(lat1,lon1,lat2,lon2):
    p,q,l,m=np.deg2rad([lat1,lat2,lon1,lon2])
    z=np.sin((p-q)/2)**2+np.cos(p)*np.cos(q)*np.sin((l-m)/2)**2
    return float(2*R*np.arcsin(np.sqrt(np.clip(z,0,1))))

def fit_points(ridge):
    out=[]
    for label,g in [('full',ridge),('omit_first_10',ridge.iloc[10:])]:
        t=(pd.to_datetime(g.time_utc)-pd.to_datetime(g.time_utc.iloc[0])).dt.total_seconds().to_numpy()/3600
        assert np.allclose(np.diff(t),1)
        z=g.density*g.r1*np.exp(1j*np.deg2rad(g.alpha1))
        bearing=np.rad2deg(np.angle(z.sum()))%360
        for cfg,col,reverse in [('A','native_hz',False),('B','native_hz',True),('C','quadratic_hz',False),('D','quadratic_hz',True)]:
            f=g[col].to_numpy(); tc=t-t.mean();fc=f-f.mean();cov=np.dot(tc,fc)
            slope=np.dot(tc,tc)/cov if reverse else cov/np.dot(fc,fc)
            d=K*slope; y,x=destination(d,bearing)
            release=pd.Timestamp(g.time_utc.iloc[0])+pd.to_timedelta(t.mean()-slope*f.mean(),unit='h')
            out.append(dict(window=label,config=cfg,n=len(g),r2=np.corrcoef(t,f)[0,1]**2,
                            distance_km=d,bearing_deg=bearing,latitude=y,longitude_e=x,release_utc=release,
                            contextual_distance_to_Cavaleri_B_km=distance(y,x,*CAV),
                            hours_before_Cavaleri_27Apr00=(CAV_TIME-release).total_seconds()/3600))
    return pd.DataFrame(out)

def main():
    p=argparse.ArgumentParser();p.add_argument('--input-dir',required=True,type=Path);p.add_argument('--output-dir',required=True,type=Path);args=p.parse_args()
    root=args.input_dir;out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    ridge=pd.read_csv(root/INPUTS[0]);assert len(ridge)==109
    x=pd.read_csv(root/INPUTS[1]);q=pd.read_csv(root/INPUTS[2]);old=pd.read_csv(root/INPUTS[3]);g=pd.read_csv(root/INPUTS[4])
    assert len(x)==160004 and len(q)==160000
    assert not x.duplicated(['block_h','config','replicate']).any()
    assert not q.duplicated(['block','config','replicate']).any()
    fits=fit_points(ridge);point=x[x.block_h.eq(0)].set_index('config').sort_index()
    full=fits[fits.window.eq('full')].set_index('config').sort_index()
    checks={}
    for k in ['distance_km','bearing_deg','latitude','longitude_e']:
        checks['point_fit_'+k+'_max_diff']=compare(full[k],point[k],1e-8)
    checks['point_release_max_diff_seconds']=float(np.max(np.abs((full.release_utc-pd.to_datetime(point.release_utc,format='mixed')).dt.total_seconds())))
    assert checks['point_release_max_diff_seconds']<1e-5
    # Read existing ERA5 variables only. Retain time series only at already sampled grid cells.
    reader=nc_arrays(root/INPUTS[5]);get=next(reader)
    try:
        h=get('valid_time');la=get('latitude');lo=get('longitude')
        assert len(h)==112 and len(la)==321 and len(lo)==521 and np.allclose(h,np.arange(112)*3)
        assert np.allclose(np.diff(la),-.25) and np.allclose(np.diff(lo),.25)
        th=dt_hours(x.release_utc);yy=x.latitude.to_numpy();xx=x.longitude_e.to_numpy()
        ok=(th>=h.min())&(th<=h.max())&(yy>=la.min())&(yy<=la.max())&(xx>=lo.min())&(xx<=lo.max())
        assert np.array_equal(ok,x.in_domain.to_numpy())
        ids=np.flatnonzero(ok); j=np.rint((la[0]-yy[ids])/.25).astype(int);k=np.rint((xx[ids]-lo[0])/.25).astype(int)
        it=np.rint(th[ids]/3).astype(int);iceit=(np.floor(th[ids]/24)*8).astype(int)
        checks['domain_covered_rows_including_point']=len(ids)
        compare(la[j],x.grid_lat.iloc[ids]);compare(lo[k],x.grid_lon_e.iloc[ids])
        checks['wind_offset_max_diff_h']=compare(h[it]-th[ids],x.wind_time_offset_h.iloc[ids])
        pos,back=np.unique(j*len(lo)+k,return_inverse=True);jy,kx=np.divmod(pos,len(lo))
        u=get('u10')[:,jy,kx];v=get('v10')[:,jy,kx];ice=get('siconc')[:,jy,kx]
        checks['raw_u10_max_diff']=compare(u[it,back],x.u10.iloc[ids])
        checks['raw_v10_max_diff']=compare(v[it,back],x.v10.iloc[ids])
        checks['raw_ice_max_diff']=compare(ice[iceit,back],x.ice.iloc[ids],1e-7)
        phi=np.deg2rad(la[jy]);dl=np.deg2rad(274.9-lo[kx]);pr=np.deg2rad(-19.4)
        east=np.sin(dl)*np.cos(pr);north=np.cos(phi)*np.sin(pr)-np.sin(phi)*np.cos(pr)*np.cos(dl)
        norm=np.hypot(east,north)
        w=u*(east/norm)+v*(north/norm)
        checks['raw_projected_wind_max_diff']=compare(w[it,back],x.parallel.iloc[ids])
        # Check archived paired samples and exact pre-release averages without new resampling.
        s=x[x.block_h.gt(0)].rename(columns={'block_h':'block'}).reset_index(names='original_index')
        merged=s.merge(q,on=['block','config','replicate'],suffixes=('_pointmatch','_paired'),validate='one_to_one')
        assert len(merged)==160000 and np.array_equal(merged.in_domain_pointmatch,merged.in_domain_paired)
        valid=merged[merged.in_domain_pointmatch].copy()
        oi=valid.original_index.to_numpy(); lookup=np.full(len(x),-1,dtype=int);lookup[ids]=back
        col=lookup[oi];assert (col>=0).all()
        hour=dt_hours(valid.release_utc_paired)
        checks['paired_wind_max_diff']=compare(valid.parallel_pointmatch,valid.parallel_paired)
        cum=np.concatenate([np.zeros_like(w[:1]),np.cumsum((w[:-1]+w[1:])*1.5,axis=0)],axis=0)
        def integral(t,c):
            jj=np.minimum(np.floor(t/3).astype(int),len(h)-2);dt=t-h[jj]
            return cum[jj,c]+dt*w[jj,c]+dt**2/6*(w[jj+1,c]-w[jj,c])
        for T in [6,12,24]:
            good=hour>=T
            vals=(integral(hour[good],col[good])-integral(hour[good]-T,col[good]))/T
            checks['mean'+str(T)+'_max_diff']=compare(vals,valid.loc[good,'mean'+str(T)],1e-8)
            assert valid.loc[~good,'mean'+str(T)].isna().all()
        # Verify the archived four space-time combinations at the same paired cells/times.
        assert not g.duplicated(['block','replicate']).any()
        z=valid[valid.config.isin(['A','D'])].copy();z['idx']=lookup[z.original_index.to_numpy()]
        z['time_idx']=np.rint(dt_hours(z.release_utc_paired)/3).astype(int)
        a=z[z.config.eq('A')].set_index(['block','replicate']);d=z[z.config.eq('D')].set_index(['block','replicate'])
        geom=g.set_index(['block','replicate']).sort_index()
        assert set(geom.index)==set(a.index)&set(d.index)
        a=a.loc[geom.index];d=d.loc[geom.index];aa=w[a.time_idx,a.idx];dd=w[d.time_idx,d.idx];da=w[a.time_idx,d.idx];ad=w[d.time_idx,a.idx]
        for label,val in [('A_at_A',aa),('D_at_D',dd),('D_at_A_time',da),('A_at_D_time',ad),
                          ('spatial',.5*((da-aa)+(dd-ad))),('temporal',.5*((ad-aa)+(dd-da)))]:
            checks['geometry_'+label+'_max_diff']=compare(val,geom[label])
        checks['geometry_closure_max_diff']=compare(geom.spatial+geom.temporal,geom.D_at_D-geom.A_at_A)
    finally:
        reader.close()
    # Independently regenerate archived summary from already stored sample rows.
    rows=[];signrows=[]
    for L,part in q.groupby('block'):
        for metric in ['parallel','mean6','mean12','mean24','ice']:
            w=part.pivot(index='replicate',columns='config',values=metric)
            for scope,cols in [('AD',['A','D']),('ABCD',list('ABCD'))]:
                v=w[cols].dropna();delta=v.D-v.A
                r=dict(block=L,metric=metric,scope=scope,n=len(v),delta_median=delta.median(),delta_q025=delta.quantile(.025),delta_q975=delta.quantile(.975),D_gt_A=(delta>0).mean(),D_lt_A=(delta<0).mean())
                for c in cols:r.update({c+'_median':v[c].median(),c+'_positive':(v[c]>0).mean(),c+'_zero':(v[c]==0).mean()})
                rows.append(r)
                if scope=='AD' and metric=='parallel':
                    signrows.append(dict(block=L,n=len(v),A_negative_D_positive=((v.A<0)&(v.D>0)).mean(),
                                      A_positive_D_negative=((v.A>0)&(v.D<0)).mean(),both_negative=((v.A<0)&(v.D<0)).mean(),both_positive=((v.A>0)&(v.D>0)).mean()))
    summary=pd.DataFrame(rows)[old.columns]
    pd.testing.assert_frame_equal(summary,old,check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-10)
    checks['summary_rows_verified']=len(old)
    fits=fits.merge(point[['parallel','speed','ice','grid_lat','grid_lon_e','wind_time_offset_h']].reset_index().assign(window='full'),on=['config','window'],how='left',validate='one_to_one')
    fits.to_csv(out/'P3-ID_E7_pacific_point_fits.csv',index=False)
    summary.to_csv(out/'P3-ID_E7_pacific_paired_summary.csv',index=False)
    pd.DataFrame(signrows).to_csv(out/'P3-ID_E7_pacific_sign_patterns.csv',index=False)
    g=g.assign(total=g.D_at_D-g.A_at_A)
    g.groupby('block').agg(n=('replicate','size'),spatial_mean=('spatial','mean'),temporal_mean=('temporal','mean'),total_mean=('total','mean')).to_csv(out/'P3-ID_E7_pacific_geometry_summary.csv')
    hashes={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in INPUTS}
    (out/'P3-ID_E7_pacific_checks.json').write_text(json.dumps(dict(checks=checks,sha256=hashes),indent=2))
    print(json.dumps(checks,indent=2));print(fits.to_string(index=False))
if __name__=='__main__':main()
