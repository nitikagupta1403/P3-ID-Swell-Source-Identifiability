"""Read-only postprocessing of frozen E7 results and stored WW3 spectra.
Usage: python P3-ID_E7_interpolation_diagnostics.py --input-dir PATH --output-dir PATH
Does not import/run the original experiment scripts or regenerate source/propagation data.
Requires numpy and pandas. Output includes matched case-level diagnostics.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

K = 9.81 * 3600 / (4 * np.pi * 1000)  # km Hz / h
FILES = ["E7_2g_factorial_results.csv", "factorial_records.csv",
         "E2B_buoy_observations.npz", "E2B_prescribed_source.npz"]

def matched(path, keys, acceptance, expected, controlled):
    x = pd.read_csv(path)
    if controlled:
        x = x[x["mode"] == "end_to_end"].copy()
    assert not x.duplicated(keys + ["configuration"]).any()
    good = x.pivot(index=keys, columns="configuration", values=acceptance)
    assert set(good.columns) == set("ABCD")
    ids = good.index[good.eq(True).all(axis=1)]
    assert len(ids) == expected
    a = x[x.configuration == "A"].set_index(keys).loc[ids]
    c = x[x.configuration == "C"].set_index(keys).loc[ids]
    ref = "reference_distance_km" if controlled else "distance_ref_km"
    assert np.array_equal(a[ref], c[ref])
    if controlled:
        for k in ["window_start_h", "window_stop_h", "n_samples"]:
            assert np.array_equal(a[k], c[k])
        assert (a.n_samples == 19).all()
        assert (a.window_stop_h - a.window_start_h == 18).all()
    else:
        assert (a.index == c.index).all()
    y = pd.DataFrame(index=ids)
    y["experiment"] = "controlled" if controlled else "wave_model"
    y["population"] = ids.get_level_values("arm" if controlled else "case")
    y["reference_km"] = a[ref]
    y["distance_native_km"] = a.distance_hat_km
    y["distance_interpolated_km"] = c.distance_hat_km
    for s, d in [("native", a), ("interpolated", c)]:
        y[f"r2_{s}"] = d.r2
        y[f"slope_t_on_f_{s}_h_per_hz"] = d.distance_hat_km / K
        y[f"signed_error_{s}_pct"] = 100 * (d.distance_hat_km / d[ref] - 1)
    y["distance_ratio_C_A"] = c.distance_hat_km / a.distance_hat_km
    rr = c.r2 / a.r2
    y["r2_change"] = c.r2 - a.r2
    y["freq_sd_ratio_C_A"] = np.sqrt(rr) / y.distance_ratio_C_A
    y["time_freq_cov_ratio_C_A"] = rr / y.distance_ratio_C_A
    y["abs_error_change_pp"] = y.signed_error_interpolated_pct.abs() - y.signed_error_native_pct.abs()
    y["signed_error_change_pp"] = y.signed_error_interpolated_pct - y.signed_error_native_pct
    y["worsened"] = y.abs_error_change_pp > 0
    # Exact midpoint criterion valid for strictly increasing predicted distances.
    assert (y.distance_ratio_C_A > 1).all()
    assert (y.r2_change > 0).all()
    assert np.array_equal(y.worsened, (a.distance_hat_km + c.distance_hat_km > 2*a[ref]))
    if controlled:
        y["window_start_h"] = a.window_start_h
        y["window_stop_h"] = a.window_stop_h
        y["distinct_native_bins"] = a.distinct_native_frequencies
        y["native_negative_increments"] = a.native_negative_increments
        y["native_span_hz"] = a.native_frequency_span_hz
        y["interpolated_span_hz"] = c.frequency_span_hz
        y["fp0_zero_neighbor_count"] = a.window_fp0_zero_neighbor
        y["fp0_safeguard_count"] = a.window_fp0_safeguarded
        # Native time-on-frequency slopes use the R² correction to f-on-t.
        assert np.allclose(K*a.r2/a.native_slope_hz_per_h, a.distance_hat_km,
                           rtol=1e-10, atol=1e-8)
    return y

def wave_peak_diagnostics(root, y, grid, widths):
    with np.load(root/FILES[2], allow_pickle=False) as z:
        t = z["observation_time_hours"]
        f = z["frequency"]
        mass = {arm:z["S_"+arm].sum(axis=1) for arm in ["control","joint"]}
    assert np.allclose(f, grid, rtol=1e-7, atol=1e-9)
    assert np.allclose(f[1:]/f[:-1], 1.1, rtol=1e-5)
    assert np.all(np.diff(t)==1)
    checks = []
    for arm, m in mass.items():
        E = m / widths[:,None]
        peak = len(f)-1-np.argmax(E[::-1],axis=0)
        fp = np.full(len(t), np.nan)
        good = np.flatnonzero((peak<len(f)-1) & (E.max(axis=0)>0) & np.all(np.isfinite(E),axis=0))
        p = peak[good]; e = E[p,good]
        el = np.where(p==0,-e,E[np.maximum(p-1,0),good]-e)
        eh = E[p+1,good]-e
        xl=1/1.1-1; xh=1.1-1
        den=xl*eh-xh*el
        fp[good]=f[p]*(1+.5*(xl**2*eh-xh**2*el)/np.copysign(np.maximum(abs(den),1e-15),den))
        for (case,start), row in y.iterrows():
            if case!=arm: continue
            idx=np.flatnonzero((t>=start)&(t<=start+18))
            assert len(idx)==19
            n=f[peak[idx]]; v=fp[idx]; x=t[idx]-t[idx].mean()
            assert np.isfinite(v).all()
            low=n==n.min(); df=v-n
            for arr, label in [(n,"native"),(v,"interpolated")]:
                ac=arr-arr.mean()
                d=K*np.dot(x,ac)/np.dot(ac,ac)
                r2=np.corrcoef(x,arr)[0,1]**2
                checks.append((abs(d-row[f"distance_{label}_km"]),abs(r2-row[f"r2_{label}"])))
            assert np.isclose(np.std(v)/np.std(n),row.freq_sd_ratio_C_A,rtol=1e-10)
            assert np.isclose(np.dot(x,v)/np.dot(x,n),row.time_freq_cov_ratio_C_A,rtol=1e-10)
            rec={"native_min_hz":n.min(),"native_max_hz":n.max(),
                 "distinct_native_bins":len(np.unique(n)),
                 "native_global_lowest_count":int((peak[idx]==0).sum()),
                 "native_window_lowest_count":int(low.sum()),
                 "mean_shift_window_lowest_hz":df[low].mean(),
                 "mean_shift_other_hz":df[~low].mean(),
                 "delta_centered_time_frequency_crossproduct_hz_h":np.dot(x,df),
                 "delta_crossproduct_window_lowest_hz_h":np.dot(x[low],df[low]),
                 "native_span_hz":np.ptp(n),"interpolated_span_hz":np.ptp(v)}
            for name,val in rec.items(): y.loc[(case,start),name]=val
    md,mr=np.max(checks,axis=0)
    assert md<1e-6 and mr<1e-10
    return dict(max_distance_mismatch_km=float(md),max_r2_mismatch=float(mr))

def controlled_grid_diagnostics(y, f):
    # Distinct exact archived span values locate the min/max *native* grid bins.
    # No inference of the number of hourly samples at the lowest occupied bin.
    diffs=f[None,:]-f[:,None]
    for span in y.native_span_hz.unique():
        lo,hi=np.where(np.isclose(diffs,span,rtol=1e-7,atol=1e-9))
        assert len(lo)==1, (span,lo,hi)
        mask=y.native_span_hz==span
        y.loc[mask,"native_min_hz"]=f[lo[0]]
        y.loc[mask,"native_max_hz"]=f[hi[0]]
        # If min > global lowest, global-lowest native sample count is exactly zero.
        if lo[0]>0: y.loc[mask,"native_global_lowest_count"]=0
    assert (y.native_min_hz>f[0]).all()
    assert (y.native_global_lowest_count==0).all()

def summary(y):
    out=[]
    for arm,p in [("all",y),*list(y.groupby("population"))]:
        out.append(dict(experiment=y.experiment.iloc[0],population=arm,n=len(p),
                        native_under=int((p.signed_error_native_pct<0).sum()),
                        interpolated_under=int((p.signed_error_interpolated_pct<0).sum()),
                        worsened=int(p.worsened.sum()),
                        median_native_signed_pct=float(p.signed_error_native_pct.median()),
                        median_interpolated_signed_pct=float(p.signed_error_interpolated_pct.median()),
                        median_native_abs_pct=float(p.signed_error_native_pct.abs().median()),
                        median_interpolated_abs_pct=float(p.signed_error_interpolated_pct.abs().median()),
                        median_change_abs_pp=float(p.abs_error_change_pp.median()),
                        median_r2_native=float(p.r2_native.median()),
                        median_r2_interpolated=float(p.r2_interpolated.median()),
                        median_r2_change=float(p.r2_change.median()),
                        slope_ratio_median=float(p.distance_ratio_C_A.median()),
                        freq_sd_ratio_median=float(p.freq_sd_ratio_C_A.median()),
                        freq_sd_decreased=int((p.freq_sd_ratio_C_A<1).sum()),
                        cov_ratio_median=float(p.time_freq_cov_ratio_C_A.median())))
    return out

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--input-dir",required=True,type=Path)
    cli.add_argument("--output-dir",required=True,type=Path)
    args=cli.parse_args(); root=args.input_dir; out=args.output_dir
    out.mkdir(parents=True,exist_ok=True)
    with np.load(root/FILES[3],allow_pickle=False) as z:
        grid=z["frequency"].astype(float);widths=z["frequency_width"]
    wave=matched(root/FILES[0],["case","start_h"],"pass_proxy",159,False)
    ctrl=matched(root/FILES[1],["source_id","arm","receiver_id"],"accepted_for_occupancy",105,True)
    checks=wave_peak_diagnostics(root,wave,grid,widths)
    controlled_grid_diagnostics(ctrl,grid)
    assert wave.worsened.sum()==0 and ctrl.worsened.sum()==87
    detail=pd.concat([wave.reset_index(),ctrl.reset_index()],ignore_index=True)
    detail.to_csv(out/"P3-ID_E7_interpolation_matched_records.csv",index=False)
    pd.DataFrame(summary(wave)+summary(ctrl)).to_csv(out/"P3-ID_E7_interpolation_summary.csv",index=False)
    with (out/"P3-ID_E7_interpolation_input_checks.json").open("w") as h:
        json.dump(dict(checks=checks,sha256={name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in FILES}),h,indent=2)
    print(pd.DataFrame(summary(wave)+summary(ctrl)).to_string(index=False))
    print(checks)

if __name__=="__main__":
    main()
