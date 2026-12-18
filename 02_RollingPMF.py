#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ordered rolling-PMF workflow: nine-parameter sensitivity -> selection -> final export.
Requires selected_base.npz produced by 01_BasePMF.py. ESAT 2025.0.1 Python LS-NMF.
EPA Qexp per window = n_w*m - p*(n_w+m).
Run: python3 02_RollingPMF.py --base base_results/selected_base.npz --output rolling_results
"""
from __future__ import annotations
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1");os.environ.setdefault("OMP_NUM_THREADS","1");os.environ.setdefault("MKL_NUM_THREADS","1")
import argparse,json
from dataclasses import dataclass,asdict
from datetime import timedelta
from importlib.metadata import version
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from scipy.optimize import linear_sum_assignment
from esat.model.sa import SA
from esat.metrics import q_loss,qr_loss
from openpyxl import load_workbook
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter
EXPECTED_ESAT="2025.0.1"
def qexp_epa(n,m,p):
    q=n*m-p*(n+m)
    if q<=0:raise ValueError(f"Nonpositive Qexp: {n=}, {m=}, {p=}")
    return int(q)
def cosine(A,B):return A@B.T/np.outer(np.linalg.norm(A,axis=1)+1e-15,np.linalg.norm(B,axis=1)+1e-15)
def align(H,Href):
    S=cosine(H,Href);r,c=linear_sum_assignment(-S);order=r[np.argsort(c)];return order,S[order,np.arange(Href.shape[0])]
@dataclass
class Config:
    windows:tuple=(30,45,60);steps:tuple=(10,15,20);min_samples:int=20;seeds:int=12
    max_iter:int=50000;converge_delta:float=.001;converge_n:int=200;mapping_cosine:float=.60
class RollingPMFPipeline:
    def __init__(self,base_path,output_dir,config=None,resume=True):
        if version("esat")!=EXPECTED_ESAT:raise RuntimeError(f"Require esat=={EXPECTED_ESAT}")
        self.out=Path(output_dir);self.out.mkdir(parents=True,exist_ok=True);self.cache=self.out/"cache";self.cache.mkdir(exist_ok=True)
        self.tables=self.out/"tables";self.tables.mkdir(exist_ok=True);self.figures=self.out/"figures";self.figures.mkdir(exist_ok=True)
        self.cfg=config or Config();self.resume=resume
        z=np.load(base_path,allow_pickle=False);self.X=z["X"];self.U=z["U"];self.Wbase=z["W"];self.Hbase=z["H"]
        self.dates=pd.Series(pd.to_datetime(z["dates"]));self.species=z["species"].astype(str).tolist()
        self.factor_names=z["factor_names"].astype(str).tolist() if "factor_names" in z else [f"Factor_{i+1}" for i in range(len(self.Hbase))]
        self.n,self.m=self.X.shape;self.p=self.Hbase.shape[0];self.base_mass=self.Wbase*self.Hbase.sum(axis=1)[None,:]
        assert self.X.shape==self.U.shape and np.isfinite(self.X).all() and (self.U>0).all()
    def starts(self,win,step):
        start,end=self.dates.min(),self.dates.max();ans=[];t=start
        while t+timedelta(days=win)<=end+timedelta(days=1):ans.append(t);t+=timedelta(days=step)
        terminal=end+timedelta(days=1)-timedelta(days=win)
        if ans and ans[-1]<terminal:ans.append(terminal)
        return ans
    def run_combination(self,win,step):
        tag=f"w{win}_s{step}";dest=self.cache/tag;dest.mkdir(exist_ok=True);done=dest/"summary.json"
        if self.resume and done.exists():return json.loads(done.read_text(encoding="utf-8"))
        windows=[];wrows=[];srows=[];profiles=[]
        for wi,t in enumerate(self.starts(win,step)):
            mask=((self.dates>=t)&(self.dates<t+timedelta(days=win))).to_numpy();nw=int(mask.sum())
            if nw<self.cfg.min_samples:
                wrows.append({"window_index":wi,"start":t,"end":t+timedelta(days=win),"n_samples":nw,"retained":False});continue
            Xw,Uw=self.X[mask],self.U[mask];models=[]
            for seed in range(self.cfg.seeds):
                model=SA(V=Xw,U=Uw,factors=self.p,method="ls-nmf",seed=seed,verbose=False);model.optimized=False
                model.initialize(H=self.Hbase,W=None);model.train(max_iter=self.cfg.max_iter,converge_delta=self.cfg.converge_delta,
                    converge_n=self.cfg.converge_n,model_i=seed+1);models.append(model)
            best=min(models,key=lambda x:x.Qtrue);order,bsim=align(best.H,self.Hbase);Hm=best.H[order];Wm=best.W[:,order]
            for seed,model in enumerate(models):
                so,ss=align(model.H,Hm);qt=float(q_loss(Xw,Uw,model.W,model.H));qe=qexp_epa(nw,self.m,self.p)
                srows.append({"window_index":wi,"window_start":t,"seed":seed,"selected":seed==best.seed,"Q_true":qt,
                    "Q_robust_ESAT":float(model.Qrobust),"Qexp_EPA":qe,"Q_over_Qexp_EPA":qt/qe,"Q_per_data":qt/(nw*self.m),
                    "converged":bool(model.converged),"optimized":bool(model.optimized),"minimum_cosine_to_selected":float(ss.min()),
                    "mean_cosine_to_selected":float(ss.mean())})
            mass=Wm*Hm.sum(axis=1)[None,:];windows.append({"mask":mask,"mass":mass});profiles.append(Hm)
            qt=float(q_loss(Xw,Uw,Wm,Hm));qe=qexp_epa(nw,self.m,self.p);wpct=mass.sum(axis=0)/mass.sum()*100
            wrows.append({"window_index":wi,"start":t,"end":t+timedelta(days=win),"n_samples":nw,"retained":True,"best_seed":int(best.seed),
                "Q_true":qt,"Q_robust_ESAT":float(qr_loss(Xw,Uw,Wm,Hm)[0]),"Qexp_EPA":qe,"Q_over_Qexp_EPA":qt/qe,"Q_per_data":qt/(nw*self.m),
                "min_profile_cosine":float(bsim.min()),"mean_profile_cosine":float(bsim.mean()),"base_profile_valid":bool(bsim.min()>=self.cfg.mapping_cosine),
                **{f"window_pct_{name}":wpct[j] for j,name in enumerate(self.factor_names)}})
            print(f"{tag} window={wi} n={nw} EPA Q/Qexp={qt/qe:.3f} mincos={bsim.min():.3f}",flush=True)
        if not windows:raise RuntimeError(f"No retained windows for {tag}")
        acc=np.zeros((self.n,self.p));count=np.zeros(self.n,dtype=int)
        for item in windows:
            idx=np.where(item["mask"])[0];acc[idx]+=item["mass"];count[idx]+=1
        roll=np.full((self.n,self.p),np.nan);covered=count>0;roll[covered]=acc[covered]/count[covered,None]
        daily=pd.DataFrame({"date":self.dates,"rolling_window_coverage":count})
        for j,name in enumerate(self.factor_names):daily[f"base_mass_{name}"]=self.base_mass[:,j];daily[f"rolling_mass_{name}"]=roll[:,j]
        daily["base_total_mass"]=self.base_mass.sum(axis=1);daily["rolling_total_mass"]=roll.sum(axis=1)
        monthly=self.monthly(daily);wdf=pd.DataFrame(wrows);sdf=pd.DataFrame(srows);valid=wdf[wdf.retained].copy()
        annual=np.nansum(roll,axis=0);annual=annual/annual.sum()*100 if covered.all() else np.full(self.p,np.nan)
        seedmin=sdf.groupby("window_index").minimum_cosine_to_selected.min()
        dust=self.factor_names.index("Dust") if "Dust" in self.factor_names else min(2,self.p-1);coal=self.factor_names.index("Coal") if "Coal" in self.factor_names else 0
        extreme=int(((monthly[f"rollingpct_{self.factor_names[dust]}"]<40)&(monthly[f"rollingpct_{self.factor_names[coal]}"]>40)).sum())
        summary={"window_days":win,"step_days":step,"retained_windows":len(windows),"n_models":len(sdf),
            "all_models_converged":bool(sdf.converged.all()),"all_models_python":bool((~sdf.optimized).all()),
            "covered_samples":int(covered.sum()),"sample_coverage_percent":float(covered.mean()*100),"eligible":bool(covered.all() and np.isfinite(roll).all() and (roll>=0).all()),
            "median_Q_over_Qexp_EPA":float(valid.Q_over_Qexp_EPA.median()),"P90_Q_over_Qexp_EPA":float(valid.Q_over_Qexp_EPA.quantile(.9)),
            "median_Q_per_data":float(valid.Q_per_data.median()),"base_profile_valid_window_percent":float(valid.base_profile_valid.mean()*100),
            "median_window_minimum_base_cosine":float(valid.min_profile_cosine.median()),"median_window_minimum_seed_cosine":float(seedmin.median()),
            "seed_stable_window_percent":float((seedmin>=.6).mean()*100),"extreme_month_Dust_lt40_Coal_gt40":extreme,
            **{f"annual_pct_{name}":float(annual[j]) for j,name in enumerate(self.factor_names)}}
        wdf.to_csv(dest/"windows.csv",index=False);sdf.to_csv(dest/"seeds.csv",index=False);daily.to_csv(dest/"daily.csv",index=False);monthly.to_csv(dest/"monthly.csv",index=False)
        np.savez_compressed(dest/"rolling.npz",dates=self.dates.to_numpy(dtype="datetime64[ns]"),roll_mass=roll,base_mass=self.base_mass,
            coverage=count,window_profiles=np.asarray(profiles),window_min_cosine=valid.min_profile_cosine.to_numpy())
        done.write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8");return summary
    def monthly(self,daily):
        d=daily.copy();d["month"]=d.date.dt.to_period("M").astype(str)
        agg={"date":("date","size"),"rolling_total_mass":("rolling_total_mass","count")}  # monthly masses are within-month sums; percentage shares are identical to mean-based shares
        for prefix in ["base","rolling"]:
            for name in self.factor_names:agg[f"{prefix}_mass_{name}"]=(f"{prefix}_mass_{name}","sum")
        mo=d.groupby("month",as_index=False).agg(**agg).rename(columns={"date":"n_samples","rolling_total_mass":"covered_samples"})
        for prefix in ["base","rolling"]:
            cols=[f"{prefix}_mass_{n}" for n in self.factor_names];total=mo[cols].sum(axis=1,min_count=1)
            for name in self.factor_names:mo[f"{prefix}pct_{name}"]=mo[f"{prefix}_mass_{name}"]/total*100
        return mo
    def run(self):
        summaries=[self.run_combination(w,s) for w in self.cfg.windows for s in self.cfg.steps]
        summary=pd.DataFrame(summaries);eligible=summary[summary.eligible].copy()
        if eligible.empty:raise RuntimeError("No combination gives complete coverage")
        ranked=eligible.sort_values(["base_profile_valid_window_percent","median_window_minimum_seed_cosine",
            "median_window_minimum_base_cosine","extreme_month_Dust_lt40_Coal_gt40"],ascending=[False,False,False,True])
        best=ranked.iloc[0];self.best=(int(best.window_days),int(best.step_days));summary["selected_optimal"]=(summary.window_days==self.best[0])&(summary.step_days==self.best[1])
        self.summary=summary;self.export();return {"selected_window_days":self.best[0],"selected_step_days":self.best[1]}
    def export(self):
        monthly=[];windows=[];seed_diagnostics=[]
        for w,s in zip(self.summary.window_days,self.summary.step_days):
            d=self.cache/f"w{int(w)}_s{int(s)}";mo=pd.read_csv(d/"monthly.csv");mo.insert(0,"window_days",w);mo.insert(1,"step_days",s);monthly.append(mo)
            wd=pd.read_csv(d/"windows.csv");wd.insert(0,"window_days",w);wd.insert(1,"step_days",s);windows.append(wd)
            sd=pd.read_csv(d/"seeds.csv");g=sd.groupby("window_index").agg(minimum_seed_cosine=("minimum_cosine_to_selected","min"),median_seed_cosine=("minimum_cosine_to_selected","median"),all_converged=("converged","all")).reset_index();g.insert(0,"window_days",w);g.insert(1,"step_days",s);seed_diagnostics.append(g)
        bestdir=self.cache/f"w{self.best[0]}_s{self.best[1]}";bestmo=pd.read_csv(bestdir/"monthly.csv");bestdaily=pd.read_csv(bestdir/"daily.csv")
        settings=pd.DataFrame([{"parameter":k,"value":json.dumps(v) if isinstance(v,(tuple,list,dict)) else v} for k,v in
            {**asdict(self.cfg),"esat_version":EXPECTED_ESAT,"selected_window":self.best[0],"selected_step":self.best[1],"Qexp":"n_w*m-p*(n_w+m)"}.items()])
        path=self.tables/"RollingPMF_complete_results.xlsx"
        with pd.ExcelWriter(path,engine="openpyxl") as writer:
            settings.to_excel(writer,sheet_name="Run_settings",index=False);self.summary.to_excel(writer,sheet_name="Nine_combinations",index=False)
            pd.concat(monthly).to_excel(writer,sheet_name="Monthly_all",index=False);pd.concat(windows).to_excel(writer,sheet_name="Windows_all",index=False)
            pd.concat(seed_diagnostics).to_excel(writer,sheet_name="Seed_stability",index=False);bestmo.to_excel(writer,sheet_name="Optimal_monthly",index=False)
            bestdaily.to_excel(writer,sheet_name="Optimal_daily",index=False);pd.read_csv(bestdir/"seeds.csv").to_excel(writer,sheet_name="Optimal_seed_runs",index=False)
        wb=load_workbook(path)
        for ws in wb.worksheets:
            ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
            for c in ws[1]:c.font=Font(bold=True,color="FFFFFF");c.fill=PatternFill("solid",fgColor="1F4E78");c.alignment=Alignment(horizontal="center")
            for col in range(1,ws.max_column+1):
                vals=[str(ws.cell(r,col).value or "") for r in range(1,min(ws.max_row,100)+1)];ws.column_dimensions[get_column_letter(col)].width=min(max(max(map(len,vals))+2,11),36)
        wb.save(path);self.plot(bestmo);self.check(path)
    def plot(self,bestmo):
        mat=self.summary.pivot(index="window_days",columns="step_days",values="base_profile_valid_window_percent")
        fig,ax=plt.subplots(1,2,figsize=(12,4.5),constrained_layout=True);im=ax[0].imshow(mat,aspect="auto",cmap="viridis")
        ax[0].set_xticks(range(len(mat.columns)),mat.columns);ax[0].set_yticks(range(len(mat.index)),mat.index);ax[0].set(xlabel="Step (days)",ylabel="Window (days)",title="Valid-profile windows (%)");fig.colorbar(im,ax=ax[0])
        x=np.arange(len(bestmo));ax[1].plot(x,bestmo[f"rollingpct_{self.factor_names[0]}"],"o-",label=self.factor_names[0])
        ax[1].set_xticks(x,bestmo.month,rotation=45);ax[1].set_ylabel("Contribution (%)");ax[1].set_title(f"Selected {self.best[0]}/{self.best[1]} days");ax[1].legend()
        fig.savefig(self.figures/"Rolling_sensitivity.png",dpi=400);fig.savefig(self.figures/"Rolling_sensitivity.pdf");plt.close(fig)
    def check(self,path):
        z=np.load(self.cache/f"w{self.best[0]}_s{self.best[1]}"/"rolling.npz")
        checks={"all_configured_combinations":len(self.summary)==len(self.cfg.windows)*len(self.cfg.steps),"all_models_converged":bool(self.summary.all_models_converged.all()),
            "all_python":bool(self.summary.all_models_python.all()),"optimal_complete_coverage":bool(np.all(z["coverage"]>0)),
            "optimal_mass_valid":bool(np.isfinite(z["roll_mass"]).all() and (z["roll_mass"]>=0).all()),"workbook_created":path.stat().st_size>0}
        report={"all_checks_passed":all(checks.values()),"checks":checks,"selected":self.best,"Qexp_definition":"n_w*m-p*(n_w+m)"}
        (self.out/"quality_report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8");assert report["all_checks_passed"]
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--base",required=True);ap.add_argument("--output",required=True);ap.add_argument("--no-resume",action="store_true");a=ap.parse_args()
    result=RollingPMFPipeline(a.base,a.output,resume=not a.no_resume).run();print(json.dumps(result,ensure_ascii=False,indent=2))
