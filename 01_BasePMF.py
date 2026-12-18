#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Complete, ordered base-PMF workflow using ESAT 2025.0.1.

Order: input audit -> k=2..7 screening -> candidate DISP/BS -> final-k selection
-> final profiles/mass -> optional rotation and paired post-rotation BS -> export.
Note: the factor-number screen covers k = 2..7; the manuscript should state the
same range (currently written as 3 to 6 there).

EPA Qexp = n*m - p*(n+m). Q_true/(n*m) is separately named Q_per_data.
Run: python3 01_BasePMF.py --input input_data/pmf_input.npz --output base_results
"""
from __future__ import annotations
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import argparse, json, pickle, time
from dataclasses import dataclass, asdict
from importlib.metadata import version
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import linear_sum_assignment
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from esat.model.sa import SA
from esat.metrics import q_loss, qr_loss
import esat.error.displacement as disp_module
import esat.error.bootstrap as bs_module
from esat.error.displacement import Displacement
from esat.error.bootstrap import Bootstrap

EXPECTED_ESAT = "2025.0.1"
class PythonSA(SA):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs); self.optimized = False
# ESAT's error classes instantiate SA internally; force the validated Python path.
disp_module.SA = PythonSA; bs_module.SA = PythonSA

def qexp_epa(n: int, m: int, p: int) -> int:
    value = n*m-p*(n+m)
    if value <= 0: raise ValueError(f"Nonpositive EPA Qexp: n={n}, m={m}, p={p}")
    return int(value)

def q_metrics(X, U, W, H):
    n, m = X.shape; p = H.shape[0]; qt = float(q_loss(X, U, W, H)); qe = qexp_epa(n,m,p)
    return {"Q_true":qt, "Q_robust_ESAT":float(qr_loss(X,U,W,H)[0]),
            "Qexp_EPA":qe, "Q_over_Qexp_EPA":qt/qe, "Q_per_data":qt/(n*m)}

def cosine_matrix(A, B):
    return A@B.T/np.outer(np.linalg.norm(A,axis=1)+1e-15,np.linalg.norm(B,axis=1)+1e-15)

def align(H, Href):
    S=cosine_matrix(H,Href); r,c=linear_sum_assignment(-S); order=r[np.argsort(c)]
    return order,S[order,np.arange(Href.shape[0])]

def normalize(W,H):
    scale=np.asarray(W).mean(axis=0)
    if np.any(scale<=0): raise ValueError("Nonpositive W scale")
    return W/scale[None,:],H*scale[:,None]

def mass_contribution(W,H): return W*H.sum(axis=1)[None,:]

@dataclass
class Config:
    factor_numbers: tuple=(2,3,4,5,6,7); seeds: int=60
    max_iter: int=30000; retry_max_iter: int=50000
    converge_delta: float=.001; converge_n: int=200
    max_qexp_ratio_for_shortlist: float=2.5; min_worst_seed_cosine: float=.40
    bootstrap_n: int=100; bootstrap_seed: int=20261116; block_size: int=10
    mapping_cosine: float=.60; cores: int=2
    disp_dqmax: tuple=(4,8,16,32); disp_max_search: int=50; disp_threshold: float=.1
    rotation_strength: float=.01; run_rotation_bs: bool=True

class BasePMFPipeline:
    def __init__(self,input_path,output_dir,reference_path=None,config=None,resume=True):
        if version("esat")!=EXPECTED_ESAT:
            raise RuntimeError(f"Require esat=={EXPECTED_ESAT}; found {version('esat')}")
        self.input_path=Path(input_path);self.out=Path(output_dir);self.out.mkdir(parents=True,exist_ok=True)
        self.cache=self.out/"cache";self.cache.mkdir(exist_ok=True)
        self.tables=self.out/"tables";self.tables.mkdir(exist_ok=True)
        self.figures=self.out/"figures";self.figures.mkdir(exist_ok=True)
        self.reference_path=Path(reference_path) if reference_path else None
        self.cfg=config or Config();self.resume=resume
        z=np.load(self.input_path,allow_pickle=False)
        self.X=np.asarray(z["X"],float);self.U=np.asarray(z["U"],float)
        self.dates=pd.to_datetime(z["dates"]);self.species=z["species"].astype(str).tolist()
        self.n,self.m=self.X.shape;self.records=[];self.solutions={};self.diagnostics={}
        self._audit_input()
    def _audit_input(self):
        assert self.X.shape==self.U.shape and self.n>0 and self.m>0
        assert np.isfinite(self.X).all() and np.isfinite(self.U).all()
        assert (self.X>=0).all() and (self.U>0).all() and len(self.dates)==self.n
        assert len(self.species)==self.m and max(self.cfg.factor_numbers)<self.m
    def fit_seed(self,p,seed):
        for attempt,limit in enumerate((self.cfg.max_iter,self.cfg.retry_max_iter),1):
            model=PythonSA(V=self.X,U=self.U,factors=p,method="ls-nmf",seed=seed,verbose=False)
            model.initialize();q0=float(q_loss(self.X,self.U,model.W,model.H))
            model.train(max_iter=limit,converge_delta=self.cfg.converge_delta,
                        converge_n=self.cfg.converge_n,model_i=seed+1)
            if model.converged: break
        qm=q_metrics(self.X,self.U,model.W,model.H)
        rec={"k":p,"seed":seed,"Q_initial":q0,**qm,"converged":bool(model.converged),
             "converge_steps":int(model.converge_steps),"optimized":bool(model.optimized),"attempts":attempt}
        return rec,np.asarray(model.W,float),np.asarray(model.H,float)
    def screen_factor_numbers(self):
        rows=[]
        for p in self.cfg.factor_numbers:
            path=self.cache/f"k{p}_runs.npz";rp=self.cache/f"k{p}_records.csv"
            if self.resume and path.exists() and rp.exists():
                z=np.load(path);Ws,Hs=z["Ws"],z["Hs"];rec=pd.read_csv(rp)
            else:
                results=[self.fit_seed(p,s) for s in range(self.cfg.seeds)]
                rec=pd.DataFrame([x[0] for x in results]);Ws=np.stack([x[1] for x in results]);Hs=np.stack([x[2] for x in results])
                np.savez_compressed(path,Ws=Ws,Hs=Hs);rec.to_csv(rp,index=False)
            if len(rec)!=self.cfg.seeds: raise RuntimeError(f"Incomplete k={p} seed runs")
            best_i=int(rec.Q_true.idxmin());W,H=normalize(Ws[best_i],Hs[best_i]);mins=[];means=[];aligned=[]
            for i in range(len(rec)):
                order,sim=align(Hs[i],H);mins.append(float(sim.min()));means.append(float(sim.mean()));aligned.append(Hs[i,order])
            zres=(self.X-W@H)/self.U;qm=q_metrics(self.X,self.U,W,H)
            mass=mass_contribution(W,H).sum(axis=0);pct=mass/mass.sum()*100
            row={"k":p,"best_seed":int(rec.loc[best_i,"seed"]),**qm,"n_converged":int(rec.converged.sum()),
                 "seed_profile_cosine_min_overall":min(mins),"seed_profile_cosine_mean_median":float(np.median(means)),
                 "scaled_residual_abs_gt3_percent":float((np.abs(zres)>3).mean()*100),
                 "scaled_residual_abs_gt4_percent":float((np.abs(zres)>4).mean()*100),
                 **{f"factor_{j+1}_mass_percent":pct[j] for j in range(p)}}
            rows.append(row);self.records.append(rec);self.solutions[p]={"W":W,"H":H,"records":rec,
                "seed_cos_min":np.array(mins),"seed_cos_mean":np.array(means),"aligned_profiles":np.stack(aligned)}
            np.savez_compressed(self.cache/f"k{p}_best.npz",W=W,H=self.solutions[p]["H"],X=self.X,U=self.U,
                dates=self.dates.to_numpy(dtype="datetime64[ns]"),species=np.array(self.species),
                aligned_profiles=np.stack(aligned),seed_cos_min=mins,seed_cos_mean=means)
            print(f"k={p}: Q={row['Q_true']:.3f}, EPA Q/Qexp={row['Q_over_Qexp_EPA']:.4f}",flush=True)
        summary=pd.DataFrame(rows).sort_values("k").reset_index(drop=True)
        summary["Q_true_decrease_percent_from_previous_k"]=(summary.Q_true.shift(1)-summary.Q_true)/summary.Q_true.shift(1)*100
        self.factor_summary=summary
        eligible=summary[(summary.n_converged==self.cfg.seeds)&
            (summary.Q_over_Qexp_EPA<=self.cfg.max_qexp_ratio_for_shortlist)&
            (summary.seed_profile_cosine_min_overall>=self.cfg.min_worst_seed_cosine)]
        self.candidates=eligible.k.astype(int).tolist()
        if not self.candidates: raise RuntimeError("No factor-number candidate passed the declared shortlist rule")
        print("Candidates for DISP/BS:",self.candidates,flush=True)
    @staticmethod
    def make_model(X,U,W,H,seed):
        model=PythonSA(V=X,U=U,factors=H.shape[0],method="ls-nmf",seed=seed,verbose=False)
        model.initialize(H=H,W=W);model.Qtrue=float(q_loss(X,U,W,H));model.Qrobust=float(qr_loss(X,U,W,H)[0])
        model.WH=W@H;model.converged=True
        model.metadata.update(max_iterations=30000,converge_delta=.001,converge_n=200)
        return model
    def run_error_analysis(self,p):
        path=self.cache/f"k{p}_error.pkl"
        if self.resume and path.exists():
            with path.open("rb") as f:return pickle.load(f)
        sol=self.solutions[p];seed=int(sol["records"].loc[sol["records"].Q_true.idxmin(),"seed"])
        model=self.make_model(self.X,self.U,sol["W"],sol["H"],seed)
        disp=Displacement(sa=model,feature_labels=self.species,model_selected=seed+1,
            max_search=self.cfg.disp_max_search,threshold_dQ=self.cfg.disp_threshold,
            features=None,cores=self.cfg.cores,parallel=True);disp.run()
        bs=Bootstrap(sa=model,feature_labels=self.species,model_selected=seed+1,
            bootstrap_n=self.cfg.bootstrap_n,block_size=self.cfg.block_size,threshold=.6,
            parallel=True,cpus=self.cfg.cores,seed=self.cfg.bootstrap_seed)
        bs.run(keep_H=True,reuse_seed=True,block=True,overlapping=False)
        result={"disp":disp,"bs":bs}
        with path.open("wb") as f:pickle.dump(result,f,pickle.HIGHEST_PROTOCOL)
        return result
    def export_bs(self,bs,Href):
        p=Href.shape[0];massrows=[];audit=[];qrows=[];mapped={j:0 for j in range(p)};cosvals={j:[] for j in range(p)}
        for b,res in sorted(bs.bs_results.items()):
            model=res["model"];W,H=np.asarray(model.W,float),np.asarray(model.H,float);S=cosine_matrix(H,Href)
            rr,cc=linear_sum_assignment(-S);cols=dict(zip(rr,cc));Wa=np.full_like(W,np.nan);Ha=np.full_like(H,np.nan);complete=True
            for i in range(p):
                j=int(cols[i]);cv=float(S[i,j]);ok=cv>=self.cfg.mapping_cosine
                if ok:Wa[:,j]=W[:,i];Ha[j]=H[i];mapped[j]+=1;cosvals[j].append(cv)
                else:complete=False
                native=res["mapping"][i]
                audit.append({"bootstrap":b,"boot_factor":i+1,"reference_factor":j+1,"profile_cosine":cv,
                    "accepted":ok,"native_R2":float(native["r2"]),"native_match_index":int(native["match"])+1})
            if complete:
                mass=mass_contribution(Wa,Ha).sum(axis=0);pct=mass/mass.sum()*100
                massrows.append({"bootstrap":b,**{f"factor_{j+1}_mass_percent":pct[j] for j in range(p)}})
            qm=q_metrics(self.X,self.U,W,H);qrows.append({"bootstrap":b,**qm,"converged":bool(model.converged),"optimized":bool(model.optimized)})
        mapping=pd.DataFrame([{"factor":j+1,"mapping_percent":mapped[j]/len(bs.bs_results)*100,
            "median_accepted_cosine":float(np.median(cosvals[j])) if cosvals[j] else np.nan} for j in range(p)])
        return pd.DataFrame(massrows),pd.DataFrame(audit),pd.DataFrame(qrows),mapping
    def diagnose_candidates(self):
        comparisons=[];self.bs_tables={};self.disp_tables={}
        for p in self.candidates:
            err=self.run_error_analysis(p);disp,bs=err["disp"],err["bs"]
            mass,audit,qrun,mapping=self.export_bs(bs,self.solutions[p]["H"])
            self.bs_tables[p]={"mass":mass,"audit":audit,"q":qrun,"mapping":mapping}
            self.disp_tables[p]=disp.compiled_results.copy()
            comparisons.append({"k":p,"Q_over_Qexp_EPA":float(self.factor_summary.loc[self.factor_summary.k==p,"Q_over_Qexp_EPA"].iloc[0]),
                "DISP_total_swaps":int(disp.swap_table.sum()),"BS_complete_one_to_one_runs":len(mass),
                "BS_converged_runs":int(qrun.converged.sum()),"BS_mapping_audit_rows":len(audit)})
        self.candidate_comparison=pd.DataFrame(comparisons)
        # Primary final-k rule: complete BS identity, then worst-seed stability, then parsimony.
        ranked=[]
        for _,r in self.candidate_comparison.iterrows():
            p=int(r.k);stab=float(self.factor_summary.loc[self.factor_summary.k==p,"seed_profile_cosine_min_overall"].iloc[0])
            ranked.append((p,int(r.BS_complete_one_to_one_runs),stab))
        ranked.sort(key=lambda x:(-x[1],-x[2],x[0]));self.final_k=ranked[0][0]
        print("Final factor number:",self.final_k,flush=True)
    def final_solution(self):
        sol=self.solutions[self.final_k];W,H=sol["W"],sol["H"]
        if self.final_k==4 and self.reference_path:
            ref=pd.read_csv(self.reference_path).set_index("species").loc[self.species]
            Href=ref.to_numpy(float).T;S=cosine_matrix(H,Href);rr,cc=linear_sum_assignment(-S);row_for_ref=dict(zip(cc,rr))
            order=[row_for_ref[j] for j in range(4)];W,H=W[:,order],H[order];self.factor_names=ref.columns.tolist()
            self.reference_cosines=[float(S[order[j],j]) for j in range(4)]
        else:
            self.factor_names=[f"Factor_{j+1}" for j in range(self.final_k)];self.reference_cosines=[np.nan]*self.final_k
        self.W,self.H=W,H;self.mass=mass_contribution(W,H);self.qm=q_metrics(self.X,self.U,W,H)
        np.savez_compressed(self.out/"selected_base.npz",X=self.X,U=self.U,W=W,H=H,dates=self.dates.to_numpy(dtype="datetime64[ns]"),
            species=np.array(self.species),factor_names=np.array(self.factor_names),mass=self.mass,
            best_seed=int(sol["records"].loc[sol["records"].Q_true.idxmin(),"seed"]))
    def approximate_rotation(self,W,H,strength):
        p=H.shape[0];T=np.eye(p)+strength*(np.ones((p,p))-np.eye(p));Wr=W@T;Hr=np.linalg.inv(T)@H
        return normalize(np.maximum(Wr,0),np.maximum(Hr,0))
    def rotation_check(self):
        self.rotation_rows=[];self.rotated_bs=None
        if not self.cfg.run_rotation_bs:return
        Wr,Hr=self.approximate_rotation(self.W,self.H,self.cfg.rotation_strength);qm=q_metrics(self.X,self.U,Wr,Hr)
        self.rotation_rows=[{"rotation_strength":0,**self.qm},{"rotation_strength":self.cfg.rotation_strength,**qm}]
        seed=0;model=self.make_model(self.X,self.U,Wr,Hr,seed)
        bs=Bootstrap(sa=model,feature_labels=self.species,model_selected=seed+1,bootstrap_n=self.cfg.bootstrap_n,
            block_size=self.cfg.block_size,threshold=.6,parallel=True,cpus=self.cfg.cores,seed=self.cfg.bootstrap_seed)
        bs.run(keep_H=True,reuse_seed=True,block=True,overlapping=False);self.rotated_bs=bs
        self.rotated_solution=(Wr,Hr)
    def export(self):
        settings=pd.DataFrame([{"parameter":k,"value":json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict,tuple)) else v}
            for k,v in {**asdict(self.cfg),"esat_version":EXPECTED_ESAT,"final_k":self.final_k,"Qexp_definition":"n*m-p*(n+m)"}.items()])
        annual=self.mass.sum(axis=0);annual=pd.DataFrame({"factor":self.factor_names,"annual_mass_sum":annual,
            "annual_mass_percent":annual/annual.sum()*100})
        daily=pd.DataFrame({"date":self.dates})
        for j,name in enumerate(self.factor_names):daily[f"mass_{name}"]=self.mass[:,j]
        profiles=pd.DataFrame([{"factor":self.factor_names[k],"species":sp,"profile_concentration":self.H[k,j],
            "species_percent":self.W[:,k].mean()*self.H[k,j]/self.X[:,j].mean()*100}
            for k in range(self.final_k) for j,sp in enumerate(self.species)])
        path=self.tables/"BasePMF_complete_results.xlsx"
        with pd.ExcelWriter(path,engine="openpyxl") as w:
            settings.to_excel(w,sheet_name="Run_settings",index=False);self.factor_summary.to_excel(w,sheet_name="Factor_number_screening",index=False)
            pd.concat(self.records,ignore_index=True).to_excel(w,sheet_name="All_seed_runs",index=False)
            self.candidate_comparison.to_excel(w,sheet_name="Candidate_DISP_BS",index=False);annual.to_excel(w,sheet_name="Annual_mass",index=False)
            daily.to_excel(w,sheet_name="Daily_mass",index=False);profiles.to_excel(w,sheet_name="Factor_profiles",index=False)
            for p in self.candidates:
                self.bs_tables[p]["mapping"].to_excel(w,sheet_name=f"BS{p}_mapping",index=False)
                self.bs_tables[p]["mass"].to_excel(w,sheet_name=f"BS{p}_mass",index=False)
                self.bs_tables[p]["q"].to_excel(w,sheet_name=f"BS{p}_Q",index=False)
                self.disp_tables[p].to_excel(w,sheet_name=f"DISP{p}_intervals",index=False)
            if self.rotation_rows:pd.DataFrame(self.rotation_rows).to_excel(w,sheet_name="Rotation_Q",index=False)
        self._format_workbook(path);self._plot();self._quality_check(path)
    @staticmethod
    def _format_workbook(path):
        wb=load_workbook(path)
        for ws in wb.worksheets:
            ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
            for c in ws[1]:c.font=Font(bold=True,color="FFFFFF");c.fill=PatternFill("solid",fgColor="1F4E78");c.alignment=Alignment(horizontal="center")
            for col in range(1,ws.max_column+1):
                vals=[str(ws.cell(r,col).value or "") for r in range(1,min(ws.max_row,100)+1)]
                ws.column_dimensions[get_column_letter(col)].width=min(max(max(map(len,vals))+2,11),36)
        wb.save(path)
    def _plot(self):
        fig,ax=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
        ax[0].plot(self.factor_summary.k,self.factor_summary.Q_over_Qexp_EPA,"o-");ax[0].axhline(1,color="grey",ls="--");ax[0].set(xlabel="Factor number",ylabel="EPA Q/Qexp")
        ax[1].plot(self.factor_summary.k,self.factor_summary.seed_profile_cosine_min_overall,"o-",color="#D1495B");ax[1].axhline(.6,color="grey",ls="--");ax[1].set(xlabel="Factor number",ylabel="Worst-seed minimum profile cosine")
        fig.savefig(self.figures/"Base_factor_number_screening.png",dpi=400);fig.savefig(self.figures/"Base_factor_number_screening.pdf");plt.close(fig)
        fig,ax=plt.subplots(figsize=(9,4));bottom=np.zeros(self.n)
        for j,name in enumerate(self.factor_names):ax.bar(np.arange(self.n),self.mass[:,j],bottom=bottom,label=name);bottom+=self.mass[:,j]
        ax.set(xlabel="Sample index",ylabel="Physical mass contribution");ax.legend(ncol=self.final_k,fontsize=8)
        fig.tight_layout();fig.savefig(self.figures/"Base_daily_mass.png",dpi=400);plt.close(fig)
    def _quality_check(self,path):
        checks={"input_valid":self.X.shape==self.U.shape,"all_screening_models_converged":all(bool(r.converged.all()) for r in self.records),
            "all_screening_models_python":all(bool((~r.optimized).all()) for r in self.records),
            "candidates_diagnosed_before_final_selection":set(self.candidates)==set(self.candidate_comparison.k),
            "EPA_Qexp_correct":self.qm["Qexp_EPA"]==qexp_epa(self.n,self.m,self.final_k),
            "mass_nonnegative_finite":bool(np.isfinite(self.mass).all() and (self.mass>=0).all()),
            "workbook_created":path.stat().st_size>0}
        for p,t in self.bs_tables.items():
            checks[f"BS{p}_all_converged"]=bool(t["q"].converged.all());checks[f"BS{p}_all_python"]=bool((~t["q"].optimized).all())
            checks[f"BS{p}_100_runs"]=len(t["q"])==self.cfg.bootstrap_n
        report={"all_checks_passed":all(checks.values()),"checks":checks,"final_k":self.final_k,"Q_metrics":self.qm}
        (self.out/"quality_report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
        assert report["all_checks_passed"],report
    def run(self):
        self.screen_factor_numbers();self.diagnose_candidates();self.final_solution();self.rotation_check();self.export()
        return {"final_k":self.final_k,**self.qm}

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--input",required=True);ap.add_argument("--output",required=True)
    ap.add_argument("--reference-profiles",default=None);ap.add_argument("--no-resume",action="store_true");ap.add_argument("--skip-rotation-bs",action="store_true")
    a=ap.parse_args();cfg=Config(run_rotation_bs=not a.skip_rotation_bs)
    pipeline=BasePMFPipeline(a.input,a.output,a.reference_profiles,cfg,resume=not a.no_resume)
    print(json.dumps(pipeline.run(),ensure_ascii=False,indent=2))
