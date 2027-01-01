"""Render the saved experiment; this does not rerun any optimizer."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base=Path(__file__).resolve().parents[2]/'examples'
r=json.loads((base/"nsga2_experiment.json").read_text())
a=next(v for v in r["runs_detail"] if v["scenario"]=="constrained" and v["data_seed"]==701 and v["optimizer"]=="nsga2")
nl=chr(10)
plt.rcParams.update({"font.size":9,"axes.titlesize":11,"axes.labelsize":9})
fig,axes=plt.subplots(1,2,figsize=(12,5))
fig.subplots_adjust(left=.07,right=.97,bottom=.19,top=.86,wspace=.34)
f=a["frontier"]
sc=axes[0].scatter([100*v["retention"] for v in f],[v["max_smd"] for v in f],
                   c=[v["rms_gap"] for v in f],cmap="viridis",s=65,edgecolors="white",linewidth=.6)
sel=a["selected"]; low=min(f,key=lambda v:v["max_smd"])
axes[0].scatter([100*sel["retention"]],[sel["max_smd"]],s=180,facecolors="none",edgecolors="#b52927",linewidths=2)
axes[0].axvline(80,linestyle="--",color="#888",linewidth=1)
axes[0].annotate(f"Lowest SMD: {low['max_smd']:.3f}"+nl+f"Retains {100*low['retention']:.1f}%",
                 (100*low["retention"],low["max_smd"]),xytext=(9,13),textcoords="offset points",fontsize=8)
axes[0].annotate(f"80% rule: {sel['max_smd']:.3f}"+nl+f"Retains {100*sel['retention']:.1f}%",
                 (100*sel["retention"],sel["max_smd"]),xytext=(-70,18),textcoords="offset points",fontsize=8)
axes[0].set(xlabel="Treated people retained (%)",ylabel="Worst absolute SMD (smaller is better)",
            title="One NSGA-II trade-off set"+nl+"Constrained dataset, seed 701")
fig.colorbar(sc,ax=axes[0],label="RMS original-covariate gap",pad=.02)
algorithms=["genetic","de","random","nsga2"]; kinds=["replacement","constrained","poor_overlap"]
colors=["#275c88","#2c9272","#aaa","#c26a23"]
centers=np.arange(3)
for j,(algorithm,color) in enumerate(zip(algorithms,colors)):
 vals=[next(v["mean_selected_max_smd"] for v in r["summary"] if v["scenario"]==kind and v["optimizer"]==algorithm) for kind in kinds]
 axes[1].bar(centers+(j-1.5)*.19,vals,width=.18,color=color,label=algorithm)
axes[1].set_xticks(centers,["Replacement","Calipers +"+nl+"no replacement","Poor overlap"])
axes[1].set(ylabel="Mean selected worst absolute SMD",ylim=(0,.28),
             title="Five datasets per case"+nl+"160 evaluations per search")
axes[1].legend(frameon=False,fontsize=8,ncol=2,loc="upper left")
fig.text(.56,.045,"Same 80% retention rule for every algorithm."+nl+
                   "Falls back to maximum retention when the target is unmet.",fontsize=8)
for ax in axes:
 ax.spines[["top","right"]].set_visible(False)
 ax.grid(axis="y",alpha=.15)
 ax.set_axisbelow(True)
fig.savefig(base/"nsga2_tradeoffs.png",dpi=160)
fig.savefig(base/"nsga2_tradeoffs.pdf")
