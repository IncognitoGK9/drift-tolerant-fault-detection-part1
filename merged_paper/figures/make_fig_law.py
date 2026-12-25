"""Fig. 3: simulation against the law, from the saved outputs row2_final.json and directed_scan.csv (no simulation is rerun).
Usage: python3 make_fig_law.py ../../sim  ->  fig_law_a.png, fig_law_b.png"""
import sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.labelsize":9,"legend.fontsize":8,"xtick.labelsize":8.5,"ytick.labelsize":8.5,"font.family":"serif","mathtext.fontset":"cm"})
D=sys.argv[1]; rows=pd.DataFrame(json.load(open(D+"/row2_final.json"))); ds=pd.read_csv(D+"/directed_scan.csv")
MK={1e4:("o","#1f77b4"),1e6:("s","#d62728"),1e8:("^","#2ca02c"),1e12:("D","#9467bd")}; lab=lambda g:r"$\gamma=10^{%d}$"%round(np.log10(g))
fig,a=plt.subplots(figsize=(3.5,1.4),dpi=400); se=[c for c in rows.columns if c in("se","sem")]
for g,d in rows.groupby("gamma"):
    d=d.sort_values("q");m,c=MK[g]; a.errorbar(d.q,d["mean"]/d.kstar,yerr=(1.96*d[se[0]]/d.kstar if se else None),fmt=m+"-",color=c,ms=3.5,lw=.8,mfc="none",capsize=2,label=lab(g))
a.axhline(1,color="k",lw=.9); a.set_xscale("log"); a.set_xticks([1.05,1.25,2,4]); a.set_xticklabels(["1.05","1.25","2","4"]); a.minorticks_off(); a.set_ylim(.97,1.24)
a.set_xlabel(r"relative fault speed $r/w$"); a.set_ylabel(r"delay / $k^{*}$"); a.legend(frameon=False,ncol=3,loc="upper center",columnspacing=1,handletextpad=.3); fig.tight_layout(pad=.3); fig.savefig("fig_law_a.png")
fig,b=plt.subplots(figsize=(3.5,1.4),dpi=400); q=np.geomspace(1.35,11,200); b.plot(q,(1-q**-.5)**(-2/3),"k-",lw=1,label=r"$(1-\sqrt{w/r})^{-2/3}$")
for g in (1e4,1e6,1e12):
    o=ds[(ds.gamma==g)&(ds.arm=="oracle")].set_index("k").mean_delay; f=ds[(ds.gamma==g)&(ds.arm=="flat")].set_index("k").mean_delay; m,c=MK[g]; b.plot(o.index,(o/f).values,m,color=c,ms=4,mfc="none",label=lab(g))
b.set_xscale("log"); b.set_xticks([1.5,2,3,5,10]); b.set_xticklabels(["1.5","2","3","5","10"]); b.minorticks_off(); b.set_xlabel(r"relative fault speed $r/w$"); b.set_ylabel("delay ratio"); b.legend(frameon=False,ncol=2,columnspacing=1); fig.tight_layout(pad=.3); fig.savefig("fig_law_b.png")
