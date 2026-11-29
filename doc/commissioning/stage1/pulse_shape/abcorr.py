import numpy as np, uproot, prd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 13})
RUNS=[(4185,"05 Cs"),(4230,"06-12 no src"),(4237,"06-14 no src"),(4302,"08 IBD"),(4370,"10 IBD")]
fig,ax=plt.subplots(1,len(RUNS),figsize=(5*len(RUNS),5))
for k,(run,lab) in enumerate(RUNS):
    fs=prd.run_files(run); a=uproot.open(fs[len(fs)//2])["Event"].arrays(["F_Waveform_0","F_Waveform_1","EventType"],entry_stop=20000)
    et=np.asarray(a.EventType)
    wa=prd.waveform(a,0); wb=prd.waveform(a,1)
    wa=wa-np.median(wa[:,:100],1,keepdims=True); wb=wb-np.median(wb[:,:100],1,keepdims=True)
    qa=wa[:,100:496].sum(1); qb=wb[:,100:496].sum(1)
    ok=(et==1)&(qa>200)&(qb>200)&(wa.max(1)<3900)&(wb.max(1)<3900)
    la,lb=np.log10(qa[ok]),np.log10(qb[ok])
    r=np.corrcoef(la,lb)[0,1]
    ax[k].hist2d(lb,la,bins=80,range=[[2.3,5],[2.3,5]],cmin=1,norm=matplotlib.colors.LogNorm())
    ax[k].plot([2.3,5],[2.3,5],"w--",lw=0.8)
    ax[k].set_title(f"{run} {lab}: corr {r:.2f}"); ax[k].set_xlabel("log10 charge B"); ax[k].set_ylabel("log10 charge A")
    print(run,lab,"n",ok.sum(),"corr(logqA,logqB) %.3f"%r,"median log10(A/B) %.3f"%np.median(la-lb),"rms %.3f"%np.std(la-lb))
fig.tight_layout(); fig.savefig("ab_charge.png",dpi=65)
