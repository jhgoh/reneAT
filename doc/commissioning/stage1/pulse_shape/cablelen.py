import numpy as np, uproot, prd
from shape import baseline, edge
from scipy.signal import find_peaks
def ev(run, sub=None):
    fs = prd.run_files(run); f = fs[len(fs)//2] if sub is None else [x for x in fs if x.endswith(f".{sub:05d}.root")][0]
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0","F_Waveform_1"], entry_stop=20000)
    out = {}
    for c in (0,1):
        w = prd.waveform(a,c); w0 = w-np.median(w[:,:40],1,keepdims=True)
        pos = int(np.median(w0[w0.max(1)>50].argmax(1))); nped=min(100,pos-60)
        ws = baseline(w,nped); h,pk,le = edge(ws,pos-50,min(ws.shape[1],pos+150))
        # sub-sample 20% crossing
        i = np.arange(len(ws)); y1 = ws[i,le-1]; y2 = ws[i,le]; th=0.2*h
        tf = (le-1) + np.clip((th-y1)/np.where(y2-y1==0,1,y2-y1),0,1)
        out[c] = (h, tf, w.max(1)<4095, ws, le)
    return out
for run, sub in [(4185,None),(4230,None),(4232,5),(4232,12),(4237,None),(4302,None),(4370,None)]:
    o = ev(run, sub)
    ok = (o[0][0]>100)&(o[1][0]>100)&o[0][2]&o[1][2]
    d = (o[0][1]-o[1][1])[ok]*2
    # echo peak times in A mean pulse (normalised, edge aligned)
    h,tf,ns,ws,le = o[0]; m = (h>200)&(h<800)&ns&(le+200<=ws.shape[1])&(le>=5)
    seg = ws[np.where(m)[0][:,None], le[m][:,None]+np.arange(-5,200)[None]]/h[m][:,None]
    mp = seg.mean(0); p,_ = find_peaks(mp, height=0.1, distance=10)
    print(f"{run} sub {sub}: A-B edge {np.median(d):6.2f} ns (n {ok.sum()}, IQR {np.subtract(*np.percentile(d,[75,25])):.1f});"
          f" A mean-pulse peaks at {[int((x-5)*2) for x in p]} ns, heights {[round(mp[x],2) for x in p]}")
