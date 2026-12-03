#!/usr/bin/env python
"""Explore one gene's spatial associations per time point and per niche, with snRNA-seq beside them.

    python explore_gene.py --gene Piezo1
    python explore_gene.py --gene Gfap --units Niche_8_ipsi --groups C_D1,C_D3 --top 50
    python explore_gene.py --gene Aldh1l1 --list          # where is the gene, how many detections
    python explore_gene.py --find piezo                    # search gene names

Output goes to results/<gene>/ :
    <gene>_profiles.pdf            one page per (time point, niche): partners ranked by spatial z
    <gene>_<group>_<unit>.png      the same pages as PNG
    <gene>_<group>_<unit>.csv      every gene tested, with spatial and snRNA z
    <gene>_summary.png / .csv      top partners x every (time point, niche): the overview
See README.md for what the numbers mean.
"""
import os,sys,argparse,glob,json,warnings
import numpy as np,pandas as pd
from scipy.stats import norm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
warnings.filterwarnings("ignore")
HERE=os.path.dirname(os.path.abspath(__file__))
SP=f"{HERE}/data/spatial"; SN=f"{HERE}/data/snrna"
# which nuclei time point goes with which spatial group (there are no D2 nuclei)
SN_DAY={"C_D1":"D1","C_D3":"D3","C_D7":"D7","C_D14":"D14","C_D28":"D28","C_D2":None,"KO_D2":None}
BAR=2.0

ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--gene"); ap.add_argument("--find"); ap.add_argument("--list",action="store_true")
ap.add_argument("--groups",default="all"); ap.add_argument("--units",default="all")
ap.add_argument("--top",type=int,default=40,help="partners shown per page (default 40)")
ap.add_argument("--min-det",type=int,default=200,help="genes need this many detections in the niche to be tested")
ap.add_argument("--sn-d2",default=None,help="nuclei day to show for the D2 groups, e.g. D1 (default: none)")
ap.add_argument("--out",default=None)
A=ap.parse_args()

GROUPS=sorted(os.listdir(SP)) if A.groups=="all" else A.groups.split(",")
UNITS=sorted({u for g in GROUPS for u in os.listdir(f"{SP}/{g}")}) if A.units=="all" else A.units.split(",")
if A.sn_d2: SN_DAY.update({"C_D2":A.sn_d2,"KO_D2":A.sn_d2})

class Unit:
    def __init__(s,g,u):
        d=f"{SP}/{g}/{u}"; ps=np.load(f"{d}/permstats.npz",allow_pickle=True)
        s.g,s.u=g,u; s.genes=np.array([str(x) for x in ps["genes"]]); s.idx={x:i for i,x in enumerate(s.genes)}
        s.nS=ps["n_points"].astype(np.float64); s.nE=float(ps["n_total"])
        s.sc=ps["sum_c"].astype(np.float64); sc2=ps["sum_c2"].astype(np.float64)
        s.rkf=np.sqrt(np.maximum(s.nS*(s.nE-s.nS)/(s.nE**2*(s.nE-1.0)),1e-300))
        s.D=np.sqrt(np.maximum(s.nE*sc2-s.sc**2,1e-300))
        s.O=np.load(f"{d}/O.npy",mmap_mode="r")
    def partners(s,q):
        qi=s.idx[q]; ref=np.flatnonzero(s.nS>=A.min_det); ref=ref[ref!=qi]
        oc=np.asarray(s.O[ref,qi],dtype=np.float64); orow=np.asarray(s.O[qi,ref],dtype=np.float64)
        zf=(oc-s.nS[ref]*s.sc[qi]/s.nE)/s.D[qi]/s.rkf[ref]      # gene -> q, on q's field
        zr=(orow-s.nS[qi]*s.sc[ref]/s.nE)/s.D[ref]/s.rkf[qi]    # q -> gene, on gene's field
        df=pd.DataFrame({"gene":s.genes[ref],"detections":s.nS[ref].astype(int),"z_fwd":zf,"z_rev":zr})
        df["z_sym"]=(df.z_fwd+df.z_rev)/2
        return df

_sn={}
def sn_side(day,q,genes):
    if day is None or not os.path.exists(f"{SN}/sn_z_{day}.npy"): return None
    if day not in _sn:
        g=np.array([str(x) for x in np.load(f"{SN}/sn_z_{day}_genes.npy",allow_pickle=True)])
        _sn[day]=({x:i for i,x in enumerate(g)},np.load(f"{SN}/sn_z_{day}.npy",mmap_mode="r"))
    gi,M=_sn[day]
    f=np.full(len(genes),np.nan); r=np.full(len(genes),np.nan)
    if q in gi:
        k=gi[q]; have=np.array([x in gi for x in genes]); j=np.array([gi[x] for x in np.asarray(genes)[have]],dtype=int)
        f[have]=np.asarray(M[k,:])[j]; r[have]=np.asarray(M[:,k])[j]
    return f,r

def all_genes():
    s=set()
    for g in GROUPS:
        for u in UNITS:
            p=f"{SP}/{g}/{u}/permstats.npz"
            if os.path.exists(p): s|={str(x) for x in np.load(p,allow_pickle=True)["genes"]}
    return s

if A.find:
    hits=sorted(x for x in all_genes() if A.find.lower() in x.lower()); print("\n".join(hits) or "no match"); sys.exit()
if not A.gene: ap.error("--gene is required (or use --find)")
Q=A.gene
if Q not in all_genes():
    m=[x for x in all_genes() if x.lower()==Q.lower()]
    if m: Q=m[0]
    else: sys.exit(f"{A.gene} is in none of the matrices. Try --find {A.gene[:4]}")
if A.list:
    print(f"{'group':7s} {'niche':16s} {'detections':>10s}  tested")
    for g in GROUPS:
        for u in UNITS:
            if not os.path.isdir(f"{SP}/{g}/{u}"): continue
            ps=np.load(f"{SP}/{g}/{u}/permstats.npz",allow_pickle=True); gg=[str(x) for x in ps["genes"]]
            n=int(ps["n_points"][gg.index(Q)]) if Q in gg else 0
            print(f"{g:7s} {u:16s} {n:10,d}  {'yes' if n>=A.min_det else 'no (below --min-det or absent)'}")
    sys.exit()

OUT=A.out or f"{HERE}/results/{Q}"; os.makedirs(OUT,exist_ok=True)

def page(pdf,t,P,png):
    t=t.iloc[::-1].reset_index(drop=True); yy=np.arange(len(t)); ZB=P["ZB"]
    fig=plt.figure(figsize=(11,max(4.5,0.17*len(t)+2.4)))
    axL=fig.add_axes([0.06,0.10,0.33,0.78]); axR=fig.add_axes([0.53,0.10,0.43,0.78],sharey=axL)
    if "sn_sym" in t:
        sn=t.sn_sym.fillna(0).to_numpy()
        axL.barh(yy,-sn,color=np.where(sn>=BAR,"#2E86C1",np.where(sn>0,"#AED6F1","#D5D8DC")),height=0.74)
        axL.scatter(-t.sn_fwd,yy,s=12,color="#1B4F72",lw=0,zorder=3,label=f"{Q} nuclei rich in gene")
        axL.scatter(-t.sn_rev,yy,s=12,color="#76448A",lw=0,zorder=3,label=f"gene's nuclei rich in {Q}")
        lim=max(BAR*1.5,np.nanmax(np.abs(np.r_[t.sn_fwd.fillna(0),t.sn_rev.fillna(0)]))*1.05)
        axL.set_xlim(-lim,max(lim*0.15,1)); axL.legend(fontsize=6.5,frameon=False,loc="lower left")
        axL.set_xlabel(f"snRNA-seq z, {P['day']} nuclei (median over samples)",fontsize=8)
    else:
        axL.set_xlim(-5,1); axL.text(-2.5,len(t)/2,f"no nuclei for {P['g']}\n(use --sn-d2 D1 to borrow a day)",ha="center",fontsize=8,color="#888888")
        axL.set_xlabel("snRNA-seq z",fontsize=8)
    axL.axvline(0,color="black",lw=0.8); axL.axvline(-BAR,color="#333333",ls="--",lw=1.0)
    axL.set_xticks(axL.get_xticks()); axL.set_xticklabels([f"{abs(v):g}" for v in axL.get_xticks()],fontsize=7)
    axL.tick_params(axis="y",left=False,labelleft=False)
    for sp in ("top","left"): axL.spines[sp].set_visible(False)
    zs=t.z_sym.to_numpy()
    axR.barh(yy,zs,color=np.where(zs>=ZB,"#C0392B",np.where(zs>=BAR,"#F0B27A","#CFCFCF")),height=0.74)
    axR.scatter(t.z_fwd,yy,s=12,color="#1B9E77",lw=0,zorder=3,label=f"gene -> {Q} (on {Q}'s field)")
    axR.scatter(t.z_rev,yy,s=12,color="#D95F02",lw=0,zorder=3,label=f"{Q} -> gene (on gene's field)")
    axR.axvline(0,color="black",lw=0.8); axR.axvline(BAR,color="#333333",ls="--",lw=1.0); axR.axvline(ZB,color="#B03A2E",ls=":",lw=1.5)
    axR.set_yticks(yy); axR.set_yticklabels([f"{r}. {g}" for r,g in zip(t["rank"],t.gene)],fontsize=6)
    for lb,b2 in zip(axR.get_yticklabels(),(t.z_fwd>=BAR)&(t.z_rev>=BAR)):
        if b2: lb.set_fontweight("bold")
    axR.tick_params(axis="y",labelleft=True,left=False,pad=2); axR.set_ylim(-1,len(t)+0.5)
    axR.set_xlabel("spatial z: bar = symmetrised, dots = the two directions",fontsize=8)
    axR.legend(fontsize=6.5,frameon=False,loc="lower right")
    for sp in ("top","right"): axR.spines[sp].set_visible(False)
    axR.tick_params(axis="x",labelsize=7)
    fig.suptitle(f"{Q}  |  {P['g']}  {P['u']}   ({P['det']:,} {Q} detections; {P['NT']:,} genes tested)\n"
                 f"z >= 2: {P['n2']}   past Bonferroni (dotted, z >= {ZB:.2f}): {P['nb']}   z <= -2: {P['nneg']}"
                 f"   |   bold = both directions >= 2;  top {len(t)} by spatial z",fontsize=9,y=0.99)
    pdf.savefig(fig); fig.savefig(png,dpi=150); plt.close(fig)

summ={}; log=[]
with PdfPages(f"{OUT}/{Q}_profiles.pdf") as pdf:
    for g in GROUPS:
        for u in UNITS:
            if not os.path.isdir(f"{SP}/{g}/{u}"): continue
            U=Unit(g,u)
            if Q not in U.idx or U.nS[U.idx[Q]]<A.min_det:
                log.append(f"{g} {u}: {Q} has {int(U.nS[U.idx[Q]]) if Q in U.idx else 0} detections (< {A.min_det}) -- skipped"); continue
            df=U.partners(Q); NT=len(df); ZB=float(norm.isf(0.025/NT)); day=SN_DAY.get(g)
            s=sn_side(day,Q,df.gene.to_numpy())
            if s is not None:
                df["sn_fwd"],df["sn_rev"]=s; df["sn_sym"]=(df.sn_fwd+df.sn_rev)/2
            df["sig_z2"]=df.z_sym>=BAR; df["sig_bonferroni"]=df.z_sym>=ZB
            df=df.sort_values("z_sym",ascending=False).reset_index(drop=True); df.insert(0,"rank",np.arange(1,NT+1))
            df.round(3).to_csv(f"{OUT}/{Q}_{g}_{u}.csv",index=False)
            P=dict(g=g,u=u,day=day,ZB=ZB,NT=NT,det=int(U.nS[U.idx[Q]]),n2=int(df.sig_z2.sum()),
                   nb=int(df.sig_bonferroni.sum()),nneg=int((df.z_sym<=-BAR).sum()))
            page(pdf,df.head(A.top),P,f"{OUT}/{Q}_{g}_{u}.png")
            summ[(g,u)]=df.set_index("gene").z_sym
            log.append(f"{g} {u}: {P['det']:,} detections, {NT:,} tested, z>=2 {P['n2']}, Bonferroni {P['nb']}")
            del U
print("\n".join(log))
if not summ: sys.exit("nothing to plot")

# overview: union of each column's top partners, z_sym in every (group, niche)
S=pd.DataFrame(summ); S.columns=[f"{g} {u}" for g,u in S.columns]
pick=list(dict.fromkeys(x for c in S.columns for x in S[c].sort_values(ascending=False).head(8).index))
H=S.loc[pick]; H=H.assign(_v=(H>=BAR).sum(1),_m=H.median(1)).sort_values(["_v","_m"],ascending=False)
votes=H.pop("_v"); H.pop("_m")
S.round(3).to_csv(f"{OUT}/{Q}_summary.csv")
fig,ax=plt.subplots(figsize=(1.0*H.shape[1]+3.5,0.2*len(H)+2.2))
v=np.nan_to_num(H.to_numpy(),nan=0.0); lim=max(4,np.nanpercentile(np.abs(v),98))
im=ax.imshow(np.clip(v,-lim,lim),cmap="RdBu_r",vmin=-lim,vmax=lim,aspect="auto")
ax.set_xticks(range(H.shape[1])); ax.set_xticklabels([c.replace(" ","\n") for c in H.columns],fontsize=7)
ax.set_yticks(range(len(H))); ax.set_yticklabels([f"{g}  [{n}/{H.shape[1]}]" for g,n in zip(H.index,votes)],fontsize=6.5)
for i in range(H.shape[0]):
    for j in range(H.shape[1]):
        x=H.iat[i,j]
        ax.text(j,i,"" if np.isnan(x) else f"{x:.1f}",ha="center",va="center",fontsize=5.5,color="white" if abs(x)>lim*0.6 else "black")
plt.colorbar(im,ax=ax,shrink=0.5,label="spatial z (symmetrised)")
ax.set_title(f"{Q}: top 8 partners of each time point x niche, z everywhere\n[n/N] = columns where z >= 2;  blank = gene not tested there",fontsize=9)
fig.tight_layout(); fig.savefig(f"{OUT}/{Q}_summary.png",dpi=160); plt.close(fig)
print(f"wrote {OUT}")
