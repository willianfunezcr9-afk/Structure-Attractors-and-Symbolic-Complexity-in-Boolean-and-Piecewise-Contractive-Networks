"""Check the archived observations and regenerate the thesis displays."""
from pathlib import Path
from itertools import product
import csv
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
out = root.parent / "figures/pcn"
tables = root / "tables"
out.mkdir(exist_ok=True)
tables.mkdir(exist_ok=True)
U, A, N = (.3,.5), tuple(i/10 for i in range(10)), (8,9,10,11)
laws = {"Binomial":"Binomial", "Poisson truncada":"Truncated Poisson",
        "Exponencial truncada":"Discrete exponential"}
fields = {"a^t":r"$a^j$", "rho":r"$r_j(a;\theta)$"}
colors = dict(zip(laws,["#a04a25","#00706c","#684599"]))
def read(name):
    with (root/"data"/name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))
def key(r):
    return float(r["U"]),float(r["a"]),int(r["N"])
def close(a,b):
    assert math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-10),(a,b)

obsrows = read("datos_experimentales_80.csv")
rows = read("comparaciones_480.csv")
obs = {key(r):r for r in obsrows}
pred = {(*key(r),r["campo"],r["modelo"]):r for r in rows}
hist = {(float(r["U"]),float(r["a"]),int(r["t"])):float(r["rho"]) for r in read("rho_por_t.csv")}
assert len(obsrows)==80 and set(obs)==set(product(U,A,N))
assert len(rows)==480 and set(pred)==set(product(U,A,N,fields,laws))
assert len(hist)==20*321 and min(hist.values())>=0 and max(hist.values())<=.18+1e-14
for (u,a,n,f,law),r in pred.items():
    for col in ("Cmax_exp","DE_Cmax_exp","alpha_exp","DE_alpha_exp","n_pq"):
        close(r[col],obs[u,a,n][col])
    assert int(r["n_pq"])==44
    close(r["c_exp"],float(r["Cmax_exp"])/2**n)
    s = a**np.arange(513) if f=="a^t" else np.array([hist[u,a,j] for j in range(321)])
    if law=="Binomial":
        logs=n*np.log1p(s)
    else:
        k=np.arange(n+1); w=s[:,None]**k
        if law=="Poisson truncada":
            w=w/np.array([math.factorial(int(i)) for i in k])
        logs=np.log((w@(2.**k))/w.sum(axis=1))
    close(logs.sum(),math.log(float(r["c_teor"])))
    if r["alpha_ventana_1_24"]:
        t=np.arange(1,25)
        tails=np.array([logs[j:].sum() for j in t])
        assert np.all(tails>0)
        close(math.exp(np.polyfit(t,np.log(-np.expm1(-tails)),1)[0]),r["alpha_ventana_1_24"])

def table(name, fmt, header, records):
    lines=[r"\begin{tabular}{"+fmt+"}",r"\hline",
           " & ".join(header)+r" \\",r"\hline"]
    lines.extend(" & ".join(map(str,row))+r" \\" for row in records)
    (tables/(name+".tex")).write_text("\n".join(lines+[r"\hline",r"\end{tabular}"])+"\n")
def c(u,a,n):
    return float(obs[u,a,n]["Cmax_exp"])/2**n
def rho(u,a,n):
    return float(obs[u,a,n]["alpha_exp"])
def rmean(u,a):
    return np.mean([rho(u,a,n) for n in N])

table("observed","rrrrr",
      ["$a$",r"$\overline c_{\rm obs}$ (0.3)",r"$\bar\rho$ (0.3)",
       r"$\overline c_{\rm obs}$ (0.5)",r"$\bar\rho$ (0.5)"],
      [[f"{a:.1f}",*[x for u in U for x in
         (f"{np.mean([c(u,a,n) for n in N]):.4f}",f"{rmean(u,a):.4f}" if a>u else "--")]] for a in A])
fits=[]
for u,lo in [(0.3,.4),(0.3,.5),(0.3,.6),(0.5,.6)]:
    grid=np.array([a for a in A if a>=lo])
    x=np.log(grid-u); y=np.log([rmean(u,a) for a in grid])
    beta,b=np.polyfit(x,y,1)
    fits.append((u,lo,len(grid),math.exp(b),beta,1-np.sum((y-beta*x-b)**2)/np.sum((y-y.mean())**2)))
table("power","rlrrrr",[r"$\theta$",r"Fitted $a$ window","Points","$K$",r"$\beta$",r"$R^2_{\log}$"],
      [[u,"$"+str(lo)+r"\le a\le0.9$",l,f"{k:.4f}",f"{b:.4f}",f"{r:.4f}"] for u,lo,l,k,b,r in fits])
def sci(x):
    if x<1e4: return f"{x:.2f}"
    m,e=f"{x:.2e}".split("e")
    return "$"+m+r"\times10^{"+str(int(e))+"}$"
metrics={(float(r["U"]),r["campo"],r["modelo"]):r for r in read("metricas.csv")}
errors=[]
for u,f,law in product(U,fields,laws):
    v=np.array([float(pred[u,a,n,f,law]["c_teor"])/c(u,a,n) for a,n in product(A,N)])
    ix=[i for i,(a,n) in enumerate(product(A,N)) if a>u]
    mape=100*np.mean(np.abs(v[ix]-1)); rmse=np.sqrt(np.mean(np.log10(v)**2))
    close(mape,metrics[u,f,law]["MAPE_activo"]); close(rmse,metrics[u,f,law]["RMSE_log10"])
    errors.append((u,fields[f],laws[law],sci(mape),f"{rmse:.3f}"))
table("errors","rllrr",[r"$\theta$","Input","Law",r"MAPE (\%)","Log RMSE"],errors)

plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
def setup(nr=1):
    fig,axs=plt.subplots(nr,2,figsize=(8,3.05 if nr==1 else 5.7),
                         squeeze=False,layout="constrained")
    for ax in axs.flat: ax.grid(alpha=.18)
    return fig,axs
def labels(ax,u,y,f=None):
    ax.set_title(rf"$\theta={u}$"+("" if f is None else ", input "+fields[f]),loc="left")
    ax.set(xlabel="$a$",ylabel=y,xticks=A[::2])
    ax.legend(frameon=False,fontsize=7,loc="upper left")
def save(fig,name):
    fig.savefig(out/(name+".pdf"));plt.close(fig)

fig,axes=setup()
for ax,u in zip(axes[0],U):
    for n,col in zip(N,["#195984","#28705a","#8e5000","#674891"]):
        ax.plot(A,[c(u,a,n) for a in A],marker="o",ms=3,label=f"$N={n}$",color=col)
    ax.axvline(u,ls=":",lw=.8,color=".5")
    labels(ax,u,"Normalized terminal count")
save(fig,"observed_sizes")

fig,axes=setup()
qdata=read("modelo_cinetico_modulacion_q_resumen.csv")
u_colors=["#006c86","#a14625"]
for ax,col,label in zip(axes[0],["c_inf_norm","rho"],["Normalized terminal count","Mean relaxation factor"]):
    for u,color in zip(U,u_colors):
        d=sorted((r for r in qdata if float(r["theta"])==u),key=lambda r:float(r["q"]))
        ax.plot([float(r["q"]) for r in d],[float(r[col]) for r in d],marker="o",ms=3,color=color,label=rf"$\theta={u}$")
    ax.set(xlabel="$q$",ylabel=label)
    ax.legend(fontsize=8,frameon=False)
save(fig,"inhibition")

fig,axes=setup()
for ax,u in zip(axes[0],U):
    aa=[a for a in A if a>u]
    ax.scatter(aa,[rmean(u,a) for a in aa],s=23,color="black",label="Observed",zorder=4)
    for u1,lo,l,k,b,_ in fits:
        if u1!=u or (u==.3 and lo==.6):continue
        xx=np.linspace(lo,.9,100)
        ax.plot(xx,k*(xx-u)**b,ls="-" if lo==aa[0] else "--",label=rf"Fit: $a\geq {lo}$")
    labels(ax,u,"Mean relaxation factor")
save(fig,"powerlaw")

size=10
def observed(ax,u,factor=False):
    active=lambda a:(not factor or a>u)
    yy=[(rho(u,a,size) if factor else c(u,a,size)) if active(a) else np.nan for a in A]
    ee=[float(obs[u,a,size]["DE_alpha_exp" if factor else "DE_Cmax_exp"])/(1 if factor else 2**size)
        if active(a) else np.nan for a in A]
    ax.errorbar(A,yy,yerr=ee,fmt="ko",ms=3,capsize=2,lw=.8,label="Observed",zorder=5)
def curve(ax,u,f,law,col,label,ls="-",factor=False):
    k="alpha_ventana_1_24" if factor else "c_teor"
    ax.plot(A,[float(pred[u,a,size,f,law][k] or "nan") for a in A],color=col,ls=ls,label=label)
for law,name in zip(laws,["binomial","poisson","exponential"]):
    fig,axes=setup()
    for ax,u in zip(axes[0],U):
        observed(ax,u)
        for f,col,ls in [("a^t","#936428","-"),("rho","#087569","--")]:
            curve(ax,u,f,law,col,fields[f],ls)
        ax.set_yscale("log")
        labels(ax,u,"Normalized count (log scale)")
    save(fig,name)

fig,axes=setup(2)
for row,f in zip(axes,fields):
    for ax,u in zip(row,U):
        observed(ax,u)
        for law in laws:curve(ax,u,f,law,colors[law],laws[law])
        ax.set_yscale("log")
        labels(ax,u,"Normalized count (log scale)",f)
save(fig,"joint")

fig,axes=setup()
for ax,u in zip(axes[0],U):
    observed(ax,u,True)
    for law in laws:curve(ax,u,"rho",law,colors[law],laws[law],factor=True)
    ax.plot(A[1:],A[1:],":",color=".5",label=r"$a^j$: asymptotic factor $a$")
    labels(ax,u,"Relaxation factor")
save(fig,"relaxation")
print("Validated 80 observations, 480 predictions, finite-window fits and archived errors; generated eight plots and three tables.")
