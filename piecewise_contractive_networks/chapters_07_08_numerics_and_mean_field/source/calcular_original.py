from pathlib import Path
import csv,math,json,io,shutil
import numpy as np
from scipy.special import comb,factorial
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).parent
src=P/'datos_experimentales_80.csv'
if not src.exists():shutil.copyfile(P.parent/'pcn_pizarron_resumen_20261006/datos_experimentales_80.csv',src)
data=list(csv.DictReader(src.open()))
T=320;RVALUES=[32768,65536];MODELS=['Binomial','Poisson truncada','Exponencial truncada']
def Flt(z,a,t):
    if z<=0:return 0.
    if z>1:return 1.
    if t==0:return float(0<z)
    return .5*Flt(z/a,a,t-1)+.5*Flt((z-1+a)/a,a,t-1)
def rho_fields(a,R):
    out={U:np.zeros(T+1) for U in [.3,.5]}
    if a==0:return out,0.
    x=np.array([0.])
    for tau in range(1,21):
        x=np.r_[a*x,a*x+1-a]
        for U in out:out[U][tau]=.18*np.mean((x-a**tau<U)&(U<=x))
    if a<=.5:
        for tau in range(21,41):
            for U in out:out[U][tau]=.18*max(0,Flt(U+a**tau,a,tau)-Flt(U,a,tau))
        return out,.36*2**(-40)
    z=x*R;i=np.floor(z).astype(int);w=z-i
    mass=(np.bincount(i,weights=1-w,minlength=R+1)+np.bincount(np.minimum(i+1,R),weights=w,minlength=R+1))/len(x)
    grid=np.arange(R+1)/R
    z0=a*grid*R;z1=(a*grid+1-a)*R
    i0=np.floor(z0).astype(int);i1=np.floor(z1).astype(int);w0=z0-i0;w1=z1-i1
    for tau in range(21,T+1):
        mass=.5*(np.bincount(i0,weights=mass*(1-w0),minlength=R+1)+np.bincount(np.minimum(i0+1,R),weights=mass*w0,minlength=R+1)
        +np.bincount(i1,weights=mass*(1-w1),minlength=R+1)+np.bincount(np.minimum(i1+1,R),weights=mass*w1,minlength=R+1))
        assert abs(mass.sum()-1)<1e-10
        F=np.cumsum(mass)-.5*mass
        for U in out:
            out[U][tau]=.18*max(0,np.interp(U+a**tau,grid,F,right=1)-np.interp(U,grid,F))
    return out,.18*R*a**(T+1)/(1-a)
fields={};coarse={};bounds={}
for a in np.arange(10)/10:
    c,b=rho_fields(float(a),RVALUES[0]);f,b=rho_fields(float(a),RVALUES[1]) if a>.5 else (c,b)
    for U in [.3,.5]:fields[U,round(a,1)]=f[U];coarse[U,round(a,1)]=c[U];bounds[U,round(a,1)]=b
    print('rho',a,flush=True)
def logG(s,N,model):
    if model=='Binomial':return N*np.log1p(s)
    k=np.arange(N+1);w=s[:,None]**k
    if model=='Poisson truncada':w=w/factorial(k)
    p=w/w.sum(axis=1,keepdims=True)
    assert np.allclose(p.sum(axis=1),1,atol=1e-13)
    return np.log(p@(2.**k))
def pred(s,N,model):
    logs=logG(s,N,model);L=float(logs.sum());E=math.exp(L)
    tx=np.arange(1,25);tail=np.array([logs[t:].sum() for t in tx]);valid=tail>1e-15
    alpha='';r2=''
    if valid.all():
        y=L+np.log(-np.expm1(-tail));m,b=np.linalg.lstsq(np.c_[tx,np.ones(24)],y,rcond=None)[0]
        alpha=math.exp(m);r2=1-np.sum((y-m*tx-b)**2)/np.sum((y-y.mean())**2)
    return E,alpha,r2,int(valid.sum())
rows=[]
for d in data:
    U,a,N=float(d['U']),float(d['a']),int(d['N']);key=U,round(a,1)
    for field in ['a^t','rho']:
        s=a**np.arange(513) if field=='a^t' else fields[key]
        for model in MODELS:
            E,al,r2,npv=pred(s,N,model)
            Ec=pred(coarse[key],N,model)[0] if field=='rho' else E
            ce=float(d['Cmax_exp'])/2**N
            rows.append(dict(U=U,a=a,N=N,campo=field,modelo=model,n_pq=int(d['n_pq']),
                alpha_exp=float(d['alpha_exp']),Cmax_exp=float(d['Cmax_exp']),
                DE_alpha_exp=float(d['DE_alpha_exp']),DE_Cmax_exp=float(d['DE_Cmax_exp']),
                c_exp=ce,c_teor=E,Cinfinito_teor=E*2**N,razon_teor_exp=E/ce,
                error_abs=abs(E/ce-1),alpha_ventana_1_24=al,R2_teorico=r2,n_diferencias_positivas=npv,
                alpha_asintotica=a if field=='a^t' and a>0 else '',
                delta_rel_C_malla=abs(E/Ec-1),suma_s=float(s.sum()),
                cota_cola_s=bounds[key] if field=='rho' else a**513/(1-a)))
def write(name,rr):
    with (P/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
write('comparaciones_480.csv',rows)
write('rho_por_t.csv',[dict(U=U,a=a,t=t,rho=float(h)) for (U,a),s in fields.items() for t,h in enumerate(s)])
metrics=[]
for U in [.3,.5]:
    for field in ['a^t','rho']:
        for model in MODELS:
            rr=[r for r in rows if r['U']==U and r['campo']==field and r['modelo']==model]
            active=[r for r in rr if r['a']>U];aa=[r for r in active if r['alpha_ventana_1_24']!='']
            metrics.append(dict(U=U,campo=field,modelo=model,MAPE_total=100*np.mean([r['error_abs'] for r in rr]),
                MAPE_activo=100*np.mean([r['error_abs'] for r in active]),
                RMSE_log10=np.sqrt(np.mean([math.log10(r['razon_teor_exp'])**2 for r in rr])),
                RMSE_alpha_ventana=np.sqrt(np.mean([(r['alpha_ventana_1_24']-r['alpha_exp'])**2 for r in aa])) if aa else '',n_alpha=len(aa)))
write('metricas.csv',metrics)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
colors=dict(zip(MODELS,['#b14d35','#008185','#7762a1']))
def save(fig,name):
    for ext in ['pdf','png']:
        b=io.BytesIO();fig.savefig(b,format=ext,dpi=150,bbox_inches='tight');(P/f'{name}.{ext}').write_bytes(b.getvalue())
    plt.close(fig)
def chart(U,kind):
    fig,axs=plt.subplots(2,2,figsize=(10.5,4.45))
    for N,ax in zip(range(8,12),axs.flat):
        ref=[r for r in rows if r['U']==U and r['N']==N and r['campo']=='a^t' and r['modelo']=='Binomial'];av=[r['a'] for r in ref]
        isalpha=kind=='alpha'
        ax.errorbar(av,[r['alpha_exp'] if isalpha else r['c_exp'] for r in ref],
            yerr=[r['DE_alpha_exp'] if isalpha else r['DE_Cmax_exp']/2**N for r in ref],
            fmt='o',ms=3,capsize=2,color='#173649',label='Experimental (DE p,q)')
        if kind in MODELS:
            opts=[(kind,f) for f in ['a^t','rho']]
        else:opts=[(m,'rho' if isalpha else kind) for m in MODELS]
        for m,f in opts:
            rr=[r for r in rows if r['U']==U and r['N']==N and r['campo']==f and r['modelo']==m]
            y=[r['alpha_ventana_1_24'] if isalpha else r['c_teor'] for r in rr]
            y=[v if v!='' else np.nan for v in y]
            ax.plot(av,y,color=colors[m],ls='--' if f=='rho' else '-',lw=1.4,label=(m+' | rho' if isalpha else (f if kind in MODELS else m)))
        if isalpha:
            ax.plot(av[1:],av[1:],':',color='gray',label='a^t: alpha asint.=a');ax.set_ylim(-.03,1.02)
        else:ax.set_yscale('log')
        ax.set_xlabel('a');ax.set_ylabel('alpha' if isalpha else r'$C/2^N$ (log)');ax.set_title(f'N={N}');ax.set_xticks(np.arange(10)/10);ax.grid(alpha=.18)
    hh,ll=axs.flat[0].get_legend_handles_labels();fig.legend(hh,ll,loc='lower center',ncol=len(ll),frameon=False,fontsize=8,bbox_to_anchor=(.5,-.018))
    fig.suptitle(f'{kind} | U={U}',fontsize=12);fig.tight_layout(rect=(0,.045,1,.97))
    name={'Binomial':'binomial','Poisson truncada':'poisson','Exponencial truncada':'exponencial','a^t':'conjunto_a','rho':'conjunto_rho','alpha':'alpha'}[kind]
    save(fig,f'{name}_U{int(U*10):02d}')
for U in [.3,.5]:
    for kind in MODELS+['a^t','rho','alpha']:chart(U,kind)
with (P/'tabla_metricas.tex').open('w') as f:
    f.write('\\begin{tabular}{lllrrr}\\toprule $U$ & Campo & Modelo & MAPE activo (\\%) & RMSE $\\log_{10}c$ & $n_\\alpha$\\\\\\midrule\n')
    for r in metrics:
        f.write(f"{r['U']} & {'$a^t$' if r['campo']=='a^t' else '$\\rho_t$'} & {r['modelo']} & {r['MAPE_activo']:.3g} & {r['RMSE_log10']:.3f} & {r['n_alpha']}\\\\\n")
    f.write('\\bottomrule\\end{tabular}')
with (P/'tabla_resumen.tex').open('w') as f:
    f.write('\\begin{tabular}{llrrrr}\\toprule $U$ & Campo & $a$ & Exp. & Binomial & Poisson / Exponencial\\\\\\midrule\n')
    for U in [.3,.5]:
        for field in ['a^t','rho']:
            for a in [.6,.8,.9]:
                rr=[r for r in rows if r['U']==U and r['campo']==field and r['a']==a]
                means=[np.mean([r['c_teor'] for r in rr if r['modelo']==m]) for m in MODELS]
                ce=np.mean([r['c_exp'] for r in rr if r['modelo']=='Binomial'])
                f.write(f"{U} & {'$a^t$' if field=='a^t' else '$\\rho_t$'} & {a} & {ce:.3f} & {means[0]:.3g} & {means[1]:.3g} / {means[2]:.3g}\\\\\n")
    f.write('\\bottomrule\\end{tabular}')
assert len(rows)==480
source={(float(d['U']),float(d['a']),int(d['N'])):d for d in data}
for r in rows:
    for k in ['alpha_exp','Cmax_exp','DE_alpha_exp','DE_Cmax_exp','n_pq']:assert float(source[r['U'],r['a'],r['N']][k])==r[k]
# Independent checks at boundary parameters.
for N in range(8,12):
    for s in [0,.18,.5,1]:
        k=np.arange(N+1);p=comb(N,k)*s**k*(1-s)**(N-k)
        assert abs(p.sum()-1)<1e-12 and abs(p@(2.**k)-(1+s)**N)<1e-8
    assert abs(math.exp(logG(np.array([1.]),N,'Exponencial truncada')[0])-(2**(N+1)-1)/(N+1))<1e-10
check=dict(observaciones=80,comparaciones=480,T_rho=T,mallas=RVALUES,
    max_delta_rel_C_malla=max(r['delta_rel_C_malla'] for r in rows),
    max_cota_cola_rho=max(bounds.values()),rho_prefactor=.18,metricas=metrics)
(P/'verificacion.json').write_text(json.dumps(check,indent=2));print(json.dumps(check,indent=2))
