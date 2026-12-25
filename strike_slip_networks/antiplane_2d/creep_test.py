"""creep_test.py: runs of creep_test.sh and creep_test2.sh (other friction of the creeping zone, --vs_ab): onsets, loading slip at nucleation and
the thresholds of load_slip.py for each a - b of the creeping zone; run from this directory"""
import sys,glob,re,os,warnings; warnings.simplefilter('ignore'); sys.path.insert(0,'.')
import numpy as np, plot_antiplane as pa
from multiprocessing import Pool
G={}
for l in open('energy_balance.txt'):
    w=l.split()
    if l[0]!='#' and len(w)>12: G.setdefault((w[0],float(w[1]),float(w[2])),[]).append((float(w[3]),float(w[9])/np.sqrt(float(w[3]))))
def one(d):
    try:
        m=re.search(r'creep_(\w+?)_([\d.]+)/.*_ab([\d.]+)_X([\d.]+)$',d); law,vs,ab,X=m.group(1),float(m.group(2)),float(m.group(3)),float(m.group(4))
        q=pa.params(d); c=np.loadtxt(d+'/rsf_catalog.dat',ndmin=2)
        if len(c)<6: return
        t,u=np.loadtxt(d+'/fltst_load.dat',usecols=(0,1),unpack=True,comments='#')
        on=[];en=[];ln=[]
        for r in c:
            if on and (r[1]-en[-1])*pa.YR<3600: en[-1]=max(en[-1],r[2]); ln[-1]=max(ln[-1],r[4]*q['ds']); continue
            on.append(r[1]);en.append(r[2]);ln.append(r[4]*q['ds'])
        on=np.array(on);en=np.array(en); f=pa.full_ruptures(q,dict(ln=np.array(ln),us=pa.surface_slip(d,q,on)))
        k=on>.25*on[-1]; i=np.arange(1,len(on)); i=i[k[i]&f[i-1]]
        S=(on[i]-en[i-1])*pa.YR*1e-5; g=lambda x:np.interp(x*pa.YR,t,u); L=(g(on[i])-g(en[i-1]))/1e-4
        z=G.get((law,.02,ab)); x,y=np.array(sorted(z)).T; sc=np.interp(np.log(X),np.log(x),y)*np.sqrt(X)
        return law,vs,ab,X,k.sum(),f[k].sum(),np.median(S) if len(S) else np.nan,np.median(L) if len(L) else np.nan,sc,[(a/sc,b/sc,bool(e)) for a,b,e in zip(S,L,f[i])]
    except Exception as e: return d+' '+str(e)
def done(d):
    r,n=d.split('/')
    for f in (r+'.log',r+'.s.log',r.replace('creep_','creep2_')+'.log'):
        if os.path.exists(f) and any('done' in l and n+' ' in l for l in open(f,errors='ignore')): return True
    return False
D=[d for d in glob.glob('creep_*_0*/si_*') if os.path.isfile(d+'/rsf_catalog.dat') and done(d)]
with Pool(8) as P: R=P.map(one,D)
for r in R:
    if isinstance(r,str): print(r)
R=[r for r in R if isinstance(r,tuple)]
print('law vs_ab a/b | largest full-only, smallest partial W/Linf | S/Sc, Sload/Sc there | exponent of S, Sload with W (full-only, W/L_inf>=5.6) n')
for key in sorted({r[:3] for r in R},key=lambda k:(k[0],k[2],k[1])):
    v=sorted([r for r in R if r[:3]==key],key=lambda r:r[3]); F=[r for r in v if r[5]==r[4]]; Pp=[r for r in v if r[5]<r[4]]
    p=Pp[0] if Pp else None; a=[r for r in F if p is None or r[3]<p[3]]; e=a[-1] if a else None
    n=[r for r in a if r[3]>=5.6]; ex=[np.polyfit(np.log([r[3] for r in n]),np.log([r[j] for r in n]),1)[0] if len(n)>3 else np.nan for j in (6,7)]
    print('%-5s %.4f %.3f | %5s %5s | full %s  first partial %s | %.2f %.2f n %d'%(key+(e and e[3],p and p[3],'S %.0f Sl %.0f: %.2f %.2f'%(e[6],e[7],e[6]/e[8],e[7]/e[8]) if e else '-','S %.0f Sl %.0f: %.2f %.2f'%(p[6],p[7],p[6]/p[8],p[7]/p[8]) if p else '-',ex[0],ex[1],len(n))),'max X',v[-1][3])
print('thresholds over all first events after a full rupture, medians per run and class')
for law,vs in sorted({r[:2] for r in R}):
    for nm,j in (('vpl t/Sc',0),('Sload/Sc',1)):
        x=[];y=[]
        for r in R:
            if r[:2]!=(law,vs): continue
            for q in (True,False):
                w=[z[j] for z in r[9] if z[2]==q]
                if w: x.append(np.median(w)); y.append(q)
        x=np.array(x);y=np.array(y)
        if y.all() or not y.any(): print(law,vs,nm,'one class only',len(y)); continue
        b=max(((x>=c)==y).sum() for c in x); cs=[c for c in x if ((x>=c)==y).sum()==b]
        fx={'aging':(.97,.51),'slip':(1.45,.77)}[law][j]
        print(law,vs,nm,'best threshold %.2f-%.2f correct %d/%d; old threshold %.2f correct %d'%(min(cs),max(cs),b,len(x),fx,((x>=fx)==y).sum()),'smallest full %.2f largest stop %.2f'%(x[y].min(),x[~y].max()))
