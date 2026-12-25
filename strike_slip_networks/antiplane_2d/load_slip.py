"""load_slip.py: slip of the loading point (station load, first creeping cell) between a full rupture and the next
event, afterslip included, and vpl times that interval, both over S_c (energy_balance.txt), for all runs of the
three laws; prints how well a threshold separates events that stop from those that break the fault (medians per run)"""
import sys,os,glob,warnings; warnings.simplefilter('ignore'); sys.path.insert(0,'.')
import numpy as np, plot_antiplane as pa, plot_phase_diagram as p
from multiprocessing import Pool
E={}
for l in open('energy_balance.txt'):
    w=l.split()
    if l[0]!='#' and len(w)>12: E[(w[0],float(w[1]),float(w[2]),float(w[3]))]=float(w[9])
D=dict(aging="slip_space slip_conv aging_half creep_aging_0.005".split(),slip="slip_half slip_conv_h slip_x512 slip_fine_h slip_fine_k creep_slip_0.005 slip_fine_i slip_fine_j".split(),two="two_r0.2 two_matched two_grid two_fine_h two_fine_i two_fine_j two_fine_l".split())
def one(z):
    k,d,s=z
    try:
        q=pa.params(d); c=np.loadtxt(d+'/rsf_catalog.dat',ndmin=2); on=[];ln=[];en=[]
        for r in c:
            if on and (r[1]-en[-1])*pa.YR<3600: ln[-1]=max(ln[-1],r[4]*q['ds']); en[-1]=max(en[-1],r[2]); continue
            on.append(r[1]); ln.append(r[4]*q['ds']); en.append(r[2])
        f=pa.full_ruptures(q,dict(ln=np.array(ln),us=pa.surface_slip(d,q,np.array(on))))
        on=np.array(on)*pa.YR; en=np.array(en)*pa.YR
        t,u=np.loadtxt(d+'/fltst_load.dat',usecols=(0,1),unpack=True,comments='#')
        g=lambda x:np.interp(x,t,u)
        i=np.arange(1,len(on)); i=i[(on[i]>.25*on[-1])&f[i-1]]
        dt=(on[i]-en[i-1])*1e-9/1e-4; ds=(g(on[i])-g(en[i-1]))/1e-4
        return k,E.get(k,float('nan')),dt,ds,f[i]
    except Exception as e: return '%s %s'%(d,e)
J=[]
for law,ds in D.items():
    b={}
    for s0 in ds:
        for k,s in p.read(s0).items():
            if k[0]==law and k[1]==.02 and not s['coarse'] and (k not in b or s['cells']>b[k][0]['cells']): b[k]=(s,s0)
    R={k:v[0] for k,v in b.items()}
    for k in b:
        if b[k][0]['n']>5: J.append((k,'%s/si_%s_b0.02_ab%g_X%g'%(b[k][1],law,k[2],k[3]),b[k][0]))

A={}
with Pool(8) as P:
    for r in P.imap_unordered(one,J,chunksize=2):
        if isinstance(r,str): print(r); continue
        A.setdefault(r[0][0],[]).append(r)
for law,v in A.items():
    for nm,j in (('vpl*t',2),('load slip',3)):
        x=[];y=[];w=[]
        for r in v:
            for g in (True,False):
                m=r[4]==g
                if m.any() and np.isfinite(r[1]): x.append(np.median(r[j][m])/r[1]); y.append(g); w.append(r[0][2:])
        x=np.array(x);y=np.array(y)
        best=max((((x>=c)==y).mean(),c) for c in np.unique(x))
        print(law,nm,'groups through',y.sum(),'stop',(~y).sum(),'best threshold %.2f correct %i of %i'%(best[1],round(best[0]*len(x)),len(x)),'stop/S_c %.2f-%.2f'%(x[~y].min(),x[~y].max()),'wrong',[(w[n],round(float(x[n]),2),bool(y[n])) for n in range(len(x)) if (x[n]>=best[1])!=y[n]][:9])
