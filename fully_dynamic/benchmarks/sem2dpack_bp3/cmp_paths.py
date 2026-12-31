#!/usr/bin/env python3
"""rsf_solve against sem2dpack for the cases of mk.py: slip at 16 depths at times after the start (both start at the same imposed state), and rms over depth; number of elements at the floor. usage: cmp.py case ..."""
import sys,glob,re,numpy as np
T=(4,6,8,10,15,20,30,40)
def our(d,sd):
    c=open(d+'/cmd').read().split(); st=[int(i) for i in c[c.index('-fd_stations')+1].split(',')]; ds=float(d.split('_')[-1]); xs=(np.array(st)+.5)*ds; S=[np.loadtxt(d+'/fd_phase_1_st%d.dat'%i) for i in st]
    return xs,np.array([[np.interp(t,q[:,0],abs(q[:,1])) for q in S] for t in T]),[abs(q[:,2]).max() for q in S]
def sem(d,sd,xs):
    L=open(d+'/Flt05_sem2d.hdr').read().split('\n'); nx,nd=map(int,L[1].split()[:2]); x=abs(np.loadtxt(d+'/Flt05_sem2d.hdr',skiprows=4)[:,1])/sd; o=np.argsort(x); w=np.memmap(d+'/Flt05_sem2d.dat',dtype=np.float32,mode='r'); k=len(w)//((nx+2)*nd); w=w[:k*nd*(nx+2)].reshape(k,nd,nx+2)
    t=np.array([float(l.split()[2]) for l in open(d+'/Flt05_time_sem2d.tab') if len(l.split())>2])[:k]; A=np.array([np.interp(xs,x[o],abs(np.array(w[i,0,1:-1],float)[o]-np.array(w[0,0,1:-1],float)[o])) for i in range(k)]); vm=np.array([np.interp(xs,x[o],abs(np.array(w[i,1,1:-1],float))[o]) for i in range(k)]).max(0)
    return np.array([[np.interp(q,t,A[:,j]) if q<=t[-1] or (t[-1]>8 and abs(w[k-1,1,1:-1]).max()<2e-2) else np.nan for j in range(len(xs))] for q in T]),vm
for c in sys.argv[1:]:
    sd=np.sin(np.radians(float(c[-2:]))); O={}
    for d in sorted(glob.glob(c+'/our_*'),key=lambda d:float(d.split('_')[-1])):
        try: O[d]=our(d,sd); L=[l for l in open(d+'/run.log') if 'at the floor' in l]; print(d,L[0].split('phase')[1].strip()[:110] if L else 'floor not reached')
        except (OSError,ValueError,IndexError) as e: pass
    if not O: continue
    f=sorted(O,key=lambda d:float(d.split('_')[-1]))[0]; xs=O[f][0]; R={}
    for d in sorted(glob.glob(c+'/sem_*'),key=lambda d:float(re.findall(r'_([0-9.]+)',d)[0])):
        try: R[d]=sem(d,sd,xs)
        except (OSError,ValueError,IndexError) as e: print(d,'not ready',repr(e)[:60])
    print('%-34s %4s | slip (m) at '%(c,'t,s')+' '.join('%6.2f'%(q/1e3) for q in xs)+' km | rms difference to '+f+', % of its largest slip')
    for i,t in enumerate(T):
        if t not in (6,10,20,40): continue
        for d,z in list(O.items())+list(R.items()):
            u=z[1][i] if d in O else np.array(z[0][i]); u=np.array([u[j] for j in range(len(xs))]) if d in R or d==f else np.interp(xs,z[0],u); r=O[f][1][i]; print('%-34s %4g |             '%(d,t)+' '.join('%6.3f'%q for q in u)+'    | %.2f'%(100*np.sqrt(np.mean((u-r)**2))/r.max()))
