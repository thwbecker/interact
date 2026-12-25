#!/usr/bin/env python3
"""As static_check.py for two faults of different dip (fd_dynamic fsrup -fd_fsrup_second -fd_fsrup_dip2; sem_fsrup_dip.py with dip2), thrust: the final stress changes on both faults
of a code against the exact half-plane statics (Crouch and Starfield) of that code's own final slip on both. Faults dip towards +x from (0, 0) and (second, 0). Needs TDD_LIB.
usage: static_check2.py dip dip2 second_m nuc_m Lf_m fd PREFIX | sem DIR"""
import os,sys,numpy as np
AL,BE,RHO=6000.,3464.,2670.; MU=RHO*BE*BE; NU=(AL**2-2*BE**2)/(2*(AL**2-BE**2))
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','proto'))
import fs_static2d
fs_static2d.MU,fs_static2d.NU=MU,NU
d1,d2,X0,nuc,Lf=map(float,sys.argv[1:6]); kind,path=sys.argv[6:8]
F=[(np.radians(d1),0.),(np.radians(d2),X0)]; h=50. if kind=='sem' else np.diff(np.loadtxt(path+'_slip.dat')[:2,0])[0]; n=int(round(Lf/h));   # own elements for fd: the stress is taken at element centres
xe=(np.arange(n)+.5)*h; xo=np.array([.1,.25,.4,.5,.6,.75])*Lf
S=[];O=[]
for k,(d,x0) in enumerate(F):
    if kind=='fd':
        p=path+('_2' if k else ''); a=np.loadtxt(p+'_slip.dat'); x,s=a[:,0],np.abs(a[:,1]); b=np.loadtxt(p+'_st.dat')[-1]; w=open(p+'_st.dat').readline().split(); j=w.index('distances')
        q=np.array([float(v) for v in w[j+1:j+5]]); O.append((q[1:],b[3::4][1:]-70e6,b[4::4][1:]-120e6))       # thrust as positive
    else:
        f=path+('/Flt07' if k else '/Flt05'); nx,nd=map(int,open(f+'_sem2d.hdr').read().split('\n')[1].split()[:2]); xz=np.loadtxt(f+'_sem2d.hdr',skiprows=4); x=np.hypot(xz[:,0]-x0,xz[:,1])
        r=np.fromfile(f+'_sem2d.dat',dtype=np.float32); m=len(r)//(nx+2); r=r[:m*(nx+2)].reshape(m,nx+2)[:,1:-1]; g=r[:m//nd*nd].reshape(-1,nd,nx)[-1].astype(float); o=np.argsort(x); x=x[o]; g=g[:,o]; s=np.abs(g[0])
        O.append((xo,-np.interp(xo,x,g[2]),-np.interp(xo,x,g[3])))                                                # thrust shear traction negative, tension positive in sem2dpack
    S.append(np.interp(xe,x,s))
for k,(d,x0) in enumerate(F):
    c,s=np.cos(d),-np.sin(d); nr=(-s,c); q,dt,ds=O[k]
    for i,xx in enumerate(q):
        xx=xe[np.argmin(abs(xe-xx))]; T=np.zeros((2,2))
        for l,(dl,xl) in enumerate(F):
            cl,sl=np.cos(dl),-np.sin(dl)
            for j in range(n):
                sxx,sxy,syy=fs_static2d.tdd(x0+xx*c,xx*s,xl+xe[j]*cl,xe[j]*sl,h/2,cl,sl,1)[0]
                tx,ty=sxx*nr[0]+sxy*nr[1],sxy*nr[0]+syy*nr[1]; T[l]+=S[l][j]*np.array([tx*c+ty*s,-(tx*nr[0]+ty*nr[1])])
        # sign of the kernel's unit slip: the own-fault shear change (T[k,0]) must be negative for the direction of slip; the same sign holds for both faults
        sg=1. if T[k,0]<0 else -1.; T*=sg; T[:,1]*=-1.; tot=T.sum(0)
        print('fault %d %5.2f km: dtau code %8.3f static %8.3f (own %8.3f, other %7.3f) | dsigma code %8.3f static %8.3f (own %7.3f, other %7.3f) MPa'%((k+1,xx/1e3,dt[i]/1e6,tot[0]/1e6,T[k,0]/1e6,T[1-k,0]/1e6,ds[i]/1e6,tot[1]/1e6,T[k,1]/1e6,T[1-k,1]/1e6)))
