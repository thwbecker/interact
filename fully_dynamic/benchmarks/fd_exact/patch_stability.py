#!/usr/bin/env python3
"""Critical length of a rate-weakening patch near the free surface, uniform sliding on it and none of the perturbation beyond (Silver and Ciardo, 2026, arXiv 2612.14371, unlocked), from interact's half-plane
displacement discontinuities: smallest eigenvalue kappa of -(K_tau - f K_sigma) L / mu', L the half length, mu' = mu / (1 - nu) in-plane, mu antiplane; aging law: Lc / Lb = kappa / (1 - a/b), a/b = 0.9.
Tests the static kernels with the normal-stress coupling on a dipping fault. Theirs: deep 0.578887 (5.79), at h / Lb = 0.1 antiplane 90 degrees 4.36, in-plane 30 degrees reverse, f 0.6, 3.62.
Needs TDD_LIB (interact's tdd_coeff as a shared library, see proto/fs_static2d.py). usage: patch_stability.py [n]     the same with rsf_solve: patch_stability_qd.py"""
import os,sys,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','proto'))
import fs_static2d as fs
MU,NU=3e10,.25; fs.MU,fs.NU=MU,NU
def K2(dip,h,n,f,sense,half=True):           # in-plane, patch of half length 1, top at depth h; sense +1 / -1: the two directions of slip
    d=np.radians(dip); a=1./n; c,s=np.cos(d),-np.sin(d); y0=-h if half else -1e4
    x=(2*np.arange(n)+1)*a; X=x*c; Y=y0+x*s; nr=(-s,c); T=np.zeros((n,n)); S=np.zeros((n,n))
    for j in range(n):
        for i in range(n):
            q=fs.tdd(X[i],Y[i],X[j],Y[j],a,c,s,1); sxx,sxy,syy=q[0]
            tx,ty=sxx*nr[0]+sxy*nr[1],sxy*nr[0]+syy*nr[1]; T[i,j]=tx*c+ty*s; S[i,j]=tx*nr[0]+ty*nr[1]
    if T[0,0]>0: T,S=-T,-S                   # unit slip lowers the shear stress on its own element
    # S is tension positive: the strength changes by -f S for one sense of slip, by f S for the other
    return -(T - sense*f*(-S))*(1-NU)/MU
def K3(dip,h,n,half=True):                   # antiplane, free surface by the image
    d=np.radians(dip); a=1./n; x=(2*np.arange(n)+1)*a; X=x*np.cos(d); Z=h+x*np.sin(d); G=np.zeros((n,n))
    e=np.array([np.cos(d),np.sin(d)]); nn=np.array([-e[1],e[0]])
    def tr(px,pz,cx,cz,e2,nj):               # traction on normal nn at p from unit antiplane slip on the segment: difference of two screw dislocations
        t=0.
        for s,sg in ((a,1.),(-a,-1.)):
            rx=px-(cx+s*e2[0]); rz=pz-(cz+s*e2[1]); r2=rx*rx+rz*rz; t+=sg*(nn[0]*(-rz)+nn[1]*rx)/r2/(2*np.pi)
        return t
    for j in range(n):
        for i in range(n):
            G[i,j]=tr(X[i],Z[i],X[j],Z[j],e,1)
            if half: G[i,j]-=tr(X[i],Z[i],X[j],-Z[j],np.array([e[0],-e[1]]),1)
    return G if G[0,0]>0 else -G
def kmin(M): return np.linalg.eigvals(M).real.min()
def ext(f,n): a,b=f(n),f(2*n); return 2*b-a      # first order in the element size
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 100; R=[('deep antiplane',.578887,ext(lambda m:kmin(K3(90,0,m,False)),n)),('deep in-plane',.578887,ext(lambda m:kmin(K2(30,0,m,.6,1,False)),n)),
     ('antiplane 90, h/Lb 0.1',.436,ext(lambda m:kmin(K3(90,.1/4.36,m)),n)),('in-plane 30 reverse, h/Lb 0.1',.362,ext(lambda m:kmin(K2(30,.1/3.62,m,.6,-1)),n))]
    for q in R: print('%-32s kappa %.4f, Silver and Ciardo %.4f'%(q[0],q[2],q[1]))
    print('in-plane 30 normal fault %.4f, without coupling %.4f'%(ext(lambda m:kmin(K2(30,.1/4.36,m,.6,1)),n),ext(lambda m:kmin(K2(30,.1/3.95,m,0.,1)),n)))
    print('PASS' if max(abs(q[2]/q[1]-1) for q in R)<.005 else 'FAIL')
