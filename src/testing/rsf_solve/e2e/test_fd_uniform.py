#!/usr/bin/env python3
"""Exact check of the rate-and-state march and of the hand-over: the middle of a long fault with uniform properties slips as an infinite one until waves arrive from the
ends (half length / cp or cs), so tau0 - mu/(2 cs) V = a sigma asinh(V/(2 v0) exp(psi/a)), d psi/dt by the aging law: an ordinary differential equation, solved to 1e-11 here.
The error is set by L/V against the time step: 20, 9, 5 percent in V at equal slip at 200, 100, 50 m, final slip 1e-3 or better (2026-12-23).
With b = 0 the state must stay at f0 and the slip rate constant (before 2026-12-23: NaN).
usage: test_fd_uniform.py rsf_solve_binary [all]   (default: in-plane 100 m and b = 0, checked; all: both modes, three element sizes, first order, -fd_xi, -fd_kmax)"""
import sys,os,subprocess,numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
B=os.path.abspath(sys.argv[1]); mu,cs,sig,a,b,dc,f0,v0=3.24e10,3464.,50e6,.010,.015,.002,.6,1e-6; eta=mu/2/cs; cp=cs*3**.5
Vi=8e-4; th=4*dc/Vi; psi0=f0+b*np.log(v0*th/dc); tq=a*sig*np.arcsinh(Vi/2/v0*np.exp(psi0/a)); tau0=tq+eta*Vi
def V(psi): 
    g=lambda u:tau0-eta*np.exp(u)-a*sig*np.arcsinh(np.exp(u)/2/v0*np.exp(psi/a)); return np.exp(brentq(g,-60,10,xtol=1e-14,rtol=1e-14))
def rhs(t,y): v=V(y[0]); return [b*(v0*np.exp((f0-y[0])/b)-v)/dc,v]
s=solve_ivp(rhs,[0,30],[psi0,0.],rtol=1e-11,atol=1e-13,dense_output=True,method='LSODA')
def run(name,mode,h,Lf,extra=''):
    os.makedirs(name,exist_ok=True); n=int(round(Lf/h)); x=(np.arange(n)+.5)*h
    with open(name+'/geom.in','w') as g:
        for q in x: g.write('%.9e 0 0 90 90 %.6e 0 0\n'%(q,h/2) if mode=='in' else '0 %.9e 0 0 -90 %.6e 0 0\n'%(-q-1e3,h/2))
    open(name+'/rsf.dat','w').write('%.6f %.6f\n'%(a,b)*n); open(name+'/ic.in','w').write('%.10e %.10e\n'%(tq,Vi)*n)
    c='%s -geom_file geom.in -rsf_file rsf.dat -rsf_ic_file ic.in -dc %g -sigma_init %g -v0 %g -f0 %g -vpl 1e-12 -shear_modulus %g -s_wave_speed %g -full_space 1 -rtol 1e-9 -stop_time_yr 1e-6 -track_events 1 -vel_event 1e-3 -fd_mode 1 -fd_stations %d %s'%(B,dc,sig,v0,f0,mu,cs,n//2,extra)
    r=subprocess.run(c.split(),cwd=name,capture_output=True,text=True); open(name+'/run.log','w').write(r.stdout+r.stderr)
    d=np.loadtxt(name+'/fd_phase_1_st%d.dat'%(n//2)); t,sl,v=d[:,0],np.abs(d[:,1]),np.abs(d[:,2]); ta=Lf/2/(cp if mode=='in' else cs)
    # the phase starts at V = 1e-3: time and slip of the exact solution there
    ts=brentq(lambda q:V(s.sol(q)[0])-1e-3,0,20); s0=s.sol(ts)[1]; m=(t>0)&(t<.95*ta); ex=np.array([V(s.sol(q+ts)[0]) for q in t[m]]); es=s.sol(t[m]+ts)[1]-s0
    # the runaway turns a time shift of a fraction of a step into a large difference of V at equal time, so V is compared at equal slip and the shift given apart
    T=np.linspace(ts,ts+ta,400000); y=s.sol(T); S=y[1]-y[1][0]; ps=np.interp(sl[m],S,y[0]); tx=np.interp(sl[m],S,T)-ts; ev=v[m]/np.array([V(p) for p in ps])-1; sh=t[m]-tx
    dtm=t[0]/d[0,5]; q=np.abs(ev).max(); u=np.abs(sh).max()/dtm
    print('%-18s %4d steps before the end waves (%.2f s), V to %.3f m/s: V at equal slip within %.1f percent, time within %.2f smallest steps, slip at the end %.6f m, error %.1e'%(name,m.sum(),ta,v[m].max(),100*q,u,es[-1],sl[m][-1]/es[-1]-1),flush=True)
    return q,u,abs(sl[m][-1]/es[-1]-1)
def run_b0(name):
    os.makedirs(name,exist_ok=True); h,n=100.,200; x=(np.arange(n)+.5)*h; Vc=2e-3; t0=a*sig*np.arcsinh(Vc/2/v0*np.exp(f0/a))
    open(name+'/geom.in','w').writelines('%.9e 0 0 90 90 %.6e 0 0\n'%(q,h/2) for q in x)
    open(name+'/rsf.dat','w').write('%.6f 0.0\n'%a*n); open(name+'/ic.in','w').write('%.10e %.10e\n'%(t0,Vc)*n)
    c='%s -geom_file geom.in -rsf_file rsf.dat -rsf_ic_file ic.in -dc %g -sigma_init %g -v0 %g -f0 %g -vpl 1e-12 -shear_modulus %g -s_wave_speed %g -full_space 1 -rtol 1e-9 -stop_time_yr 1e-7 -track_events 1 -vel_event 1e-3 -fd_mode 1 -fd_stations %d'%(B,dc,sig,v0,f0,mu,cs,n//2)
    r=subprocess.run(c.split(),cwd=name,capture_output=True,text=True); open(name+'/run.log','w').write(r.stdout+r.stderr)
    d=np.loadtxt(name+'/fd_phase_1_st%d.dat'%(n//2)); v=np.abs(d[:,2]); m=d[:,0]<n*h/2/cp*.95; e=np.abs(v[m]/v[0]-1).max() if m.sum() else np.nan
    print('b = 0: %d steps, V %.4e to %.4e m/s, largest change %.1e'%(m.sum(),v[0],v[m][-1],e)); return e
if len(sys.argv)<3:
    e=run('in_h100','in',100,96e3); e0=run_b0('b0'); ok=e[0]<.12 and e[1]<1. and e[2]<2e-3 and e0<1e-2
    print('test_fd_uniform: %s (V at equal slip within %.1f percent of the exact solution, b = 0 %.0e)'%('PASS' if ok else 'FAIL',100*e[0],e0)); sys.exit(not ok)
for mode in ('anti','in'):
    for h,L in ((200,96e3),(100,96e3),(50,96e3)): run('%s_h%d'%(mode,h),mode,h,L)
    run(mode+'_h100_nl0',mode,100,96e3,'-fd_nl 0'); run(mode+'_h100_xi0.05',mode,100,96e3,'-fd_xi 0.05'); run(mode+'_h100_kmax1',mode,100,96e3,'-fd_kmax 1')
