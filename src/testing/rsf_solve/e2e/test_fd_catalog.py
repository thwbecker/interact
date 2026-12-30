#!/usr/bin/env python3
"""rsf_solve: event catalog (-rsf_catalog) and rupture times (-rsf_rupture_time) with dynamic phases (-fd_mode 1), and the settings a dynamic phase does not follow.
30 km in-plane fault in a whole space, 16 km velocity weakening, 200 m elements, two events (as test_fd_sequence.sh, coarser). The catalog rows are checked against
fd_phase_*_slip.dat (slip and peak slip rate of every element in the phase) and rsf_events.dat; the same from a start state above the switch rate, and after a
restart; the refused settings must stop with a message.
usage: test_fd_catalog.py path/to/rsf_solve [MPI launch command, e.g. "mpirun -np 3"]"""
import sys,os,subprocess,shutil,warnings,numpy as np; warnings.filterwarnings('ignore')
exe=os.path.abspath(sys.argv[1]); mpi=sys.argv[2].split() if len(sys.argv)>2 else []; top='fd_checks/tests/fd_catalog'; os.makedirs(top,exist_ok=True); os.chdir(top); bad=0; ST=(25,40,95,110,130)
dx=200.; n=150; x=-15e3+(np.arange(n)+.5)*dx; a=np.where(abs(x)<8e3,.010,.020); V0=1e-6; f0=.6; Vpl=1e-9; sig=50e6; psi=f0+.015*np.log(V0/Vpl); vi=Vpl*np.where(abs(x)<2e3,1.5,1.); tau=a*sig*np.arcsinh(vi/(2*V0)*np.exp(psi/a))
open('geom.in','w').write(''.join('%.6e 0 0 90 90 %.6e 0 0\n'%(q,dx/2) for q in x)); np.savetxt('rsf.dat',np.c_[a,np.full(n,.015)],fmt='%.6f'); np.savetxt('ic.in',np.c_[tau,vi],fmt='%.8e')
np.savetxt('law.in',np.full(n,1),fmt='%d'); v2=np.where(abs(x)<2e3,.05,1e-9); np.savetxt('ic2.in',np.c_[a*sig*np.arcsinh(v2/(2*V0)*np.exp((f0+.015*np.log(V0/np.where(abs(x)<2e3,1e-8,1e-9)))/a)),v2],fmt='%.8e')
B='-rsf_file ../rsf.dat -geom_file ../geom.in -dc 0.016 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -vpl 1e-9 -shear_modulus 3.24e10 -s_wave_speed 3464 -full_space 1 -rtol 1e-6 -vel_event 1e-3 -dt_monitor_yr 50 -fd_mode 1 -rsf_catalog 1 -rsf_rupture_time 1'.split()+['-fd_stations',','.join(map(str,ST))]
def run(d,*o):
    shutil.rmtree(d,ignore_errors=True); os.makedirs(d); q=subprocess.run(mpi+[exe]+B+list(o),cwd=d,capture_output=True,text=True); open(d+'/run.log','w').write(q.stdout+q.stderr); return q.returncode,q.stdout+q.stderr
def ck(name,ok,txt=''):
    global bad
    bad+=not ok; print('%-6s%s %s'%('ok' if ok else 'WRONG',name,txt))
def row(d):
    try: c=np.loadtxt(d+'/rsf_catalog.dat',ndmin=2)
    except (OSError,ValueError): c=np.zeros((0,13))
    return c
def compare(d,t0,nev):
    c=row(d); ck(d+': catalog rows',len(c)==nev,'(%d)'%len(c)); E=np.array([l.split()[:3] for l in open(d+'/rsf_events.dat') if l[0]!='#'],float)
    if len(c)!=nev or len(E)!=2*nev-t0: ck(d+': rows of rsf_events.dat',False,'(%d)'%len(E)); return
    for k in range(nev): one(d,c[k],k+1,E[max(2*k-t0,0):2*k+2-t0],t0)
    r=np.loadtxt(d+'/fd_phase_1_slip.dat')[:,5]>=1e-3
    z=np.genfromtxt(d+'/rsf_rupture_time.dat'); t=z[:,4]; ck(d+': rupture times, elements',((t>=0)==r).all() and (z[:,5]==r).all())
    # first time above the threshold in each element's own series of the phase. The file counts from the first element of all to pass it, the series from the start of the phase: one shift for all, below 1 s
    ref=[]
    for k in ST: q=np.loadtxt(d+'/fd_phase_1_st%d.dat'%k); w=np.nonzero(abs(q[:,2])>=1e-3)[0]; ref.append(q[w[0],0] if len(w) else -1.)
    ref=np.array(ref); m=t[list(ST)]; on=ref>=0; sh=(ref-m)[on]; ck(d+': rupture times of elements '+','.join(map(str,ST)),((m>=0)==on).all() and on.sum()>=3 and np.ptp(sh)<.02 and 0<=sh.min()+1e-3 and sh.max()<1,'shift %.3f to %.3f s'%(sh.min(),sh.max()))
def one(d,c,k,e,t0):
    p=np.loadtxt(d+'/fd_phase_%d_slip.dat'%k); r=p[:,5]>=1e-3; d+=' event %d'%k
    ck(d+': elements that ruptured',int(c[4])==r.sum(),'%d %d'%(c[4],r.sum())); ck(d+': peak slip rate',abs(c[10]/p[:,5].max()-1)<1e-5,'%.4f %.4f'%(c[10],p[:,5].max()))
    ck(d+': mean and largest slip',abs(c[6]/abs(p[r,2]).mean()-1)<1e-3 and abs(c[7]/abs(p[r,2]).max()-1)<1e-3,'%.4f %.4f, %.4f %.4f m'%(c[6],abs(p[r,2]).mean(),c[7],abs(p[r,2]).max()))
    ck(d+': arrest time',len(e)>0 and e[-1,2]==-1 and abs(c[2]-e[-1,1])*3.15576e7<1e-1 and (t0 or abs(c[1]-e[0,1])*3.15576e7<1e-1),'%.8f'%c[2])
r,_=run('a','-rsf_ic_file','../ic.in','-stop_time_yr','90'); ck('a: run',r==0); compare('a',False,2)
r,_=run('seeded','-rsf_ic_file','../ic2.in','-stop_time_yr','1'); ck('seeded: run',r==0); compare('seeded',True,1)
# stop between the events and restart: the phase files go on with the next number (checkpoint, slot 12), the first phase's stay
r,_=run('restart','-rsf_ic_file','../ic.in','-stop_time_yr','40','-rsf_checkpoint','100000'); ck('restart: first part',r==0); f1=open('restart/fd_phase_1_slip.dat').read()
q=subprocess.run(mpi+[exe]+B+'-rsf_ic_file ../ic.in -stop_time_yr 90 -rsf_restart rsf_checkpoint.bin'.split(),cwd='restart',capture_output=True,text=True); open('restart/run2.log','w').write(q.stdout+q.stderr)
ck('restart: second part',q.returncode==0); ck('restart: files of phase 1 kept',open('restart/fd_phase_1_slip.dat').read()==f1); u,v=[np.loadtxt(k+'/fd_phase_2_slip.dat')[:,2] if os.path.exists(k+'/fd_phase_2_slip.dat') else np.zeros(n) for k in ('a','restart')]
ck('restart: phase 2 as without the stop',abs(v).max()>.1 and abs(u-v).max()<1e-2*abs(u).max(),'largest difference %.1e of %.3f m'%(abs(u-v).max(),abs(u).max()))
for o,w in (('-rd_fac 0.5','-rd_fac'),('-limit_sigma 1 -calc_sigma_dot 1','-limit_sigma'),('-fd_lmax 100','-fd_lmax'),('-use_hmatrix 4','-use_hmatrix'),('-fd_stations 150','-fd_stations'),('-state_law_file ../law.in','-state_law_file')):
    r,s=run('refused','-rsf_ic_file','../ic.in','-stop_time_yr','1',*o.split()); ck('refused: '+o,r!=0 and any(w in l and 'ERROR' in l for l in s.split('\n')))
print('test_fd_catalog: '+('PASS' if not bad else 'FAIL (%d)'%bad)); sys.exit(bad>0)
