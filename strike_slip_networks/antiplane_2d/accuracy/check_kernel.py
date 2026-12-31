"""check_kernel.py: diagonal and row sums of the kernels of setups.py, and the half-space against a mirrored whole-space fault (rounding error expected)"""
import numpy as np

from setups import G, NAMES, Setup

for n in NAMES:
    s=Setup(n,22); K=s.kernel(); print(n,s.n,s.weak.sum(),"diag %.4e expected %.4e"%(K[-1,-1],-2*G/np.pi/s.h), "sum top row %.4e  bottom %.4e"%(K[0].sum(),K[-1].sum()))
s=Setup("one",22);K=s.kernel();m=np.arange(2*s.n)+.5; z=(m-s.n)*s.h
P=G/2/np.pi*(1/(z[:,None]-z[None]-s.h/2)-1/(z[:,None]-z[None]+s.h/2)); u=np.random.rand(s.n); uu=np.r_[u[::-1],u]
print("half space vs mirrored whole space:",np.abs((P@uu)[s.n:]-K@u).max()/np.abs(K@u).max())
