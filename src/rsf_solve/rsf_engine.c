#include "interact.h"
#include "properties.h"
#ifdef USE_PETSC
#include "petsc_prototypes.h"
#include "rsf.h"




/* 
   compute the sliding velocity from tau, sigma, and state

   v = 2 v0 exp(-state/a) sinh(tau/(sigma a))

   and a bunch of helper factors to be reused
   mu = tau/sigma
   scaled_tau = mu/a
   exp_fac = exp(-state/a) 
 */
PetscReal vel_from_rsf(PetscReal tau, PetscReal sigma, PetscReal state, PetscReal a,PetscReal v0,
		       PetscReal *mu, PetscReal *scaled_tau, PetscReal *exp_fac, 
		       struct med *medium)
{
  PetscReal vel;
  *mu = tau/sigma;
  *scaled_tau = (*mu)/a;
  *exp_fac = exp(-state/a);
  vel =  2.*v0 * (*exp_fac) * PetscSinhReal(*scaled_tau);
  return vel;
}



/*
   shared state evolution rate S = d psi/dt for global patch i, given
   psi and the SIGNED velocity vin, with the same expressions, guards,
   and floors as previously inlined in rsf_ODE_RHSFunction (see the
   long comment there for the laws and references).  If dSdpsi/dSdvabs
   are non-NULL, also return the partial derivatives of S with respect
   to psi (at fixed |v|) and with respect to |v| (at fixed psi); the
   floored-velocity branches return dSdvabs = 0 there, consistent with
   the floor.
*/
PetscReal rsf_state_rate(PetscInt i, PetscReal psi, PetscReal vin,
			 struct interact_ctx *par,
			 PetscReal *dSdpsi, PetscReal *dSdvabs)
{
  PetscReal b,D;
  struct rsf_vars *rsf;
  rsf = par->medium->rsf;
  b = par->fault[i].mu_db;
  /* fixed or variable D_c? */
  D = (rsf->dc_vec)?(rsf->dc_vec[i]):(rsf->dc);
  return rsf_state_rate_bd(psi,vin,b,D,(rsf->law_vec)?(rsf->law_vec[i]):(rsf->state_law),rsf,dSdpsi,dSdvabs);
}
/*
   the state laws for a state contribution psi = f0 + b ln(v0 theta/D)
   with given b, D and evolution law; used for the (first) state variable through
   rsf_state_rate above and for the second state variable with b2, dc2
*/
PetscReal rsf_state_rate_bd(PetscReal psi, PetscReal vin, PetscReal b, PetscReal D, PetscInt law,
			    struct rsf_vars *rsf, PetscReal *dSdpsi, PetscReal *dSdvabs)
{
  PetscReal S,vabs,psi_ss,epsi,omega,gate,lomega;
  PetscBool floored = PETSC_FALSE;
  if(b == 0.0){			/* b == 0 guard as in HBI */
    if(dSdpsi)
      *dSdpsi = 0.0;
    if(dSdvabs)
      *dSdvabs = 0.0;
    return 0.0;
  }
  switch(law){
  case RSF_AGING_LAW:			/* Dieterich aging  law */
    epsi = exp((rsf->f0 - psi)/b); /* exp((f0-psi)/b), NOT the epsi above */
    S = (b/D) * (rsf->v0 * epsi - fabs(vin));
    if(dSdpsi)
      *dSdpsi = -(rsf->v0/D) * epsi;
    if(dSdvabs)
      *dSdvabs = -b/D;
    break;
  case RSF_SLIP_LAW:		/* Ruina slip law */
    vabs = fabs(vin);
    if(vabs < rsf->vmin_state){
      vabs = rsf->vmin_state;floored = PETSC_TRUE;
    }
    psi_ss = rsf->f0 - b * PetscLogReal(vabs/rsf->v0);
    S = -(vabs/D) * (psi - psi_ss);
    if(dSdpsi)
      *dSdpsi = -vabs/D;
    if(dSdvabs)
      *dSdvabs = (floored)?(0.0):(-(psi - psi_ss)/D - b/D);
    break;
  case RSF_PRZ_LAW:
    vabs = fabs(vin);
    epsi  = exp((psi - rsf->f0)/b); /* exp((psi-f0)/b) */
    S = (b/(2.0*D)) * (rsf->v0/epsi - (vabs*vabs/rsf->v0)*epsi);
    if(dSdpsi)
      *dSdpsi = -(1.0/(2.0*D)) * (rsf->v0/epsi + (vabs*vabs/rsf->v0)*epsi);
    if(dSdvabs)
      *dSdvabs = -(b/D) * (vabs/rsf->v0) * epsi;
    break;
  case RSF_SATO_LAW:
  case RSF_KT_LAW:
    vabs = fabs(vin);
    if(vabs < rsf->vmin_state){
      vabs = rsf->vmin_state;floored = PETSC_TRUE;
    }
    epsi  = exp((psi - rsf->f0)/b);       /* exp((psi-f0)/b)   */
    omega = (vabs/rsf->v0) * epsi;		   /* Omega = |v| th/dc */
    gate  = (law == RSF_SATO_LAW)?
      (exp(-omega/rsf->sato_beta)):
      (exp(-vabs/rsf->kt_vc));
    lomega = PetscLogReal(vabs/rsf->v0) + (psi - rsf->f0)/b;  /* ln Omega */
    S = (b/D) * ((rsf->v0/epsi)*gate - vabs*lomega);
    if(dSdpsi){
      /* d/dpsi[(v0/epsi) gate] = (v0/epsi)(dgate/dpsi - gate/b);
	 Sato: dgate/dpsi = -gate omega/(b sato_beta); KT: 0 */
      *dSdpsi = (b/D) * ((rsf->v0/epsi) *
			 (((law == RSF_SATO_LAW)?
			   (-gate*omega/(b*rsf->sato_beta)):(0.0)) - gate/b)
			 - vabs/b);
    }
    if(dSdvabs){
      if(floored)
	*dSdvabs = 0.0;
      else
	*dSdvabs = (b/D) * ((rsf->v0/epsi) *
			    ((law == RSF_SATO_LAW)?
			     (-gate*epsi/(rsf->v0*rsf->sato_beta)):
			     (-gate/rsf->kt_vc))
			    - lomega - 1.0);
    }
    break;
   

  default:
    fprintf(stderr,"rsf_state_rate: state law %i undefined\n",(int)law);
    exit(-1);
  }

  return S;
}
/*
   fill rsf->vel from the state vector X and apply the interaction
   matvec(s) into rsf->tau_dot (and rsf->sigma_dot if enabled); shared
   between the monolithic RHS and the IMEX explicit RHS.  Includes the
   layout consistency check formerly at the top of rsf_ODE_RHSFunction.
*/
PetscErrorCode rsf_compute_vel_and_stressing(Vec X, PetscReal time, struct interact_ctx *par)
{
  PetscScalar *vel,mu,scaled_tau,exp_fac;
  const PetscScalar *x;
  struct med *medium;struct flt *fault;
  PetscInt i,j,k,ln;
  struct rsf_vars *rsf;
  PetscFunctionBeginUser;
  medium = par->medium;fault = par->fault;rsf = medium->rsf;
  PetscCall(VecGetLocalSize(X, &ln));
  if(ln != rsf->dim*medium->rn){
    fprintf(stderr,"rsf_compute_vel_and_stressing: layout mismatch, local %i vs %i x %i\n",
	    (int)ln,rsf->dim,(int)medium->rn);
    exit(-1);
  }
  PetscCall(VecGetArrayRead(X,&x));
  PetscCall(VecGetArray(rsf->vel,&vel));
  /* i global patch, j local x offset, k local patch */
  for (i = medium->rs, j=0, k=0; i < medium->re; i++, j+=rsf->dim, k++) {
    /* local x layout: state = x[j], tau = x[j+1], sigma = x[j+2], slip = x[j+3] */
    vel[k] = vel_from_rsf(x[j+1],x[j+2],x[j],fault[i].mu_sa,rsf->v0,
			  &mu, &scaled_tau, &exp_fac, medium);
  }
  PetscCall(VecRestoreArray(rsf->vel,&vel));
  PetscCall(VecRestoreArrayRead(X,&x));
  /*
     stressing rates from all slipping faults, dense or H matrix;
     background backslip loading (sinc) is added by the caller
  */
  PetscCall(MatMult(medium->Is, rsf->vel, rsf->tau_dot));
  if(rsf->calc_sigma_dot && rsf->sigma_dot_interact)
    PetscCall(MatMult(medium->In, rsf->vel, rsf->sigma_dot));
  /* visco-elastic hereditary sink (no-op unless -ve_mode is active,
     see rsf_ve.c): tau_dot -= sum_p h_p(t0) e^(-(t-t0)/tau_p)/tau_p */
  PetscCall(rsf_ve_apply_sink(par,X,time));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* 
   compute time-derivatives for the state vector
   x = (psi1,tau1,sigma1,s1,psi2,tau2,sigma2,s2,....) of size medium->rsf->dim*n

   this implements the same ODE as HBI's derivs()/deriv() for the
   aging law without fluid pressure or viscous flow, see comments at
   top of file

   the local portion of X/F on each rank corresponds to patches
   [medium->rs, medium->re) of the interaction matrix row layout, by
   construction of x in the driver above
*/
PetscErrorCode rsf_ODE_RHSFunction(TS ts,PetscReal time,Vec X,Vec F,void *ptr)
{
  PetscScalar *f,cosh_fac,mu,scaled_tau,exp_fac,pre_fac;
  PetscScalar dvdtau,dvdsigma,dvdstate,sdot;
  const PetscScalar *x,*tau_dot,*sigma_dot,*velr;
  struct med *medium;struct flt *fault;
  PetscInt i,j,k;
  struct interact_ctx *par;
  struct rsf_vars *rsf;
  
  PetscFunctionBeginUser;
  par = (struct interact_ctx *)ptr;
  medium = par->medium;
  fault = par->fault;
  rsf = medium->rsf;
  
  /* layout consistency is checked inside rsf_compute_vel_and_stressing */
  PetscCall(rsf_compute_vel_and_stressing(X,time,par));
  PetscCall(VecGetArrayRead(X,&x));
  /* 
     compute derivatives 
  */
  /* unpack */
  PetscCall(VecGetArrayRead(rsf->vel,&velr));
  PetscCall(VecGetArrayRead(rsf->tau_dot,&tau_dot));
  if(rsf->calc_sigma_dot)
    PetscCall(VecGetArrayRead(rsf->sigma_dot,&sigma_dot));
  /*  */
  PetscCall(VecGetArray(F,&f));
  for (i = medium->rs, j=0, k=0; i < medium->re; i++, j+=rsf->dim, k++) {
    /* 
       state evolution, in the psi variable used throughout
       (implemented in rsf_state_rate above, shared with the IMEX path):

       aging law (state_law 1, default):
         d psi/dt = b/dc (v0 exp((f0-psi)/b) - |v|)

       slip law (state_law 2):
         d psi/dt = -(|v|/dc) (psi - psi_ss),  psi_ss = f0 - b ln(|v|/v0)

       PRZ law (state_law 3; Perrin, Rice and Zheng, 1995), in the normalization
       with Omega = |v| theta/dc and Omega_ss = 1:
         d theta/dt = 1/2 ( 1 - (|v| theta/dc)^2 )
       Substituting theta = (dc/v0) exp((psi-f0)/b) gives
         d psi/dt = b/(2 dc) ( v0 exp((f0-psi)/b) - v^2/v0 exp((psi-f0)/b) )

       All three laws share the steady state psi_ss = f0 - b ln(|v|/v0), i.e. the
       usual f_ss = f0 + (a-b) ln(|v|/v0), and all three have the same
       linearization about it (d theta/dt ~ -(Omega-1)), so they agree on linear
       stability and differ only away from steady state. Note that theta carries a
       constant-factor arbitrariness: PRZ is sometimes written
       d theta/dt = 1 - (|v| theta/(2 dc))^2, which is the same law under
       theta -> theta/2 but puts theta_ss at 2 dc/|v|, shifting psi_ss by b ln 2
       and making it NOT directly comparable to aging and slip at equal dc. The
       Omega_ss = 1 form above is used here so that all three laws are comparable.

       Sato-type law (state_law 4) and the Kato and Tullis composite law
       (state_law 5): both are the slip law plus the aging law's healing term
       gated so that healing only operates near stationary contact,
         d theta/dt = gate - Omega ln Omega,   Omega = |v| theta/dc
       with gate = exp(-Omega/sato_beta) for the Sato-type law and
       gate = exp(-|v|/kt_vc) for Kato and Tullis. In psi,
         d psi/dt = b/dc ( v0 exp((f0-psi)/b) gate - |v| ln Omega )
       whose second term is exactly the slip law. sato_beta and kt_vc are held
       fixed (see rsf_init.c). Steady state: the Sato gate is negligible at
       Omega ~ 1 so Omega_ss = 1 as for the other laws, whereas the Kato and
       Tullis gate does not vanish for |v| << kt_vc, which shifts psi_ss up by
       b W(1) = 0.567 b there (the composite law's known steady-state offset);
       see rsf_solve.md.

       |v| is used (not v) for the sinh regularization, which allows v < 0. In
       the slip law |v| is floored at vmin_state so ln(|v|/v0) stays finite as
       v -> 0 (where the slip law's d psi/dt -> 0 in any case).
    */
    /* state evolution rate; laws and derivatives implemented once in
       rsf_state_rate (shared with the IMEX path) */
    if(rsf->two_state){
      /* psi = psi1 + psi2 - f0, psi1 with b, dc and psi2 = x[j+4] with b2, dc2 */
      f[j+4] = rsf_state_rate_bd(x[j+4],velr[k],rsf->b2,rsf->dc2,rsf->state_law,rsf,NULL,NULL);
      f[j] = rsf_state_rate(i,x[j] - x[j+4] + rsf->f0,velr[k],par,NULL,NULL) + f[j+4];
    }else{
      f[j] = rsf_state_rate(i,x[j],velr[k],par,NULL,NULL);
    }
    /* 
       d sigma/dt, compression positive (In was scaled by -1)
    */
    if(rsf->calc_sigma_dot){
      if(rsf->sigma_dot_interact)
	sdot = sigma_dot[k] + fault[i].sinc[1];
      else
	sdot = fault[i].sinc[1];	/* loading rates only */
    }else{
      sdot = 0.;
    }
    if(rsf->limit_sigma){	/* HBI limitsigma behavior */
      if((x[j+2] < rsf->min_sigma)||(x[j+2] > rsf->max_sigma))
	sdot = 0.0;
    }
    /* normal-stress floor (-sigma_floor): no further decrease at or below it */
    if(rsf->calc_sigma_dot && (rsf->sigma_floor > 0.0) && (x[j+2] <= rsf->sigma_floor) && (sdot < 0.0))
      sdot = 0.0;
    f[j+2] = sdot;
    /* 
       d tau/dt from the quasi-dynamic strength = stress condition,
       rsf->shear_mod_over_2cs_si_for_damping  = G/(2cs) * rd_fac 
    */
    mu = x[j+1]/x[j+2];				/* tau/sigma */
    scaled_tau = mu/fault[i].mu_sa;				/* tau/(sigma a) */
    exp_fac = exp(-x[j]/fault[i].mu_sa);		/* exp(-psi/a) */
    pre_fac =  2.0*rsf->v0/(fault[i].mu_sa * x[j+2]);	/* 2v0/(a sigma) */
    cosh_fac  = PetscCoshReal(scaled_tau) * exp_fac;
    dvdtau   =   pre_fac * cosh_fac;
    dvdsigma =  -pre_fac * cosh_fac * mu;
    dvdstate = -velr[k]/fault[i].mu_sa;
    f[j+1]  = (tau_dot[k] + fault[i].sinc[0] 
	       - rsf->shear_mod_over_2cs_si_for_damping * (dvdsigma * f[j+2] + dvdstate * f[j]));
    f[j+1] /= (1.0 + rsf->shear_mod_over_2cs_si_for_damping * dvdtau);
    /* d slip/dt */
    f[j+3] = velr[k];
  }
  /*  */
  PetscCall(VecRestoreArrayRead(X,&x));
  PetscCall(VecRestoreArray(F,&f));
  PetscCall(VecRestoreArrayRead(rsf->vel,&velr));
  PetscCall(VecRestoreArrayRead(rsf->tau_dot,&tau_dot));
  if(rsf->calc_sigma_dot)
    PetscCall(VecRestoreArrayRead(rsf->sigma_dot,&sigma_dot));
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* 
   domain check: a stage/solution state is acceptable only if all
   entries are finite, normal stress is positive, and the friction
   arguments will not overflow exp/sinh; collective so that all ranks
   agree
*/
PetscErrorCode rsf_domain_check(TS ts,PetscReal time,Vec X,PetscBool *accept)
{
  const PetscScalar *x;
  struct med *medium;struct flt *fault;
  PetscInt i,j,lok,gok;
  const PetscReal arg_max = 600.; /* exp/sinh overflow guard */
  struct rsf_vars *rsf;

  PetscFunctionBeginUser;
  medium = rsf_par_static->medium;
  rsf = medium->rsf;
  fault = rsf_par_static->fault;

  lok = 1;
  PetscCall(VecGetArrayRead(X,&x));
  for (i = medium->rs, j=0; (i < medium->re) && lok; i++, j+=rsf->dim) {
    if((!PetscIsNormalReal(x[j+2])) || (x[j+2] <= 0.0)){lok = 0;break;} /* sigma */
    if(PetscIsInfOrNanReal(x[j]) || PetscIsInfOrNanReal(x[j+1]) || PetscIsInfOrNanReal(x[j+3])){lok = 0;break;}
    if(fabs(x[j+1]/(x[j+2]*fault[i].mu_sa)) > arg_max){lok = 0;break;} /* sinh(tau/(sigma a)) */
    if(fabs(x[j]/fault[i].mu_sa) > arg_max){lok = 0;break;}		  /* exp(-psi/a) */
    /* the exp(+-(f0-psi)/b) overflow test applies to the aging law and to PRZ,
       both of which exponentiate (psi-f0)/b; the slip law has no such term */
    if((((rsf->law_vec)?(rsf->law_vec[i]):(rsf->state_law)) != RSF_SLIP_LAW) && ( fault[i].mu_db != 0.0) &&
       (fabs((rsf->f0 - x[j])/ fault[i].mu_db) > arg_max)){lok = 0;break;} /* aging/PRZ exp */
    if(rsf->domain_check_vmax > 0.0){
      /* slip rate 2 v0 exp(-psi/a) sinh(|tau|/(sigma a)), in logs (no overflow) */
      PetscReal xa = fabs(x[j+1]/(x[j+2]*fault[i].mu_sa)), lsh = (xa > 20.0) ? (xa - log(2.0)) : log(sinh(xa) + 1e-300);
      if(log(2.0*rsf->v0) - x[j]/fault[i].mu_sa + lsh > log(rsf->domain_check_vmax)){lok = 0;break;}
    }
  }
  PetscCall(VecRestoreArrayRead(X,&x));
  PetscCallMPI(MPI_Allreduce(&lok,&gok,1,MPIU_INT,MPI_MIN,PETSC_COMM_WORLD));
  *accept = (gok)?(PETSC_TRUE):(PETSC_FALSE);
  /* rejection-storm guard.  Domain-check rejections do not count toward
     any PETSc rejection limit, so a step-size controller that keeps
     producing out-of-domain trial states can retry indefinitely
     (observed: about 2e5 rejected attempts per 1e2 accepted steps, for
     the 5dp explicit method at loose tolerances on the slider problem
     and for some IMEX configurations).  The reduced accept flag is
     identical on all ranks, so this counter and the error are
     collective.  A healthy rejection episode resolves within a few dt
     halvings; hitting the limit indicates a storm, and failing loudly
     beats grinding silently. */
  if(gok){
    rsf->domain_check_nreject = 0;
  }else{
    rsf->domain_check_nreject++;
    if(rsf->debug_domain && (rsf->domain_check_nreject == 1 || rsf->domain_check_nreject == 100)){   /* diagnosis only */
      PetscCall(VecGetArrayRead(X,&x));
      for (i = medium->rs, j=0; i < medium->re; i++, j+=rsf->dim){
        int why = 0;
        if((!PetscIsNormalReal(x[j+2])) || (x[j+2] <= 0.0)) why = 1;
        else if(PetscIsInfOrNanReal(x[j]) || PetscIsInfOrNanReal(x[j+1]) || PetscIsInfOrNanReal(x[j+3])) why = 2;
        else if(fabs(x[j+1]/(x[j+2]*fault[i].mu_sa)) > arg_max) why = 3;
        else if(fabs(x[j]/fault[i].mu_sa) > arg_max) why = 4;
        else if((((rsf->law_vec)?(rsf->law_vec[i]):(rsf->state_law)) != RSF_SLIP_LAW) && (fault[i].mu_db != 0.0) && (fabs((rsf->f0 - x[j])/fault[i].mu_db) > arg_max)) why = 5;
        if(why) PetscCall(PetscPrintf(PETSC_COMM_SELF,"rsf_domain_check (reject %d): patch %d reason %d: psi %g tau %g sigma %g slip %g a %g b %g\n",
                                       (int)rsf->domain_check_nreject,(int)i,why,(double)x[j],(double)x[j+1],(double)x[j+2],(double)x[j+3],(double)fault[i].mu_sa,(double)fault[i].mu_db));
      }
      PetscCall(VecRestoreArrayRead(X,&x));
    }
    if((rsf->domain_check_max_reject > 0) &&
       (rsf->domain_check_nreject >= rsf->domain_check_max_reject)){
      SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_CONV_FAILED,
	      "rsf_domain_check: %d consecutive out-of-domain trial steps at t = %g s: "
	      "this is a rejection storm, not a recoverable episode. "
	      "Try a tighter -rtol, a different -ts_rk_type (3bs has been the most robust), "
	      "or raise/disable the guard with -domain_check_max_reject (<= 0 disables).",
	      (int)rsf->domain_check_nreject,time);
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif
