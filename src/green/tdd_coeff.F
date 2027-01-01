#ifdef USE_DOUBLE_PRECISION
#include "precision_double.h"
#else
#include "precision_single.h"
#endif
#include "fortran_constants.h"
c
c       this subroutine calculates the stresses and displacemnts
c       in a plane or half-plane given constant slip on a segment
c       it is an implementation of crouch & starfields (5.4 and 7.4)
c       formulae and based on their original fortran code "tdd"
c       the original of this code came from Yuri Fialko in 03/03
c
c       WARNING: normal motion sign convention here is different
c       from the one in interact. we will flip the sign in eval_2dsegment
c
c
c       changes by Thorsten Becker:
c
c       - the atan problem of the f3 function (see C&S, p. 51)
c         is dealt with differently
c       
c       part of interact, (C) Thorsten Becker; see README.md and COPYRIGHT
c
c       input: 
c
c       cx, cy: center of segment 
c       x, y: observational point
c       cosb, sinb: cos and sin of angle beta betwenn x axis and local
c                   x (strike) axis
c       a: half-length
c       ihalf: while-plane: 0 half-plane: 1
c
c       pr: poisson ration nu
c       pr1: (1 - 2 pr) 
c       pr2: 2(1 - pr)
c       con: 1. / (4. * pi * (1. - pr))
c       cons = e/(1. + pr) (this is 2 \mu)
c       chi = 3. - 4. * pr
c
c       the routine returns the stresses sxx, sxy, and syy
c       as well as displacements ux, uy for strike and normal
c       components
c
c
      subroutine tdd_coeff(x,y,cx,cy,a,cosb,sinb,ihalf,
     &                       pr,pr1,pr2,con,cons,chi,
     &                       sxxs,sxxn,syys,syyn,sxys,sxyn,
     &                       uxs,uxn,uys,uyn,iret)
c
      implicit C_PREC(a-h,o-z)
      implicit integer(i-n)
      real*8 cosb,sinb
c       pr (Poisson's ratio) is used only through pr1 and pr2, which the
c       callers compute from it; it stays in the argument list for them
      prunused = pr

      cos2b = cosb * cosb - sinb * sinb
      sin2b = 2.0d0 * sinb * cosb
      cosb2 = cosb * cosb
      sinb2 = sinb * sinb

c       \bar{x} and \bar{y} (eq. 7.4.2)
      xb =  (x - cx) * cosb + (y - cy) * sinb
      yb = -(x - cx) * sinb + (y - cy) * cosb
c
      xbpa = xb + a
      xbma = xb - a
c
      r1s = (xbma) * (xbma) + yb * yb
      r2s = (xbpa) * (xbpa) + yb * yb
c
c       check for NaN
c
      if((abs(r1s).le.EPS_COMP_PREC_FOR_NAN_TDD).or.
     &      (abs(r2s).le.EPS_COMP_PREC_FOR_NAN_TDD))then
         iret=1
      else
         iret=0
      endif
      if(iret.eq.0)then
c
c       do calculation only for non-Nan quantities 
c       
         call det_ffac(xb,yb,a,xbma,xbpa,r1s,r2s,con,
     &                 fb2,fb4,fb5,fb6,fb7,fb8,fb9)
         call det_atan_f3(xbpa,xbma,xb,yb,a,con,fb3)
c
c       the `actual' displacements and stresses
c       
         uxs = -pr1*sinb*fb2+pr2*cosb*fb3+yb*(sinb*fb4-cosb*fb5)
         uxn = -pr1*cosb*fb2-pr2*sinb*fb3-yb*(cosb*fb4+sinb*fb5)

         uys =  pr1*cosb*fb2+pr2*sinb*fb3-yb*(cosb*fb4+sinb*fb5)
         uyn = -pr1*sinb*fb2+pr2*cosb*fb3-yb*(sinb*fb4-cosb*fb5)
c       
         sxxs = cons*(2.0d0*cosb2*fb4+sin2b*fb5+yb*
     &           (cos2b*fb6-sin2b*fb7))
         sxxn = cons*(-fb5+yb*(sin2b*fb6+cos2b*fb7))

         syys = cons*(2.0d0*sinb2*fb4-sin2b*fb5-yb*
     &            (cos2b*fb6-sin2b*fb7))
         syyn = cons*(-fb5-yb*(sin2b*fb6+cos2b*fb7))

         sxys = cons*(sin2b*fb4-cos2b*fb5+yb*(sin2b*fb6+cos2b*fb7))
         sxyn = cons*(-yb*(cos2b*fb6-sin2b*fb7))

c       
c       Now for the image plus surface part in case this is a half-plane
c       
         if (ihalf .eq. 1) then
            sin3b = sin2b*cosb + cos2b*sinb
            cos3b = cos2b*cosb - sin2b*sinb
            sin4b = 2*sin2b*cos2b
            cos4b = cos2b**2 - sin2b**2
c
c       new coordinate transformat (eq. 7.4.6)
c      
            xbp = (x - cx) * cosb - (y + cy) * sinb
            ybp = (x - cx) * sinb + (y + cy) * cosb
c       
            xbppa = xbp + a
            xbpma = xbp - a
c
            r1sp = (xbpma) * (xbpma) + ybp * ybp
            r2sp = (xbppa) * (xbppa) + ybp * ybp
            if((abs(r1sp).le.EPS_COMP_PREC_FOR_NAN_TDD).or.
     1           (abs(r2sp).le.EPS_COMP_PREC_FOR_NAN_TDD))then
         iret=1
            endif
            if(iret.eq.0)then
         call det_ffac(xbp,ybp,a,xbpma,xbppa,r1sp,r2sp,con,
     &                 fbp2,fbp4,fbp5,fbp6,fbp7,fbp8,fbp9)
         call det_atan_f3(xbppa,xbpma,xbp,ybp,a,con,fbp3)


         uxpds = pr1*sinb*fbp2-pr2*cosb*fbp3+
     1          (chi*(y*sin2b-yb*sinb)+2.0d0*y*sin2b)*fbp4+
     2          (chi*(y*cos2b-yb*cosb)-y*(1.0d0-2.0d0*cos2b))*fbp5+
     3          2.0d0*y*(y*sin3b-yb*sin2b)*fbp6-
     4          2.0d0*y*(y*cos3b-yb*cos2b)*fbp7

         uxpdn = pr1*cosb*fbp2+pr2*sinb*fbp3-
     1          (chi*(y*cos2b-yb*cosb)-y)*fbp4+ 
     2          chi*(y*sin2b-yb*sinb)*fbp5-
     3          2.0d0*y*(y*cos3b-yb*cos2b)*fbp6-
     4          2.0d0*y*(y*sin3b-yb*sin2b)*fbp7

         uypds = -pr1*cosb*fbp2-pr2*sinb*fbp3-
     1          (chi*(y*cos2b-yb*cosb)+y*(1.0d0-2.0d0*cos2b))*fbp4+ 
     2          (chi*(y*sin2b-yb*sinb)-2.0d0*y*sin2b)*fbp5+
     3          2.0d0*y*(y*cos3b-yb*cos2b)*fbp6+
     4          2.0d0*y*(y*sin3b-yb*sin2b)*fbp7
         uypdn = pr1*sinb*fbp2-pr2*cosb*fbp3-
     1          chi*(y*sin2b-yb*sinb)*fbp4-
     2          (chi*(y*cos2b-yb*cosb)+y)*fbp5+
     3          2.0d0*y*(y*sin3b-yb*sin2b)*fbp6-
     4          2.0d0*y*(y*cos3b-yb*cos2b)*fbp7
c
         sxxpds = cons*(fbp4-3.0d0*(cos2b*fbp4-sin2b*fbp5)+
     1                 (2.0d0*y*(cosb-3.d0*cos3b)+3.0d0*yb*cos2b)*fbp6+
     2                 (2.0d0*y*(sinb-3.d0*sin3b)+3.0d0*yb*sin2b)*fbp7-
     3          2.0d0*y*(y*cos4b-yb*cos3b)*fbp8-
     4                 2.0d0*y*(y*sin4b-yb*sin3b)*fbp9)
         sxxpdn = cons*(fbp5+
     1                 (2.0d0*y*(sinb-2.0d0*sin3b)+3.0d0*yb*sin2b)*fbp6-
     2                 (2.0d0*y*(cosb-2.0d0*cos3b)+3.0d0*yb*cos2b)*fbp7-
     3          2.0d0*y*(y*sin4b-yb*sin3b)*fbp8+
     4          2.0d0*y*(y*cos4b-yb*cos3b)*fbp9)

         syypds = cons*(fbp4-(cos2b*fbp4-sin2b*fbp5)-
     1                 (4.0d0*y*sinb*sin2b-yb*cos2b)*fbp6+
     2                 (4.0d0*y*sinb*cos2b+yb*sin2b)*fbp7+
     3          2.0d0*y*(y*cos4b-yb*cos3b)*fbp8+
     4                 2.0d0*y*(y*sin4b-yb*sin3b)*fbp9)
         syypdn = cons*(fbp5-
     1                 (2.0d0*y*sinb-yb*sin2b)*fbp6+
     2                 (2.0d0*y*cosb-yb*cos2b)*fbp7+
     3          2.0d0*y*(y*sin4b-yb*sin3b)*fbp8-
     4                  2.0d0*y*(y*cos4b-yb*cos3b)*fbp9)

         sxypds = cons*(sin2b*fbp4+cos2b*fbp5+
     1                 (2.0d0*y*sinb*(1.0d0+4.0d0*cos2b)-yb*sin2b)*fbp6+
     2                 (2.0d0*y*cosb*(3.0d0-4.0d0*cos2b)+yb*cos2b)*fbp7+
     3          2.0d0*y*(y*sin4b-yb*sin3b)*fbp8-
     4                  2.0d0*y*(y*cos4b-yb*cos3b)*fbp9)
         sxypdn = cons*(
     1                 (4.0d0*y*sinb*sin2b+yb*cos2b)*fbp6-
     2                 (4.0d0*y*sinb*cos2b-yb*sin2b)*fbp7-
     3          2.0d0*y*(y*cos4b-yb*cos3b)*fbp8-
     4                  2.0d0*y*(y*sin4b-yb*sin3b)*fbp9)
c
c       add to actual displacements
c       
         uxs = uxs + uxpds
         uxn = uxn + uxpdn

         uys = uys + uypds
         uyn = uyn + uypdn
c       
         sxxs = sxxs + sxxpds
         sxxn = sxxn + sxxpdn

         syys = syys + syypds
         syyn = syyn + syypdn

         sxys = sxys + sxypds
         sxyn = sxyn + sxypdn
            endif ! end half-plane non-NaN
         endif ! end half-plane
      endif ! end non-NaN

      return
      end
c
c       f2 and f4 to f9 functions of C&S (5.4 and 7.4)
c
c       those are differences between the contributions of the two
c       tips, which nearly cancel for distant points. here, the
c       difference is taken analytically, which leaves products. with
c       z = x + i y and P = (z-a)(z+a)
c
c         f5 - i f4 = con 2 a / P
c         f6 - i f7 = con 4 a z / P^2
c         f9 + i f8 = con 4 a (3 z^2 + a^2) / P^3
c
c       see also get_2dseg_ffac in eval_2dsegment.c
c
c       input:
c
c       x, y: local coordinates, a: half-length
c       xma, xpa: x - a and x + a
c       r1s, r2s: squared distances from the tips at a and -a
c
      subroutine det_ffac(x,y,a,xma,xpa,r1s,r2s,con,
     &                    f2,f4,f5,f6,f7,f8,f9)
      implicit C_PREC(a-h,o-z)
      implicit integer(i-n)
c       log(r1s/r2s)/2, where r2s - r1s = 4 a x
      q = 4.0d0*a*x/(r1s + r2s)
      if (abs(q).lt.0.5d0) then
         f2 = -con * atanh(q)
      else
         f2 = con * 0.5d0 * (log(r1s) - log(r2s))
      endif
c       1/P = pre + i pim
      pre =  (xma*xpa - y*y)/r1s/r2s
      pim = -2.0d0*x*y/r1s/r2s
      f4 = -2.0d0*a*con * pim
      f5 =  2.0d0*a*con * pre
c       z/P^2 = sr + i si
      tr = pre*pre - pim*pim
      ti = 2.0d0*pre*pim
      sr = x*tr - y*ti
      si = x*ti + y*tr
      f6 =  4.0d0*a*con * sr
      f7 = -4.0d0*a*con * si
c       (3 z^2 + a^2)/P^3 = 3 (z/P^2) (z/P) + a^2/P^3
      vr = x*pre - y*pim
      vi = x*pim + y*pre
      f8 = 4.0d0*a*con * (3.0d0*(sr*vi + si*vr) + a*a*(tr*pim + ti*pre))
      f9 = 4.0d0*a*con * (3.0d0*(sr*vr - si*vi) + a*a*(tr*pre - ti*pim))

      return
      end
c
c       deal with special cases for f3 function
c       
c
      subroutine det_atan_f3(xpa,xma,x,y,a,con,f3)
      implicit C_PREC(a-h,o-z)
      implicit integer(i-n)
      data pi/FORTRAN_PI/


      if (abs(y).le.EPS_COMP_PREC_FOR_NAN_TDD) then
         if (abs(x).lt.a) then
            if(y.ge.0)then
         f3 = con * pi
            else
         f3 = -con * pi
            endif
         else
            f3 = 0.0d0
         endif
      else
         f3 = -con * (atan(xpa/y) - atan(xma/y))
      endif


      return
      end
