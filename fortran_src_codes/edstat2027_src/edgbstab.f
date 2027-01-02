c
c	First implemented in Potsdam, Feb, 1999
c	Original Bessel table: Potsdam, Nov, 2001, by R. Wang
c
        subroutine edgbstab(m)
c       Expand the Bessel equation at t=i/4. The coefficient of
c       (x-t)^j gives b(j+2) from the previous four coefficients.
        implicit none
        include 'edgglobal.h'
        integer m,i,j
        double precision b(0:10,8:maxbess),c(-2:10),t,tt
        common /bessels/ b
c       Avoid cancellation in the recurrence near the origin.
c       edgwvint uses intrinsic functions directly below x=2.
        c(-2)=0.d0
        c(-1)=0.d0
        do i=8,maxbess
          t=0.25d0*i
          tt=t*t
          c(0)=bessel_jn(m,t)
          c(1)=m*c(0)/t-bessel_jn(m+1,t)
          do j=0,8
            c(j+2)=-((j+1)*(2*j+1)*t*c(j+1)
     &             +(tt+j*j-m*m)*c(j)+2.d0*t*c(j-1)+c(j-2))
     &             /(tt*(j+1)*(j+2))
          enddo
          b(:,i)=c(0:10)
        enddo
        return
        end
