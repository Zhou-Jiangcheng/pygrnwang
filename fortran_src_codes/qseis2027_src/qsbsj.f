      subroutine qsbsj(x,bj)
      implicit none
c     J_m(k*r) for a single argument, without geometric spreading.
c     Use the same recurrence in the cache and above its cutoff.
      real*8 x,bj(-1:3),bessj0,bessj1,bessj
c
      bj(0)=bessj0(x)
      bj(1)=bessj1(x)
      if(x.gt.2.d0)then
        bj(2)=bj(1)*2.d0/x-bj(0)
      else
        bj(2)=bessj(2,x)
      endif
      if(x.gt.3.d0)then
        bj(3)=bj(2)*4.d0/x-bj(1)
      else
        bj(3)=bessj(3,x)
      endif
      bj(-1)=-bj(1)
      return
      end