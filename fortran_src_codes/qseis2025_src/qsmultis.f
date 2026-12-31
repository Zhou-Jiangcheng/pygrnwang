      subroutine qsmultis(grnexist,grns)
      implicit none
      logical*4 grnexist
      include 'qsglobal.h'
      complex*16 grns(nf,19,nr,7)
      logical transverse(19)
      data transverse/.false.,.false.,.true.,3*.false.,.true.,
     &  2*.false.,.true.,2*.false.,.true.,2*.false.,3*.true.,.false./
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     this program calculates convolution integral (summation)         c
c     of discrete sources to model the seismic ground motion of        c
c     an earthquake with arbitrary moment tensor distribution          c
c                                                                      c
c     The inputs are:                                                  c
c                                                                      c
c     1) Green's functions for surface movement (displacement          c
c        or velocity);                                                 c
c                                                                      c
c     2) source parameters including the source coordinates, the       c
c        strike, dip and rake angles as well as the released           c
c        energy (moment);                                              c
c                                                                      c
c     3) receiver parameters including the receiver coordinates.       c
c                                                                      c
c     The outputs are the surface motion at receiver sites.            c
c                                                                      c
c                                                                      c
c     ~~~~~~~~~~~~~~~~~~                                               c
c     Coordinate system:                                               c
c     ~~~~~~~~~~~~~~~~~~                                               c
c     cylindrical (z,r,t) with z = downward,                           c
c                t = azmuth angle from north;                          c
c                                                                      c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      integer*4 ir,lf,icmp,istp,unit,ifirst,ilast
      real*8 az1,az2
      real*8 weight(0:5)
      real*8 t(2*nfmax),y1(nrmax),y2(nrmax)
      character*110 textline
c
      real*8 deg2rad
      data deg2rad/1.745329251994328d-02/
c
      if(grnexist)then
        ifirst=1
        ilast=4
        if(ssel(7).eq.3)then
          ifirst=5
          ilast=6
        endif
        do istp=ifirst,ilast
          do icmp=1,19
            if(fsel(icmp,7).ne.1)cycle
            if(ms(istp).eq.0.and.transverse(icmp))then
              do lf=1,nf
                do ir=1,nr
                  grns(lf,icmp,ir,istp)=(0.d0,0.d0)
                enddo
              enddo
            else
              unit=istp*10+icmp
              open(unit,file=outfile(icmp,istp),status='old')
              read(unit,'(a1)')textline
c             Pack pairs of existing real samples into complex slots.
c             The file contains nt samples, without FFT padding.
              do lf=1,(nt+1)/2
                read(unit,*)t(2*lf-1),(y1(ir),ir=1,nr)
                if(2*lf.le.nt)then
                  read(unit,*)t(2*lf),(y2(ir),ir=1,nr)
                else
                  y2(1:nr)=0.d0
                endif
                do ir=1,nr
                  grns(lf,icmp,ir,istp)=dcmplx(y1(ir),y2(ir))
                enddo
              enddo
              close(unit)
            endif
          enddo
        enddo
      endif
c
      weight(0)=(mtensor(1)+mtensor(2)+mtensor(3))/3.d0
      weight(1)=mtensor(4)
      weight(2)=mtensor(6)
      weight(3)=mtensor(3)-weight(0)
      weight(4)=0.5d0*(mtensor(1)-mtensor(2))
      weight(5)=mtensor(5)
c
      do ir=1,nr
        az1=azimuth(ir)*deg2rad
        az2=2.d0*az1
        do lf=1,nf
          do icmp=1,19
            if(fsel(icmp,7).ne.1)cycle
            if(ssel(7).eq.3)then
              if(transverse(icmp))then
                grns(lf,icmp,ir,7)=grns(lf,icmp,ir,6)
     &               *(force(1)*dsin(az1)-force(2)*dcos(az1))
              else
                grns(lf,icmp,ir,7)=grns(lf,icmp,ir,5)*force(3)
     &               +grns(lf,icmp,ir,6)
     &               *(force(1)*dcos(az1)+force(2)*dsin(az1))
              endif
            else if(transverse(icmp))then
              grns(lf,icmp,ir,7)=grns(lf,icmp,ir,2)
     &          *dcmplx(weight(1)*dcos(az2)-weight(4)*dsin(az2),0.d0)
     &          +grns(lf,icmp,ir,3)
     &          *dcmplx(weight(2)*dsin(az1)-weight(5)*dcos(az1),0.d0)
            else
              grns(lf,icmp,ir,7)=grns(lf,icmp,ir,1)*dcmplx(weight(0),0.d0)
     &          +grns(lf,icmp,ir,2)
     &          *dcmplx(weight(1)*dsin(az2)+weight(4)*dcos(az2),0.d0)
     &          +grns(lf,icmp,ir,3)
     &          *dcmplx(weight(2)*dcos(az1)+weight(5)*dsin(az1),0.d0)
     &          +grns(lf,icmp,ir,4)*dcmplx(weight(3),0.d0)
            endif
          enddo
        enddo
      enddo
      if(grnexist)then
        do icmp=1,19
          if(fsel(icmp,7).eq.1)then
            unit=40+icmp
            open(unit,file=outfile(icmp,7),status='unknown')
            write(unit,'(a,$)')'   T_sec    '
            do ir=1,nr-1
              write(unit,'(a4,a1,a1,2a4,$)')'   ',
     &             varbtxt,comptxt(icmp),rcvtxt(ir),'   '
            enddo
            write(unit,'(a4,a1,a1,2a4)')'   ',
     &             varbtxt,comptxt(icmp),rcvtxt(nr),'   '
            do lf=1,(nt+1)/2
              write(unit,'(f12.5,$)')t(2*lf-1)
              do ir=1,nr-1
                write(unit,'(E12.4,$)')dreal(grns(lf,icmp,ir,7))
              enddo
              write(unit,'(E12.4)')dreal(grns(lf,icmp,nr,7))
c
              if(2*lf.gt.nt)exit
              write(unit,'(f12.5,$)')t(2*lf)
              do ir=1,nr-1
                write(unit,'(E12.4,$)')dimag(grns(lf,icmp,ir,7))
              enddo
              write(unit,'(E12.4)')dimag(grns(lf,icmp,nr,7))
            enddo
            close(unit)
          endif
        enddo
      endif
c
      return
      end
