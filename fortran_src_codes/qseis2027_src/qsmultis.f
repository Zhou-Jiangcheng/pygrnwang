      subroutine qsmultis(grnexist,icmp,grns)
      implicit none
      logical*4 grnexist
      include 'qsglobal.h'
      complex*16 grns(nf,nr,7)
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
      integer*4 ir,lf,icmp,istp,unit,ifirst,ilast,ierr,nused
      real*8 az1,az2
      real*8 weight(0:5)
c     Parse stored samples at their original binary32 precision.
      real*4,allocatable :: t(:)
      real*4 y1(nr),y2(nr)
      character*110 textline
c
      real*8 deg2rad
      data deg2rad/1.745329251994328d-02/
c
      nused=nf
      if(grnexist)then
        allocate(t(nt),stat=ierr)
        if(ierr.ne.0)error stop 'Cannot allocate waveform time axis'
        nused=(nt+1)/2
        ifirst=1
        ilast=4
        if(ssel(7).eq.3)then
          ifirst=5
          ilast=6
        endif
        do istp=ifirst,ilast
          if(ms(istp).eq.0.and.transverse(icmp))then
            do lf=1,nf
              do ir=1,nr
                grns(lf,ir,istp)=(0.d0,0.d0)
              enddo
            enddo
          else
            unit=istp*10+icmp
            open(unit,file=outfile(icmp,istp),status='old')
            read(unit,'(a1)')textline
c             Pack pairs of existing real samples into complex slots.
c             The file contains nt samples, without FFT padding.
            do lf=1,nused
              read(unit,*)t(2*lf-1),(y1(ir),ir=1,nr)
              if(2*lf.le.nt)then
                read(unit,*)t(2*lf),(y2(ir),ir=1,nr)
              else
                y2(1:nr)=0.0
              endif
              do ir=1,nr
                grns(lf,ir,istp)=dcmplx(y1(ir),y2(ir))
              enddo
            enddo
            close(unit)
          endif
        enddo
      endif
c
c     Eq. (42): project the four independent moment bases onto azimuth.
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
        do lf=1,nused
          if(ssel(7).eq.3)then
            if(transverse(icmp))then
              grns(lf,ir,7)=grns(lf,ir,6)
     &               *(force(1)*dsin(az1)-force(2)*dcos(az1))
            else
              grns(lf,ir,7)=grns(lf,ir,5)*force(3)
     &               +grns(lf,ir,6)
     &               *(force(1)*dcos(az1)+force(2)*dsin(az1))
            endif
          else if(transverse(icmp))then
            grns(lf,ir,7)=grns(lf,ir,2)
     &          *dcmplx(weight(1)*dcos(az2)-weight(4)*dsin(az2),0.d0)
     &          +grns(lf,ir,3)
     &          *dcmplx(weight(2)*dsin(az1)-weight(5)*dcos(az1),0.d0)
          else
            grns(lf,ir,7)=grns(lf,ir,1)*dcmplx(weight(0),0.d0)
     &          +grns(lf,ir,2)
     &          *dcmplx(weight(1)*dsin(az2)+weight(4)*dcos(az2),0.d0)
     &          +grns(lf,ir,3)
     &          *dcmplx(weight(2)*dcos(az1)+weight(5)*dsin(az1),0.d0)
     &          +grns(lf,ir,4)*dcmplx(weight(3),0.d0)
          endif
        enddo
      enddo
      if(grnexist)then
        unit=40+icmp
        open(unit,file=outfile(icmp,7),status='replace')
        call qsputheader(unit,icmp)
        do lf=1,nused
c         Replay uses the same output precision as direct synthesis.
          y1=real(grns(lf,:,7),4)
          call qsputrow(unit,t(2*lf-1),y1,nr)
          if(2*lf.gt.nt)exit
          y2=real(dimag(grns(lf,:,7)),4)
          call qsputrow(unit,t(2*lf),y2,nr)
        enddo
        close(unit)
      endif
c
      return
      end
