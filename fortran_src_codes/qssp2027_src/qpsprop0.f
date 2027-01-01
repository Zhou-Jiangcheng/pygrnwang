      subroutine qpsprop0(ypsv,lyup,lylw)
      use qpalloc
      implicit none
c
c     calculation of spheroidal response for degree 0
c     ypsv(6,4): solution vector (complex)
c
      integer*4 lyup,lylw
      complex*16 ypsv(6,4,ndepth)
c     Receiver vectors follow each change of basis. The radial
c     propagation and the source solve remain shared.
      integer iz
c
c     work space
c
      integer*4 i,j,istp,ly,lyswap,key
      complex*16 y0(3,ndepth),c(3),yup(3),ylw(3)
      complex*16 wave(2),coef(3,3),b(3,2)
      logical*2 sety0up(ndepth),sety0lw(ndepth)
c
      if(lylwa.gt.lylw)return
c
c===============================================================================
c
      sety0up=.false.
c
c     propagation from surface to source
c
      if(freesurf.and.lyup.eq.1)then
        yup(1)=(1.d0,0.d0)
        yup(2)=(0.d0,0.d0)
        yup(3)=(0.d0,0.d0)
      else
        call qpstart0a(lyup,2,yup)
      endif
c
      do ly=lyup,lys-1
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            call cmemcpy(yup,y0(1,iz),3)
            sety0up(iz)=.true.
          endif
        enddo
        call caxcb(mas3x3inv(1,1,ly),yup,3,3,1,c)
        wave(1)=cdexp( cps(1,ly))
        wave(2)=cdexp(-cps(2,ly))
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(sety0up(iz))then
            do i=1,3
              y0(i,iz)=y0(i,iz)*wave(2)
            enddo
          endif
        enddo
c
	  c(1)=c(1)*wave(2)*wave(1)
c       c(2)=c(2)
        c(3)=c(3)*wave(2)
c
        call caxcb(mas3x3lw(1,1,ly),c,3,3,1,yup)
      enddo
      yup(1)=yup(1)/crrup(lys)
      yup(2)=yup(2)/crrup(lys)**2
c     yup(3)=yup(3)
c
c===============================================================================
c
      sety0lw=.false.
c
c     propagation from bottom to source
c
      if(lylw.eq.lylwb)then
        lyswap=lylwb
        call qpstart0a(lyswap,1,ylw)
      else
        do i=1,3
          ylw(i)=mas3x3up(i,1,lylw)
        enddo
      endif
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(lylw.eq.rec_layer(iz).and.lylw.ge.lys)then
          call cmemcpy(ylw,y0(1,iz),3)
          sety0lw(iz)=.true.
        endif
      enddo
c
      do ly=lylw-1,lys,-1
        call caxcb(mas3x3inv(1,1,ly),ylw,3,3,1,c)
        wave(1)=cdexp(-cps(1,ly))
        wave(2)=cdexp( cps(2,ly))
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(sety0lw(iz))then
            do i=1,3
              y0(i,iz)=y0(i,iz)*wave(1)
            enddo
          endif
        enddo
c
c       c(1)=c(1)
        c(2)=c(2)*wave(1)*wave(2)
        c(3)=c(3)*wave(1)
c
        call caxcb(mas3x3up(1,1,ly),c,3,3,1,ylw)
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            call cmemcpy(ylw,y0(1,iz),3)
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
      ylw(1)=ylw(1)/crrup(lys)
      ylw(2)=ylw(2)/crrup(lys)**2
c     ylw(3)=ylw(3)
c
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(sety0up(iz).and..not.sety0lw(iz).or..not.sety0up(iz).and.sety0lw(iz))then
          y0(1,iz)=y0(1,iz)/crrup(rec_layer(iz))
          y0(2,iz)=y0(2,iz)/crrup(rec_layer(iz))**2
c       y0(3)=y0(3)
        else
          stop 'Error #1 in qpsprop0!'
        endif
      enddo
c
c===============================================================================
c     source function
c===============================================================================
c
      b(1,1)=(1.d0,0.d0)
      b(2,1)=(0.d0,0.d0)
      b(3,1)=(0.d0,0.d0)
      b(1,2)=(0.d0,0.d0)
      b(2,2)=(1.d0,0.d0)
      b(3,2)=(0.d0,0.d0)
      do j=1,3
        do i=1,3
          coef(i,j)=(0.d0,0.d0)
        enddo
      enddo
      do i=1,3
        coef(i,1)=yup(i)
        coef(i,2)=-ylw(i)
        coef(i,3)=(0.d0,0.d0)
      enddo
c
c     a constant will be added to potential for region below the source
c
      coef(3,3)=-(1.d0,0.d0)
c
      key=0
      call cdsvd500(coef,b,3,2,0.d0,key)
      if(key.eq.0)then
        print *,' Warning in qpsprop0: anormal exit from cdsvd500!'
        return
      endif
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(rec_layer(iz).lt.lys)then
          do istp=1,2
            do i=1,3
              ypsv(i,istp,iz)=b(1,istp)*y0(i,iz)
            enddo
          enddo
        else
          do istp=1,2
            do i=1,3
              ypsv(i,istp,iz)=b(2,istp)*y0(i,iz)
            enddo
            ypsv(3,istp,iz)=ypsv(3,istp,iz)+b(3,istp)
          enddo
        endif
      enddo
c
      if(lylwa.le.0)then
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          do istp=1,2
            ypsv(5,istp,iz)=ypsv(3,istp,iz)
            ypsv(6,istp,iz)=ypsv(3,istp,iz)/crrup(rec_layer(iz))
            ypsv(3,istp,iz)=(0.d0,0.d0)
          enddo
        enddo
        return
      endif
c
c
c===============================================================================
c
      sety0lw=.false.
c
c     propagation from bottom to source
c
      lyswap=lylwa
      call qpstart0a(lyswap,1,ylw)
c
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(lylwa.eq.rec_layer(iz).and.lylwa.ge.lys)then
          call cmemcpy(ylw,y0(1,iz),3)
          sety0lw(iz)=.true.
        endif
      enddo
c
      do ly=lylwa-1,lys,-1
        call caxcb(mas3x3inv(1,1,ly),ylw,3,3,1,c)
        wave(1)=cdexp(-cps(1,ly))
        wave(2)=cdexp( cps(2,ly))
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(sety0lw(iz))then
            do i=1,3
              y0(i,iz)=y0(i,iz)*wave(1)
            enddo
          endif
        enddo
c
c       c(1)=c(1)
        c(2)=c(2)*wave(1)*wave(2)
        c(3)=c(3)*wave(1)
c
        call caxcb(mas3x3up(1,1,ly),c,3,3,1,ylw)
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            call cmemcpy(ylw,y0(1,iz),3)
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
      ylw(1)=ylw(1)/crrup(lys)
      ylw(2)=ylw(2)/crrup(lys)**2
c     ylw(3)=ylw(3)
c
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(sety0lw(iz))then
          y0(1,iz)=y0(1,iz)/crrup(rec_layer(iz))
          y0(2,iz)=y0(2,iz)/crrup(rec_layer(iz))**2
c       y0(3)=y0(3)
        else if(.not.sety0up(iz))then
          stop 'Error #2 in qpspropg!'
        endif
      enddo
c
c===============================================================================
c     source function
c===============================================================================
c
      b(1,1)=(1.d0,0.d0)
      b(2,1)=(0.d0,0.d0)
      b(3,1)=(0.d0,0.d0)
      b(1,2)=(0.d0,0.d0)
      b(2,2)=(1.d0,0.d0)
      b(3,2)=(0.d0,0.d0)
      do i=1,3
        coef(i,1)=yup(i)
        coef(i,2)=-ylw(i)
        coef(i,3)=(0.d0,0.d0)
      enddo
      coef(3,3)=-(1.d0,0.d0)
      key=0
      call cdsvd500(coef,b,3,2,0.d0,key)
      if(key.eq.0)then
        print *,' Warning in qpsprop0: anormal exit from cdsvd500!'
        return
      endif
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(rec_layer(iz).lt.lys)then
          do istp=1,2
            do i=1,3
              ypsv(i,istp,iz)=ypsv(i,istp,iz)-b(1,istp)*y0(i,iz)
            enddo
          enddo
        else
          do istp=1,2
            do i=1,3
              ypsv(i,istp,iz)=ypsv(i,istp,iz)-b(2,istp)*y0(i,iz)
            enddo
            ypsv(3,istp,iz)=ypsv(3,istp,iz)-b(3,istp)
          enddo
        endif
      enddo
c
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        do istp=1,2
          ypsv(5,istp,iz)=ypsv(3,istp,iz)
          ypsv(6,istp,iz)=ypsv(3,istp,iz)/crrup(rec_layer(iz))
          ypsv(3,istp,iz)=(0.d0,0.d0)
        enddo
      enddo
c
      return
      end
