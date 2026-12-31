      subroutine qptprop(ldeg,ysh,lyup,lylw)
      use qpalloc
      implicit none
c
c     calculation of toroidal response
c     ysh(2,2,ndepth): solution at each requested receiver layer
c
      integer*4 ldeg,lyup,lylw
      complex*16 ysh(2,2,ndepth)
c
c     work space
c
      integer*4 i,ly,lyswap,key,idp
      complex*16 cldeg
      complex*16 y0(2,ndepth),yup(2),ylw(2),wave(2),c(2)
      complex*16 coef(2,2),b(2,2)
      logical*2 sety0up(ndepth),sety0lw(ndepth)
c
      if(lylwa.gt.lylw)return
c
      cldeg=dcmplx(dble(ldeg),0.d0)
c
c===============================================================================
c
      sety0up=.false.
c
c     propagation from surface to source
c
      if(freesurf.and.lyup.eq.1.or.
     &   lyup.eq.lyob.and.lyob.gt.1.or.lyup.eq.lycc)then
        yup(1)=(1.d0,0.d0)
        yup(2)=(0.d0,0.d0)
      else
        call qpstart2t(ldeg,lyup,2,yup)
      endif
c
      do ly=lyup,lys-1
        call save_receiver(ly,yup,sety0up)
        call caxcb(mat2x2inv(1,1,ly),yup,2,2,1,c)
        wave(1)=cdexp( cpt(1,ly))
        wave(2)=cdexp(-cpt(2,ly))
c       Factoring out the growing SH mode changes the reference
c       amplitude. Carry the same scale to every saved receiver.
        do idp=1,ndepth
          if(sety0up(idp))y0(:,idp)=y0(:,idp)*wave(2)
        enddo
c
	  c(1)=c(1)*wave(1)*wave(2)
c       c(2)=c(2)
c
        call caxcb(mat2x2lw(1,1,ly),c,2,2,1,yup)
      enddo
c     yup(1)=yup(1)
      yup(2)=yup(2)/crrup(lys)
c
c===============================================================================
c
      sety0lw=.false.
c
c     propagation from bottom to source
c
      if(lylw.eq.lycm)then
        ylw(1)=(1.d0,0.d0)
        ylw(2)=(0.d0,0.d0)
      else if(lylw.eq.lylwb)then
        call qpstart2t(ldeg,lylw,1,ylw)
      else
        ylw(1)=mat2x2up(1,1,lylw)
        ylw(2)=mat2x2up(2,1,lylw)
      endif
      if(lylw.ge.lys)call save_receiver(lylw,ylw,sety0lw)
c
      do ly=lylw-1,lys,-1
        call caxcb(mat2x2inv(1,1,ly),ylw,2,2,1,c)
        wave(1)=cdexp(-cpt(1,ly))
        wave(2)=cdexp( cpt(2,ly))
c
        do idp=1,ndepth
          if(sety0lw(idp))y0(:,idp)=y0(:,idp)*wave(1)
        enddo
c
c       c(1)=c(1)
        c(2)=c(2)*wave(1)*wave(2)
c
        call caxcb(mat2x2up(1,1,ly),c,2,2,1,ylw)
        call save_receiver(ly,ylw,sety0lw)
      enddo
c     ylw(1)=ylw(1)
      ylw(2)=ylw(2)/crrup(lys)
c
c
c===============================================================================
c     source function
c===============================================================================
c
      b(1,1)=(1.d0,0.d0)
      b(2,1)=(0.d0,0.d0)
      b(1,2)=(0.d0,0.d0)
      b(2,2)=(1.d0,0.d0)
      do i=1,2
        coef(i,1)=yup(i)
        coef(i,2)=-ylw(i)
      enddo
      key=0
      call cdsvd500(coef,b,2,2,0.d0,key)
      if(key.eq.0)then
        print *,' Warning in qptprop: anormal exit from cdsvd500!'
        return
      endif
      call apply_source(.false.)
c
      if(lylwa.le.0)return
c
c===============================================================================
c
      sety0lw=.false.
c
c     propagation from bottom to source
c
      lyswap=lylwa
      call qpstart2t(ldeg,lyswap,1,ylw)
      if(lylwa.ge.lys)call save_receiver(lylwa,ylw,sety0lw)
c
      do ly=lylwa-1,lys,-1
        call caxcb(mat2x2inv(1,1,ly),ylw,2,2,1,c)
        wave(1)=cdexp(-cpt(1,ly))
        wave(2)=cdexp( cpt(2,ly))
c
        do idp=1,ndepth
          if(sety0lw(idp))y0(:,idp)=y0(:,idp)*wave(1)
        enddo
c
c       c(1)=c(1)
        c(2)=c(2)*wave(1)*wave(2)
c
        call caxcb(mat2x2up(1,1,ly),c,2,2,1,ylw)
        call save_receiver(ly,ylw,sety0lw)
      enddo
c     ylw(1)=ylw(1)
      ylw(2)=ylw(2)/crrup(lys)
c
c
c===============================================================================
c     source function
c===============================================================================
c
      b(1,1)=(1.d0,0.d0)
      b(2,1)=(0.d0,0.d0)
      b(1,2)=(0.d0,0.d0)
      b(2,2)=(1.d0,0.d0)
      do i=1,2
        coef(i,1)=yup(i)
        coef(i,2)=-ylw(i)
      enddo
      key=0
      call cdsvd500(coef,b,2,2,0.d0,key)
      if(key.eq.0)then
        print *,' Warning in qptprop: anormal exit from cdsvd500!'
        return
      endif
      call apply_source(.true.)
c
      contains
c
      subroutine save_receiver(layer,state,active)
      integer*4 layer,k
      complex*16 state(2)
      logical*2 active(ndepth)
      if(layer.lt.lyup.or.layer.gt.lylw)return
      do k=1,ndepth
        if(rec_layer(k).ne.layer)cycle
        y0(:,k)=state
        active(k)=.true.
      enddo
      end subroutine save_receiver
c
c     Only the lower solution is recomputed for path subtraction.
c     Keep the normalized upper receiver vectors for both solves.
      subroutine apply_source(subtract)
      logical subtract
      integer*4 k,side,istp
      do k=1,ndepth
        if(rec_layer(k).lt.lys)then
          if(.not.sety0up(k))cycle
          side=1
        else
          if(.not.sety0lw(k))cycle
          side=2
        endif
        if(.not.subtract.or.side.eq.2)
     &    y0(2,k)=y0(2,k)/crrup(rec_layer(k))
        do istp=1,2
          if(subtract)then
            ysh(:,istp,k)=ysh(:,istp,k)-b(side,istp)*y0(:,k)
          else
            ysh(:,istp,k)=b(side,istp)*y0(:,k)
          endif
        enddo
      enddo
      end subroutine apply_source
      end