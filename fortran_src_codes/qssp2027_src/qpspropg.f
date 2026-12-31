      subroutine qpspropg(ypsv,ldeg,lyup,lylw)
      use qpalloc
      implicit none
c
c     Spheroidal response with self-gravity.
c     ypsv(6,4): solution vector (complex)
c
      integer*4 ldeg,lyup,lylw
      complex*16 ypsv(6,4,ndepth)
c     Receiver vectors follow each change of basis. The radial
c     propagation and the source solve remain shared.
      integer iz
c
c     work space
c
      integer*4 i,j,j0,istp,ly,lyswap,ily,nly,key
      real*8 y4max,rr1,rr2,dlnr,h,f,beta
      complex*16 cdet,alf,cxi,bet,cyabs,cyswap,ca,cb,cros
      complex*16 c11,c12,ck2,cn2,cvp2rr
      complex*16 y0(6,3,ndepth),c(2)
      complex*16 yup(6,3),ylw(6,3),yupc(4,2),ylwc(4,2)
      complex*16 coef6(6,6),b6(6,4),coef4(4,4),b4(4,2)
      logical*2 sety0up(ndepth),sety0lw(ndepth)
      external qpdifmatl,qpdifmats
c
      if(lylwa.gt.lylw)return
c
      f=dreal(comi)/PI2
c
c===============================================================================
c
      sety0up=.false.
c
c     start of downward propagation
c
c     propagation from surface to atmosphere/ocean bottom
c
      if(lyob.gt.lyup)then
        do j=1,2
          do i=1,4
            yupc(i,j)=(0.d0,0.d0)
          enddo
        enddo
c
        if(freesurf.and.lyup.eq.1)then
          yupc(1,1)=comi2*crrup(lyup)/cgrup(lyup)
          yupc(2,1)=(1.d0,0.d0)
c
          if(ldeg.gt.1)then
            yupc(1,2)=(1.d0,0.d0)
            yupc(3,2)=cgrup(lyup)/crrup(lyup)
          else
            yupc(4,2)=(1.d0,0.d0)
          endif
        else if(lyos.gt.lyup)then
          beta=dlog(roup(lyup)/rolw(lyup))/(rrup(lyup)-rrlw(lyup))
          ck2=dcmplx(dble(ldeg*(ldeg+1)),0.d0)/crrup(lyup)**2
          cvp2rr=cvpup(lyup)**2
          if(isotherm)then
            cn2=(0.d0,0.d0)
          else
            cn2=-cgrup(lyup)*(dcmplx(beta,0.d0)+cgrup(lyup)/cvp2rr)
            if(f.lt.fbvatm)then
              cn2=cn2*dcmplx((dsin(0.5d0*PI*f/fbvatm))**3,0.d0)
            endif
          endif
          alf=(0.5d0,0.d0)*(cgrup(lyup)/cvp2rr
     &        -(1.d0,0.d0)/crrup(lyup)+cn2/cgrup(lyup))
          cxi=cdsqrt((0.25d0,0.d0)*(cgrup(lyup)/cvp2rr
     &        -(1.d0,0.d0)/crrup(lyup)-cn2/cgrup(lyup))**2
     &        +(ck2-comi2/cvp2rr)*((1.d0,0.d0)-cn2/comi2))
          c11=cgrup(lyup)/cvp2rr-(1.d0,0.d0)/crrup(lyup)
          c12=ck2*crrup(lyup)-comi2*crrup(lyup)/cvp2rr
          yupc(1,1)=c12
          yupc(2,1)=alf-cxi-c11
          if(ldeg.gt.1)then
            yupc(3,2)=(1.d0,0.d0)
          else
            yupc(4,2)=(1.d0,0.d0)
          endif
        else
          call qpstart4g(ldeg,lyup,2,yupc)
        endif
      endif
c
      do ly=lyup,min0(lyob,lys)-1
        if(lyup.lt.lyos.and.lyob.gt.lyos.and.ly.eq.lyos)then
c
c         interface ocean bottom to atmosphere
c
          ca=yupc(1,1)*cgrup(ly)/crrup(ly)-yupc(3,1)
          cb=yupc(1,2)*cgrup(ly)/crrup(ly)-yupc(3,2)
c
          if(cdabs(ca).gt.cdabs(cb))then
            do i=1,4
              yupc(i,2)=yupc(i,1)*cb-yupc(i,2)*ca
            enddo
            yupc(2,2)=yupc(2,2)*crolw(ly-1)/croup(ly)
c
            yupc(1,1)=yupc(1,1)*comi2
            yupc(2,1)=(yupc(2,1)*crolw(ly-1)*comi2
     &               +ca*(croup(ly)-crolw(ly-1)))/croup(ly)
            yupc(3,1)=yupc(3,1)*comi2
            yupc(4,1)=yupc(4,1)*comi2
            do iz=1,ndepth
              if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
              if(sety0up(iz))then
                do i=1,6
                  y0(i,2,iz)=y0(i,1,iz)*cb-y0(i,2,iz)*ca
                  y0(i,1,iz)=y0(i,1,iz)*comi2
                enddo
              endif
            enddo
          else
            do i=1,4
              yupc(i,1)=yupc(i,1)*cb-yupc(i,2)*ca
            enddo
            yupc(2,1)=yupc(2,1)*crolw(ly-1)/croup(ly)
c
            yupc(1,2)=yupc(1,2)*comi2
            yupc(2,2)=(yupc(2,2)*crolw(ly-1)*comi2
     &               +cb*(croup(ly)-crolw(ly-1)))/croup(ly)
            yupc(3,2)=yupc(3,2)*comi2
            yupc(4,2)=yupc(4,2)*comi2
            do iz=1,ndepth
              if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
              if(sety0up(iz))then
                do i=1,6
                  y0(i,1,iz)=y0(i,1,iz)*cb-y0(i,2,iz)*ca
                  y0(i,2,iz)=y0(i,2,iz)*comi2
                enddo
              endif
            enddo
          endif
        endif
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            do j=1,3
              do i=1,6
                y0(i,j,iz)=(0.d0,0.d0)
              enddo
            enddo
            do j=1,2
              y0(1,j,iz)=yupc(1,j)
              y0(2,j,iz)=croup(ly)*crrup(ly)**2
     &             *(yupc(1,j)*cgrup(ly)/crrup(ly)
     &             -comi2*yupc(2,j)-yupc(3,j))
              y0(3,j,iz)=yupc(2,j)
              y0(5,j,iz)=yupc(3,j)
              y0(6,j,iz)=yupc(4,j)
            enddo
            sety0up(iz)=.true.
          endif
        enddo
c
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vpup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrlw(ly)/rrup(ly))/dble(nly)
        rr2=rrup(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrup(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+yupc(i,1)*dconjg(yupc(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            yupc(i,1)=yupc(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,4
            alf=alf+yupc(i,2)*dconjg(yupc(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,4
            yupc(i,2)=yupc(i,2)-alf*yupc(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+yupc(i,2)*dconjg(yupc(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            yupc(i,2)=yupc(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(yupc,4,2,ly,ldeg,qpdifmatl,rr1,rr2,nruku(ldeg,ly))
        enddo
      enddo
c
      if(lys.ge.lyob)then
        if(lyup.lt.lyob)then
          ly=lyob-1
          do j=1,2
            yup(1,j)=yupc(1,j)
            yup(2,j)=crolw(ly)*crrlw(ly)**2
     &              *(yupc(1,j)*cgrlw(ly)/crrlw(ly)
     &              -comi2*yupc(2,j)-yupc(3,j))
            yup(3,j)=yupc(2,j)
            yup(4,j)=(0.d0,0.d0)
            yup(5,j)=yupc(3,j)
            yup(6,j)=yupc(4,j)
          enddo
          yup(1,3)=(0.d0,0.d0)
          yup(2,3)=(0.d0,0.d0)
          yup(3,3)=(1.d0,0.d0)
          yup(4,3)=(0.d0,0.d0)
          yup(5,3)=(0.d0,0.d0)
          yup(6,3)=(0.d0,0.d0)
        else if(lyup.lt.lycm)then
          if(freesurf.and.lyup.eq.1)then
            do j=1,3
              do i=1,6
                yup(i,j)=(0.d0,0.d0)
              enddo
            enddo
            yup(1,1)=(1.d0,0.d0)
            yup(3,2)=(1.d0,0.d0)
            if(ldeg.gt.1)then
              yup(5,3)=(1.d0,0.d0)
            else
              yup(6,3)=(1.d0,0.d0)
            endif
          else
            call qpstart6g(ldeg,lyup,2,yup)
          endif
        endif
      endif
c
c===============================================================================
c
c     propagation from atmosphere/ocean bottom to source
c
      do ly=max0(lyup,lyob),min0(lycm,lys)-1
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            call cmemcpy(yup,y0(1,1,iz),18)
            sety0up(iz)=.true.
          endif
        enddo
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vsup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrlw(ly)/rrup(ly))/dble(nly)
        rr2=rrup(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrup(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+yup(i,1)*dconjg(yup(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            yup(i,1)=yup(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,6
            alf=alf+yup(i,2)*dconjg(yup(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            yup(i,2)=yup(i,2)-alf*yup(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+yup(i,2)*dconjg(yup(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            yup(i,2)=yup(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          bet=(0.d0,0.d0)
          do i=1,6
            alf=alf+yup(i,3)*dconjg(yup(i,1))/cypnorm(i,ly)**2
            bet=bet+yup(i,3)*dconjg(yup(i,2))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            yup(i,3)=yup(i,3)-alf*yup(i,1)-bet*yup(i,2)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)-alf*y0(i,1,iz)-bet*y0(i,2,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+yup(i,3)*dconjg(yup(i,3))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            yup(i,3)=yup(i,3)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(yup,6,3,ly,ldeg,qpdifmats,rr1,rr2,nruku(ldeg,ly))
        enddo
      enddo
c===============================================================================
c
c     propagation from core-mantle boundary to source or solid core surface
c
      if(lys.ge.lycm)then
        if(lyup.lt.lycm)then
          y4max=0.d0
          do j=1,3
            if(y4max.lt.cdabs(yup(4,j)))then
              y4max=cdabs(yup(4,j))
              j0=j
            endif
          enddo
          do i=1,6
            cyswap=yup(i,j0)
            yup(i,j0)=yup(i,3)
            yup(i,3)=cyswap
          enddo
          do j=1,2
            yupc(1,j)=yup(4,3)*yup(1,j)-yup(4,j)*yup(1,3)
            yupc(2,j)=yup(4,3)*yup(2,j)-yup(4,j)*yup(2,3)
            yupc(3,j)=yup(4,3)*yup(5,j)-yup(4,j)*yup(5,3)
            yupc(4,j)=yup(4,3)*yup(6,j)-yup(4,j)*yup(6,3)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                cyswap=y0(i,j0,iz)
                y0(i,j0,iz)=y0(i,3,iz)
                y0(i,3,iz)=cyswap
              enddo
              do j=1,2
                do i=1,6
                  y0(i,j,iz)=yup(4,3)*y0(i,j,iz)-yup(4,j)*y0(i,3,iz)
                enddo
              enddo
              do i=1,6
                y0(i,3,iz)=(0.d0,0.d0)
              enddo
            endif
          enddo
c
c         y2 = Ut
c
          do j=1,2
            c(j)=-yupc(2,j)/croup(lycm)/crrup(lycm)**2
     &          +yupc(1,j)*cgrup(lycm)/crrup(lycm)-yupc(3,j)
          enddo
          do i=1,4
            yupc(i,1)=c(2)*yupc(i,1)-c(1)*yupc(i,2)
          enddo
          yupc(2,1)=(0.d0,0.d0)
          do i=1,4
            yupc(i,2)=comi2*yupc(i,2)
          enddo
          yupc(2,2)=c(2)
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,1,iz)=c(2)*y0(i,1,iz)-c(1)*y0(i,2,iz)
                y0(i,2,iz)=comi2*y0(i,2,iz)
              enddo
            endif
          enddo
        else if(lyup.lt.lycc)then
          call qpstart4g(ldeg,lyup,2,yupc)
        endif
      endif
c
      do ly=max0(lyup,lycm),min0(lycc,lys)-1
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            do j=1,3
              do i=1,6
                y0(i,j,iz)=(0.d0,0.d0)
              enddo
            enddo
            do j=1,2
              y0(1,j,iz)=yupc(1,j)
              y0(2,j,iz)=croup(ly)*crrup(ly)**2
     &             *(yupc(1,j)*cgrup(ly)/crrup(ly)
     &             -comi2*yupc(2,j)-yupc(3,j))
              y0(3,j,iz)=yupc(2,j)
              y0(5,j,iz)=yupc(3,j)
              y0(6,j,iz)=yupc(4,j)
            enddo
            sety0up(iz)=.true.
          endif
        enddo
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vpup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrlw(ly)/rrup(ly))/dble(nly)
        rr2=rrup(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrup(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+yupc(i,1)*dconjg(yupc(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            yupc(i,1)=yupc(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,4
            alf=alf+yupc(i,2)*dconjg(yupc(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,4
            yupc(i,2)=yupc(i,2)-alf*yupc(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+yupc(i,2)*dconjg(yupc(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            yupc(i,2)=yupc(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(yupc,4,2,ly,ldeg,qpdifmatl,rr1,rr2,nruku(ldeg,ly))
        enddo
      enddo
c
c===============================================================================
c
c     propagation from solid core surface to source
c
      if(lys.ge.lycc)then
        if(lyup.lt.lycc)then
          ly=lycc-1
          do j=1,2
            yup(1,j)=yupc(1,j)
            yup(2,j)=crolw(ly)*crrlw(ly)**2
     &            *(yupc(1,j)*cgrlw(ly)/crrlw(ly)
     &            -comi2*yupc(2,j)-yupc(3,j))
            yup(3,j)=yupc(2,j)
            yup(4,j)=(0.d0,0.d0)
            yup(5,j)=yupc(3,j)
            yup(6,j)=yupc(4,j)
          enddo
          yup(1,3)=(0.d0,0.d0)
          yup(2,3)=(0.d0,0.d0)
          yup(3,3)=(1.d0,0.d0)
          yup(4,3)=(0.d0,0.d0)
          yup(5,3)=(0.d0,0.d0)
          yup(6,3)=(0.d0,0.d0)
        else if(lyup.lt.ly0)then
          call qpstart6g(ldeg,lyup,2,yup)
        endif
      endif
c
      do ly=max0(lyup,lycc),lys-1
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            call cmemcpy(yup,y0(1,1,iz),18)
            sety0up(iz)=.true.
          endif
        enddo
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vsup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrlw(ly)/rrup(ly))/dble(nly)
        rr2=rrup(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrup(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+yup(i,1)*dconjg(yup(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            yup(i,1)=yup(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,6
            alf=alf+yup(i,2)*dconjg(yup(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            yup(i,2)=yup(i,2)-alf*yup(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+yup(i,2)*dconjg(yup(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            yup(i,2)=yup(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          bet=(0.d0,0.d0)
          do i=1,6
            alf=alf+yup(i,3)*dconjg(yup(i,1))/cypnorm(i,ly)**2
            bet=bet+yup(i,3)*dconjg(yup(i,2))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            yup(i,3)=yup(i,3)-alf*yup(i,1)-bet*yup(i,2)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)-alf*y0(i,1,iz)-bet*y0(i,2,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+yup(i,3)*dconjg(yup(i,3))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            yup(i,3)=yup(i,3)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0up(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(yup,6,3,ly,ldeg,qpdifmats,rr1,rr2,nruku(ldeg,ly))
        enddo
      enddo
c
      if(lys.lt.lyob.or.
     &   lys.ge.lycm.and.lys.lt.lycc)then
        if(lys.gt.lyup.and.lys.ne.lycm)then
          cros=crolw(lys-1)
        else
          cros=croup(lys)
        endif
        do j=1,2
          yup(1,j)=yupc(1,j)
          yup(2,j)=cros*crrup(lys)**2
     &          *(yupc(1,j)*cgrup(lys)/crrup(lys)
     &          -comi2*yupc(2,j)-yupc(3,j))
          yup(3,j)=yupc(2,j)
          yup(4,j)=(0.d0,0.d0)
          yup(5,j)=yupc(3,j)
          yup(6,j)=yupc(4,j)
        enddo
        do i=1,6
          yup(i,3)=(0.d0,0.d0)
        enddo
      endif
c
      do j=1,3
        yup(1,j)=yup(1,j)/crrup(lys)
        yup(2,j)=yup(2,j)/crrup(lys)**2
        yup(3,j)=yup(3,j)/crrup(lys)
        yup(4,j)=yup(4,j)/crrup(lys)**2
c        yup(5,j)=yup(5,j)
        yup(6,j)=yup(6,j)/crrup(lys)
      enddo
c
c     end of downward propagation
c===============================================================================
c     start of upward propagation
c
      sety0lw=.false.
c
c     propagation within inner core
c
      if(lylw.ge.lycc)then
c
c       lowest layer is within inner core
c
        if(lylw.eq.lylwb)then
          call qpstart6g(ldeg,lylw,1,ylw)
        else
          call qpstart6g(ldeg,lylw,0,ylw)
        endif
c
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.lylw.and.lylw.ge.lys)then
            call cmemcpy(ylw,y0(1,1,iz),18)
            sety0lw(iz)=.true.
          endif
        enddo
      endif
c
      do ly=lylw-1,max0(lycc,lys),-1
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vsup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,1)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,1)=ylw(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,2)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,2)=ylw(i,2)-alf*ylw(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,2)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,2)=ylw(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          bet=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,3)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
            bet=bet+ylw(i,3)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,3)=ylw(i,3)-alf*ylw(i,1)-bet*ylw(i,2)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)-alf*y0(i,1,iz)-bet*y0(i,2,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,3)*dconjg(ylw(i,3))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,3)=ylw(i,3)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylw,6,3,ly,ldeg,qpdifmats,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            call cmemcpy(ylw,y0(1,1,iz),18)
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
c===============================================================================
c
c     propagation within outer core
c
      if(lys.lt.lycc)then
        if(lylw.ge.lycc)then
c
c         interface conditions: solid to liquid
c
          y4max=0.d0
          do j=1,3
            if(y4max.lt.cdabs(ylw(4,j)))then
              y4max=cdabs(ylw(4,j))
              j0=j
            endif
          enddo
          do i=1,6
            cyswap=ylw(i,j0)
            ylw(i,j0)=ylw(i,3)
            ylw(i,3)=cyswap
          enddo
          do j=1,2
            ylwc(1,j)=ylw(4,3)*ylw(1,j)-ylw(4,j)*ylw(1,3)
            ylwc(2,j)=ylw(4,3)*ylw(2,j)-ylw(4,j)*ylw(2,3)
            ylwc(3,j)=ylw(4,3)*ylw(5,j)-ylw(4,j)*ylw(5,3)
            ylwc(4,j)=ylw(4,3)*ylw(6,j)-ylw(4,j)*ylw(6,3)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                cyswap=y0(i,j0,iz)
                y0(i,j0,iz)=y0(i,3,iz)
                y0(i,3,iz)=cyswap
              enddo
              do j=1,2
                do i=1,6
                  y0(i,j,iz)=ylw(4,3)*y0(i,j,iz)-ylw(4,j)*y0(i,3,iz)
                enddo
              enddo
              do i=1,6
                y0(i,3,iz)=(0.d0,0.d0)
              enddo
            endif
          enddo
c
c         y2 = Ut
c
          do j=1,2
            c(j)=-ylwc(2,j)/crolw(lycc-1)/crrlw(lycc-1)**2
     &          +ylwc(1,j)*cgrlw(lycc-1)/crrlw(lycc-1)-ylwc(3,j)
          enddo
          do i=1,4
            ylwc(i,1)=c(2)*ylwc(i,1)-c(1)*ylwc(i,2)
          enddo
          ylwc(2,1)=(0.d0,0.d0)
          do i=1,4
            ylwc(i,2)=comi2*ylwc(i,2)
          enddo
          ylwc(2,2)=c(2)
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=c(2)*y0(i,1,iz)-c(1)*y0(i,2,iz)
                y0(i,2,iz)=comi2*y0(i,2,iz)
              enddo
            endif
          enddo
        else if(lylw.ge.lycm)then
c
c         lowest layer is within the liquid core
c
          if(lylw.eq.lylwb)then
            call qpstart4g(ldeg,lylw,1,ylwc)
          else
            call qpstart4g(ldeg,lylw,0,ylwc)
          endif
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(rec_layer(iz).eq.lylw.and.lylw.ge.lys)then
              do j=1,3
                do i=1,6
                  y0(i,j,iz)=(0.d0,0.d0)
                enddo
              enddo
              do j=1,2
                y0(1,j,iz)=ylwc(1,j)
                y0(2,j,iz)=croup(lylw)*crrup(lylw)**2
     &               *(ylwc(1,j)*cgrup(lylw)/crrup(lylw)
     &               -comi2*ylwc(2,j)-ylwc(3,j))
                y0(3,j,iz)=ylwc(2,j)
                y0(5,j,iz)=ylwc(3,j)
                y0(6,j,iz)=ylwc(4,j)
              enddo
              sety0lw(iz)=.true.
            endif
          enddo
        endif
      endif
c
      do ly=min0(lylw-1,lycc-1),max0(lycm,lys),-1
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vpup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,1)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,1)=ylwc(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,4
            alf=alf+ylwc(i,2)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,4
            ylwc(i,2)=ylwc(i,2)-alf*ylwc(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,2)*dconjg(ylwc(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,2)=ylwc(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylwc,4,2,ly,ldeg,qpdifmatl,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            do j=1,3
              do i=1,6
                y0(i,j,iz)=(0.d0,0.d0)
              enddo
            enddo
            do j=1,2
              y0(1,j,iz)=ylwc(1,j)
              y0(2,j,iz)=croup(ly)*crrup(ly)**2
     &             *(ylwc(1,j)*cgrup(ly)/crrup(ly)
     &             -comi2*ylwc(2,j)-ylwc(3,j))
              y0(3,j,iz)=ylwc(2,j)
              y0(5,j,iz)=ylwc(3,j)
              y0(6,j,iz)=ylwc(4,j)
            enddo
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
c===============================================================================
c
c     propagation from core-mantle boundary to source or ocean bottom
c
      if(lys.lt.lycm)then
        if(lylw.ge.lycm)then
c
c         interface conditions: liquid to solid
c
          do j=1,2
            ylw(1,j)=ylwc(1,j)
            ylw(2,j)=croup(lycm)*crrup(lycm)**2
     &              *(ylwc(1,j)*cgrup(lycm)/crrup(lycm)
     &              -comi2*ylwc(2,j)-ylwc(3,j))
            ylw(3,j)=ylwc(2,j)
            ylw(4,j)=(0.d0,0.d0)
            ylw(5,j)=ylwc(3,j)
            ylw(6,j)=ylwc(4,j)
          enddo
          ylw(1,3)=(0.d0,0.d0)
          ylw(2,3)=(0.d0,0.d0)
          ylw(3,3)=(1.d0,0.d0)
          ylw(4,3)=(0.d0,0.d0)
          ylw(5,3)=(0.d0,0.d0)
          ylw(6,3)=(0.d0,0.d0)
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(rec_layer(iz).eq.lycm.and.lycm.ge.lys)then
              call cmemcpy(ylw,y0(1,1,iz),18)
              sety0lw(iz)=.true.
            endif
          enddo
        else if(lylw.ge.lyob)then
c
c         lowest layer is within the mantle
c
          if(lylw.eq.lylwb)then
            call qpstart6g(ldeg,lylw,1,ylw)
          else
            call qpstart6g(ldeg,lylw,0,ylw)
          endif
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(rec_layer(iz).eq.lylw.and.lylw.ge.lys)then
              call cmemcpy(ylw,y0(1,1,iz),18)
              sety0lw(iz)=.true.
            endif
          enddo
        endif
      endif
c
      do ly=min0(lylw-1,lycm-1),max0(lys,lyob),-1
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vsup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,1)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,1)=ylw(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,2)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,2)=ylw(i,2)-alf*ylw(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,2)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,2)=ylw(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          bet=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,3)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
            bet=bet+ylw(i,3)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,3)=ylw(i,3)-alf*ylw(i,1)-bet*ylw(i,2)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)-alf*y0(i,1,iz)-bet*y0(i,2,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,3)*dconjg(ylw(i,3))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,3)=ylw(i,3)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylw,6,3,ly,ldeg,qpdifmats,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            call cmemcpy(ylw,y0(1,1,iz),18)
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
c===============================================================================
c
c     propagation from ocean bottom to source in atmosphere
c
      if(lys.lt.lyob)then
        if(lylw.ge.lyob)then
c
c         interface conditions: solid to liquid
c
          y4max=0.d0
          do j=1,3
            if(y4max.lt.cdabs(ylw(4,j)))then
              y4max=cdabs(ylw(4,j))
              j0=j
            endif
          enddo
          do i=1,6
            cyswap=ylw(i,j0)
            ylw(i,j0)=ylw(i,3)
            ylw(i,3)=cyswap
          enddo
          do j=1,2
            ylwc(1,j)=ylw(4,3)*ylw(1,j)-ylw(4,j)*ylw(1,3)
            ylwc(2,j)=ylw(4,3)*ylw(2,j)-ylw(4,j)*ylw(2,3)
            ylwc(3,j)=ylw(4,3)*ylw(5,j)-ylw(4,j)*ylw(5,3)
            ylwc(4,j)=ylw(4,3)*ylw(6,j)-ylw(4,j)*ylw(6,3)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                cyswap=y0(i,j0,iz)
                y0(i,j0,iz)=y0(i,3,iz)
                y0(i,3,iz)=cyswap
              enddo
              do j=1,2
                do i=1,6
                  y0(i,j,iz)=ylw(4,3)*y0(i,j,iz)-ylw(4,j)*y0(i,3,iz)
                enddo
              enddo
              do i=1,6
                y0(i,3,iz)=(0.d0,0.d0)
              enddo
            endif
          enddo
c
c         y2 = Ut
c
          do j=1,2
            c(j)=-ylwc(2,j)/crolw(lyob-1)/crrlw(lyob-1)**2
     &          +ylwc(1,j)*cgrlw(lyob-1)/crrlw(lyob-1)-ylwc(3,j)
          enddo
          do i=1,4
            ylwc(i,1)=c(2)*ylwc(i,1)-c(1)*ylwc(i,2)
          enddo
          ylwc(2,1)=(0.d0,0.d0)
          do i=1,4
            ylwc(i,2)=comi2*ylwc(i,2)
          enddo
          ylwc(2,2)=c(2)
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=c(2)*y0(i,1,iz)-c(1)*y0(i,2,iz)
                y0(i,2,iz)=comi2*y0(i,2,iz)
              enddo
            endif
          enddo
        else if(lylw.lt.lyob)then
c
c         lowest layer is within the atmosphere
c
          if(lylw.eq.lylwb)then
            call qpstart4g(ldeg,lylw,1,ylwc)
          else
            call qpstart4g(ldeg,lylw,0,ylwc)
          endif
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(rec_layer(iz).eq.lylw.and.lylw.ge.lys)then
              do j=1,3
                do i=1,6
                  y0(i,j,iz)=(0.d0,0.d0)
                enddo
              enddo
              do j=1,2
                y0(1,j,iz)=ylwc(1,j)
                y0(2,j,iz)=croup(lylw)*crrup(lylw)**2
     &               *(ylwc(1,j)*cgrup(lylw)/crrup(lylw)
     &               -comi2*ylwc(2,j)-ylwc(3,j))
                y0(3,j,iz)=ylwc(2,j)
                y0(5,j,iz)=ylwc(3,j)
                y0(6,j,iz)=ylwc(4,j)
              enddo
              sety0lw(iz)=.true.
            endif
          enddo
        endif
      endif
c
      do ly=min0(lylw-1,lyob-1),lys,-1
        if(lyob.gt.lyos.and.ly.eq.lyos-1)then
c
c         interface ocean bottom to atmosphere
c
          ca=ylwc(1,1)*cgrlw(ly)/crrlw(ly)-ylwc(3,1)
          cb=ylwc(1,2)*cgrlw(ly)/crrlw(ly)-ylwc(3,2)
c
          if(cdabs(ca).gt.cdabs(cb))then
            do i=1,4
              ylwc(i,2)=ylwc(i,1)*cb-ylwc(i,2)*ca
            enddo
            ylwc(2,2)=ylwc(2,2)*croup(ly+1)/crolw(ly)
c
            ylwc(1,1)=ylwc(1,1)*comi2
            ylwc(2,1)=(ylwc(2,1)*croup(ly+1)*comi2
     &               +ca*(crolw(ly)-croup(ly+1)))/crolw(ly)
            ylwc(3,1)=ylwc(3,1)*comi2
            ylwc(4,1)=ylwc(4,1)*comi2
            do iz=1,ndepth
              if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
              if(sety0lw(iz))then
                do i=1,6
                  y0(i,2,iz)=y0(i,1,iz)*cb-y0(i,2,iz)*ca
                  y0(i,1,iz)=y0(i,1,iz)*comi2
                enddo
              endif
            enddo
          else
            do i=1,4
              ylwc(i,1)=ylwc(i,1)*cb-ylwc(i,2)*ca
            enddo
            ylwc(2,1)=ylwc(2,1)*croup(ly+1)/crolw(ly)
c
            ylwc(1,2)=ylwc(1,2)*comi2
            ylwc(2,2)=(ylwc(2,2)*croup(ly+1)*comi2
     &               +cb*(crolw(ly)-croup(ly+1)))/crolw(ly)
            ylwc(3,2)=ylwc(3,2)*comi2
            ylwc(4,2)=ylwc(4,2)*comi2
            do iz=1,ndepth
              if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
              if(sety0lw(iz))then
                do i=1,6
                  y0(i,1,iz)=y0(i,1,iz)*cb-y0(i,2,iz)*ca
                  y0(i,2,iz)=y0(i,2,iz)*comi2
                enddo
              endif
            enddo
          endif
        endif
c
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vpup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,1)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,1)=ylwc(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,4
            alf=alf+ylwc(i,2)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,4
            ylwc(i,2)=ylwc(i,2)-alf*ylwc(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,2)*dconjg(ylwc(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,2)=ylwc(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylwc,4,2,ly,ldeg,qpdifmatl,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).eq.ly)then
            do j=1,3
              do i=1,6
                y0(i,j,iz)=(0.d0,0.d0)
              enddo
            enddo
            do j=1,2
              y0(1,j,iz)=ylwc(1,j)
              y0(2,j,iz)=croup(ly)*crrup(ly)**2
     &             *(ylwc(1,j)*cgrup(ly)/crrup(ly)
     &             -comi2*ylwc(2,j)-ylwc(3,j))
              y0(3,j,iz)=ylwc(2,j)
              y0(5,j,iz)=ylwc(3,j)
              y0(6,j,iz)=ylwc(4,j)
            enddo
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
      if(lys.lt.lyob.or.
     &   lys.ge.lycm.and.lys.lt.lycc)then
        do j=1,2
          ylw(1,j)=ylwc(1,j)
          ylw(2,j)=croup(lys)*crrup(lys)**2
     &            *(ylwc(1,j)*cgrup(lys)/crrup(lys)
     &            -comi2*ylwc(2,j)-ylwc(3,j))
          ylw(3,j)=ylwc(2,j)
          ylw(4,j)=(0.d0,0.d0)
          ylw(5,j)=ylwc(3,j)
          ylw(6,j)=ylwc(4,j)
        enddo
        do i=1,6
          ylw(i,3)=(0.d0,0.d0)
        enddo
      endif
c
      do j=1,3
        ylw(1,j)=ylw(1,j)/crrup(lys)
        ylw(2,j)=ylw(2,j)/crrup(lys)**2
        ylw(3,j)=ylw(3,j)/crrup(lys)
        ylw(4,j)=ylw(4,j)/crrup(lys)**2
c        ylw(5,j)=ylw(5,j)
        ylw(6,j)=ylw(6,j)/crrup(lys)
      enddo
c
c     Undo radial scaling at each receiver, using its own radius.
c     Each active receiver belongs to exactly one side of the
c     source. The lower solution includes the source interface.
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(sety0up(iz).and..not.sety0lw(iz).or..not.sety0up(iz).and.sety0lw(iz))then
          do j=1,3
            y0(1,j,iz)=y0(1,j,iz)/crrup(rec_layer(iz))
            y0(2,j,iz)=y0(2,j,iz)/crrup(rec_layer(iz))**2
            y0(3,j,iz)=y0(3,j,iz)/crrup(rec_layer(iz))
            y0(4,j,iz)=y0(4,j,iz)/crrup(rec_layer(iz))**2
c          y0(5,j)=y0(5,j)
            y0(6,j,iz)=y0(6,j,iz)/crrup(rec_layer(iz))
          enddo
        else
          stop 'Error #1 in qpspropg!'
        endif
      enddo
c
c===============================================================================
c     source function
c===============================================================================
c
      if(vsup(lys).le.0.d0)then
        do istp=1,2
          do i=1,4
            b4(i,istp)=(0.d0,0.d0)
          enddo
          b4(istp,istp)=(1.d0,0.d0)
        enddo
        do j=1,2
          do i=1,2
            coef4(i,j)=yup(i,j)
            coef4(i,j+2)=-ylw(i,j)
          enddo
          do i=3,4
            coef4(i,j)=yup(i+2,j)
            coef4(i,j+2)=-ylw(i+2,j)
          enddo
        enddo
        key=0
        call cdsvd500(coef4,b4,4,2,0.d0,key)
        if(key.eq.0)then
          print *,' Warning in qpspropg: anormal exit from cdsvd500!'
          return
        endif
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).lt.lys)then
            do istp=1,2
              do i=1,6
                ypsv(i,istp,iz)=(0.d0,0.d0)
                do j=1,2
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)+b4(j,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          else
            do istp=1,2
              do i=1,6
                ypsv(i,istp,iz)=(0.d0,0.d0)
                do j=1,2
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)+b4(j+2,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          endif
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          do istp=3,4
            do i=1,6
              ypsv(i,istp,iz)=(0.d0,0.d0)
            enddo
          enddo
        enddo
      else
        do istp=1,4
          do i=1,6
            b6(i,istp)=(0.d0,0.d0)
          enddo
          b6(istp,istp)=(1.d0,0.d0)
        enddo
        do j=1,3
          do i=1,6
            coef6(i,j)=yup(i,j)
            coef6(i,j+3)=-ylw(i,j)
          enddo
        enddo
        key=0
        call cdsvd500(coef6,b6,6,4,0.d0,key)
        if(key.eq.0)then
          print *,' Warning in qpspropg: anormal exit from cdsvd500!'
          return
        endif
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).lt.lys)then
            do istp=1,4
              do i=1,6
                ypsv(i,istp,iz)=(0.d0,0.d0)
                do j=1,3
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)+b6(j,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          else
            do istp=1,4
              do i=1,6
                ypsv(i,istp,iz)=(0.d0,0.d0)
                do j=1,3
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)+b6(j+3,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          endif
        enddo
      endif
c
      if(lylwa.le.0)return
c
c===============================================================================
c
      sety0lw=.false.
c
c     propagation within inner core
c
      if(lylwa.ge.lycc)then
c
c       lowest layer is within inner core
c
        lyswap=lylwa
        call qpstart6g(ldeg,lyswap,1,ylw)
c
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(lylwa.eq.rec_layer(iz).and.lylwa.ge.lys)then
            call cmemcpy(ylw,y0(1,1,iz),18)
            sety0lw(iz)=.true.
          endif
        enddo
      endif
c
      do ly=lylwa-1,max0(lycc,lys),-1
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vsup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,1)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,1)=ylw(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,2)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,2)=ylw(i,2)-alf*ylw(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,2)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,2)=ylw(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          bet=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,3)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
            bet=bet+ylw(i,3)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,3)=ylw(i,3)-alf*ylw(i,1)-bet*ylw(i,2)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)-alf*y0(i,1,iz)-bet*y0(i,2,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,3)*dconjg(ylw(i,3))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,3)=ylw(i,3)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylw,6,3,ly,ldeg,qpdifmats,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            call cmemcpy(ylw,y0(1,1,iz),18)
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
c===============================================================================
c
c     propagation within outer core
c
      if(lys.lt.lycc)then
        if(lylwa.ge.lycc)then
c
c         interface conditions: solid to liquid
c
          y4max=0.d0
          do j=1,3
            if(y4max.lt.cdabs(ylw(4,j)))then
              y4max=cdabs(ylw(4,j))
              j0=j
            endif
          enddo
          do i=1,6
            cyswap=ylw(i,j0)
            ylw(i,j0)=ylw(i,3)
            ylw(i,3)=cyswap
          enddo
          do j=1,2
            ylwc(1,j)=ylw(4,3)*ylw(1,j)-ylw(4,j)*ylw(1,3)
            ylwc(2,j)=ylw(4,3)*ylw(2,j)-ylw(4,j)*ylw(2,3)
            ylwc(3,j)=ylw(4,3)*ylw(5,j)-ylw(4,j)*ylw(5,3)
            ylwc(4,j)=ylw(4,3)*ylw(6,j)-ylw(4,j)*ylw(6,3)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                cyswap=y0(i,j0,iz)
                y0(i,j0,iz)=y0(i,3,iz)
                y0(i,3,iz)=cyswap
              enddo
              do j=1,2
                do i=1,6
                  y0(i,j,iz)=ylw(4,3)*y0(i,j,iz)-ylw(4,j)*y0(i,3,iz)
                enddo
              enddo
              do i=1,6
                y0(i,3,iz)=(0.d0,0.d0)
              enddo
            endif
          enddo
c
c         y2 = Ut
c
          do j=1,2
            c(j)=-ylwc(2,j)/crolw(lycc-1)/crrlw(lycc-1)**2
     &          +ylwc(1,j)*cgrlw(lycc-1)/crrlw(lycc-1)-ylwc(3,j)
          enddo
          do i=1,4
            ylwc(i,1)=c(2)*ylwc(i,1)-c(1)*ylwc(i,2)
          enddo
          ylwc(2,1)=(0.d0,0.d0)
          do i=1,4
            ylwc(i,2)=comi2*ylwc(i,2)
          enddo
          ylwc(2,2)=c(2)
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=c(2)*y0(i,1,iz)-c(1)*y0(i,2,iz)
                y0(i,2,iz)=comi2*y0(i,2,iz)
              enddo
            endif
          enddo
        else if(lylwa.ge.lycm)then
c
c         lowest layer is within the liquid core
c
          lyswap=lylwa
          call qpstart4g(ldeg,lyswap,1,ylwc)
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(lylwa.eq.rec_layer(iz).and.lylwa.ge.lys)then
              do j=1,3
                do i=1,6
                  y0(i,j,iz)=(0.d0,0.d0)
                enddo
              enddo
              do j=1,2
                y0(1,j,iz)=ylwc(1,j)
                y0(2,j,iz)=croup(lylwa)*crrup(lylwa)**2
     &               *(ylwc(1,j)*cgrup(lylwa)/crrup(lylwa)
     &               -comi2*ylwc(2,j)-ylwc(3,j))
                y0(3,j,iz)=ylwc(2,j)
                y0(5,j,iz)=ylwc(3,j)
                y0(6,j,iz)=ylwc(4,j)
              enddo
              sety0lw(iz)=.true.
            endif
          enddo
        endif
      endif
c
      do ly=min0(lylwa-1,lycc-1),max0(lycm,lys),-1
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vpup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,1)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,1)=ylwc(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,4
            alf=alf+ylwc(i,2)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,4
            ylwc(i,2)=ylwc(i,2)-alf*ylwc(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,2)*dconjg(ylwc(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,2)=ylwc(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylwc,4,2,ly,ldeg,qpdifmatl,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            do j=1,3
              do i=1,6
                y0(i,j,iz)=(0.d0,0.d0)
              enddo
            enddo
            do j=1,2
              y0(1,j,iz)=ylwc(1,j)
              y0(2,j,iz)=croup(ly)*crrup(ly)**2
     &             *(ylwc(1,j)*cgrup(ly)/crrup(ly)
     &             -comi2*ylwc(2,j)-ylwc(3,j))
              y0(3,j,iz)=ylwc(2,j)
              y0(5,j,iz)=ylwc(3,j)
              y0(6,j,iz)=ylwc(4,j)
            enddo
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
c===============================================================================
c
c     propagation from core-mantle boundary to source or ocean bottom
c
      if(lys.lt.lycm)then
        if(lylwa.ge.lycm)then
c
c         interface conditions: liquid to solid
c
          do j=1,2
            ylw(1,j)=ylwc(1,j)
            ylw(2,j)=croup(lycm)*crrup(lycm)**2
     &              *(ylwc(1,j)*cgrup(lycm)/crrup(lycm)
     &              -comi2*ylwc(2,j)-ylwc(3,j))
            ylw(3,j)=ylwc(2,j)
            ylw(4,j)=(0.d0,0.d0)
            ylw(5,j)=ylwc(3,j)
            ylw(6,j)=ylwc(4,j)
          enddo
          ylw(1,3)=(0.d0,0.d0)
          ylw(2,3)=(0.d0,0.d0)
          ylw(3,3)=(1.d0,0.d0)
          ylw(4,3)=(0.d0,0.d0)
          ylw(5,3)=(0.d0,0.d0)
          ylw(6,3)=(0.d0,0.d0)
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(lycm.eq.rec_layer(iz).and.lycm.ge.lys)then
              call cmemcpy(ylw,y0(1,1,iz),18)
              sety0lw(iz)=.true.
            endif
          enddo
        else if(lylwa.ge.lyob)then
c
c         lowest layer is within the mantle
c
          lyswap=lylwa
          call qpstart6g(ldeg,lyswap,1,ylw)
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(lylwa.eq.rec_layer(iz).and.lylwa.ge.lys)then
              call cmemcpy(ylw,y0(1,1,iz),18)
              sety0lw(iz)=.true.
            endif
          enddo
        endif
      endif
c
      do ly=min0(lylwa-1,lycm-1),max0(lys,lyob),-1
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vsup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,1)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,1)=ylw(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,2)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,2)=ylw(i,2)-alf*ylw(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,2)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,2)=ylw(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          bet=(0.d0,0.d0)
          do i=1,6
            alf=alf+ylw(i,3)*dconjg(ylw(i,1))/cypnorm(i,ly)**2
            bet=bet+ylw(i,3)*dconjg(ylw(i,2))/cypnorm(i,ly)**2
          enddo
          do i=1,6
            ylw(i,3)=ylw(i,3)-alf*ylw(i,1)-bet*ylw(i,2)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)-alf*y0(i,1,iz)-bet*y0(i,2,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,6
            cyabs=cyabs+ylw(i,3)*dconjg(ylw(i,3))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,6
            ylw(i,3)=ylw(i,3)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,3,iz)=y0(i,3,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylw,6,3,ly,ldeg,qpdifmats,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            call cmemcpy(ylw,y0(1,1,iz),18)
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
c===============================================================================
c
c     propagation from ocean bottom to source in atmosphere
c
      if(lys.lt.lyob)then
        if(lylwa.ge.lyob)then
c
c         interface conditions: solid to liquid
c
          y4max=0.d0
          do j=1,3
            if(y4max.lt.cdabs(ylw(4,j)))then
              y4max=cdabs(ylw(4,j))
              j0=j
            endif
          enddo
          do i=1,6
            cyswap=ylw(i,j0)
            ylw(i,j0)=ylw(i,3)
            ylw(i,3)=cyswap
          enddo
          do j=1,2
            ylwc(1,j)=ylw(4,3)*ylw(1,j)-ylw(4,j)*ylw(1,3)
            ylwc(2,j)=ylw(4,3)*ylw(2,j)-ylw(4,j)*ylw(2,3)
            ylwc(3,j)=ylw(4,3)*ylw(5,j)-ylw(4,j)*ylw(5,3)
            ylwc(4,j)=ylw(4,3)*ylw(6,j)-ylw(4,j)*ylw(6,3)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                cyswap=y0(i,j0,iz)
                y0(i,j0,iz)=y0(i,3,iz)
                y0(i,3,iz)=cyswap
              enddo
              do j=1,2
                do i=1,6
                  y0(i,j,iz)=ylw(4,3)*y0(i,j,iz)-ylw(4,j)*y0(i,3,iz)
                enddo
              enddo
              do i=1,6
                y0(i,3,iz)=(0.d0,0.d0)
              enddo
            endif
          enddo
c
c         y2 = Ut
c
          do j=1,2
            c(j)=-ylwc(2,j)/crolw(lyob-1)/crrlw(lyob-1)**2
     &          +ylwc(1,j)*cgrlw(lyob-1)/crrlw(lyob-1)-ylwc(3,j)
          enddo
          do i=1,4
            ylwc(i,1)=c(2)*ylwc(i,1)-c(1)*ylwc(i,2)
          enddo
          ylwc(2,1)=(0.d0,0.d0)
          do i=1,4
            ylwc(i,2)=comi2*ylwc(i,2)
          enddo
          ylwc(2,2)=c(2)
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=c(2)*y0(i,1,iz)-c(1)*y0(i,2,iz)
                y0(i,2,iz)=comi2*y0(i,2,iz)
              enddo
            endif
          enddo
        else if(lylwa.lt.lyob)then
c
c         lowest layer is within the atmosphere
c
          lyswap=lylwa
          call qpstart4g(ldeg,lyswap,1,ylwc)
c
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(lylwa.eq.rec_layer(iz).and.lylwa.ge.lys)then
              do j=1,3
                do i=1,6
                  y0(i,j,iz)=(0.d0,0.d0)
                enddo
              enddo
              do j=1,2
                y0(1,j,iz)=ylwc(1,j)
                y0(2,j,iz)=croup(lylwa)*crrup(lylwa)**2
     &               *(ylwc(1,j)*cgrup(lylwa)/crrup(lylwa)
     &               -comi2*ylwc(2,j)-ylwc(3,j))
                y0(3,j,iz)=ylwc(2,j)
                y0(5,j,iz)=ylwc(3,j)
                y0(6,j,iz)=ylwc(4,j)
              enddo
              sety0lw(iz)=.true.
            endif
          enddo
        endif
      endif
c
      do ly=min0(lylwa-1,lyob-1),lys,-1
        if(lyob.gt.lyos.and.ly.eq.lyos-1)then
c
c         interface ocean bottom to atmosphere
c
          ca=ylwc(1,1)*cgrlw(ly)/crrlw(ly)-ylwc(3,1)
          cb=ylwc(1,2)*cgrlw(ly)/crrlw(ly)-ylwc(3,2)
c
          if(cdabs(ca).gt.cdabs(cb))then
            do i=1,4
              ylwc(i,2)=ylwc(i,1)*cb-ylwc(i,2)*ca
            enddo
            ylwc(2,2)=ylwc(2,2)*croup(ly+1)/crolw(ly)
c
            ylwc(1,1)=ylwc(1,1)*comi2
            ylwc(2,1)=(ylwc(2,1)*croup(ly+1)*comi2
     &               +ca*(crolw(ly)-croup(ly+1)))/crolw(ly)
            ylwc(3,1)=ylwc(3,1)*comi2
            ylwc(4,1)=ylwc(4,1)*comi2
            do iz=1,ndepth
              if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
              if(sety0lw(iz))then
                do i=1,6
                  y0(i,2,iz)=y0(i,1,iz)*cb-y0(i,2,iz)*ca
                  y0(i,1,iz)=y0(i,1,iz)*comi2
                enddo
              endif
            enddo
          else
            do i=1,4
              ylwc(i,1)=ylwc(i,1)*cb-ylwc(i,2)*ca
            enddo
            ylwc(2,1)=ylwc(2,1)*croup(ly+1)/crolw(ly)
c
            ylwc(1,2)=ylwc(1,2)*comi2
            ylwc(2,2)=(ylwc(2,2)*croup(ly+1)*comi2
     &               +cb*(crolw(ly)-croup(ly+1)))/crolw(ly)
            ylwc(3,2)=ylwc(3,2)*comi2
            ylwc(4,2)=ylwc(4,2)*comi2
            do iz=1,ndepth
              if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
              if(sety0lw(iz))then
                do i=1,6
                  y0(i,1,iz)=y0(i,1,iz)*cb-y0(i,2,iz)*ca
                  y0(i,2,iz)=y0(i,2,iz)*comi2
                enddo
              endif
            enddo
          endif
        endif
c
        h=rrup(ly)-rrlw(ly)
        nly=1+idint(h*dmax1(f/vpup(ly),dble(ldeg)/rrlw(ly)))/5
        dlnr=dlog(rrup(ly)/rrlw(ly))/dble(nly)
        rr2=rrlw(ly)
        do ily=1,nly
          rr1=rr2
          rr2=rrlw(ly)*dexp(dble(ily)*dlnr)
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,1)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,1)=ylwc(i,1)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,1,iz)=y0(i,1,iz)*cyabs
              enddo
            endif
          enddo
c
          alf=(0.d0,0.d0)
          do i=1,4
            alf=alf+ylwc(i,2)*dconjg(ylwc(i,1))/cypnorm(i,ly)**2
          enddo
          do i=1,4
            ylwc(i,2)=ylwc(i,2)-alf*ylwc(i,1)
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)-alf*y0(i,1,iz)
              enddo
            endif
          enddo
c
          cyabs=(0.d0,0.d0)
          do i=1,4
            cyabs=cyabs+ylwc(i,2)*dconjg(ylwc(i,2))/cypnorm(i,ly)**2
          enddo
          cyabs=(1.d0,0.d0)/cdsqrt(cyabs)
          do i=1,4
            ylwc(i,2)=ylwc(i,2)*cyabs
          enddo
          do iz=1,ndepth
            if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
            if(sety0lw(iz))then
              do i=1,6
                y0(i,2,iz)=y0(i,2,iz)*cyabs
              enddo
            endif
          enddo
c
          call ruku(ylwc,4,2,ly,ldeg,qpdifmatl,rr1,rr2,nruku(ldeg,ly))
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(ly.eq.rec_layer(iz))then
            do j=1,3
              do i=1,6
                y0(i,j,iz)=(0.d0,0.d0)
              enddo
            enddo
            do j=1,2
              y0(1,j,iz)=ylwc(1,j)
              y0(2,j,iz)=croup(ly)*crrup(ly)**2
     &             *(ylwc(1,j)*cgrup(ly)/crrup(ly)
     &             -comi2*ylwc(2,j)-ylwc(3,j))
              y0(3,j,iz)=ylwc(2,j)
              y0(5,j,iz)=ylwc(3,j)
              y0(6,j,iz)=ylwc(4,j)
            enddo
            sety0lw(iz)=.true.
          endif
        enddo
      enddo
c
      if(lys.lt.lyob.or.
     &   lys.ge.lycm.and.lys.lt.lycc)then
        do j=1,2
          ylw(1,j)=ylwc(1,j)
          ylw(2,j)=croup(lys)*crrup(lys)**2
     &            *(ylwc(1,j)*cgrup(lys)/crrup(lys)
     &            -comi2*ylwc(2,j)-ylwc(3,j))
          ylw(3,j)=ylwc(2,j)
          ylw(4,j)=(0.d0,0.d0)
          ylw(5,j)=ylwc(3,j)
          ylw(6,j)=ylwc(4,j)
        enddo
        do i=1,6
          ylw(i,3)=(0.d0,0.d0)
        enddo
      endif
c
      do j=1,3
        ylw(1,j)=ylw(1,j)/crrup(lys)
        ylw(2,j)=ylw(2,j)/crrup(lys)**2
        ylw(3,j)=ylw(3,j)/crrup(lys)
        ylw(4,j)=ylw(4,j)/crrup(lys)**2
c        ylw(5,j)=ylw(5,j)
        ylw(6,j)=ylw(6,j)/crrup(lys)
      enddo
c
      do iz=1,ndepth
        if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
        if(sety0lw(iz))then
          do j=1,3
            y0(1,j,iz)=y0(1,j,iz)/crrup(rec_layer(iz))
            y0(2,j,iz)=y0(2,j,iz)/crrup(rec_layer(iz))**2
            y0(3,j,iz)=y0(3,j,iz)/crrup(rec_layer(iz))
            y0(4,j,iz)=y0(4,j,iz)/crrup(rec_layer(iz))**2
c          y0(5,j)=y0(5,j)
            y0(6,j,iz)=y0(6,j,iz)/crrup(rec_layer(iz))
          enddo
        else if(.not.sety0up(iz))then
          stop 'Error #2 in qpspropg!'
        endif
      enddo
c
c===============================================================================
c     source function
c===============================================================================
c
      if(vsup(lys).le.0.d0)then
        do istp=1,2
          do i=1,4
            b4(i,istp)=(0.d0,0.d0)
          enddo
          b4(istp,istp)=(1.d0,0.d0)
        enddo
        do j=1,2
          do i=1,2
            coef4(i,j)=yup(i,j)
            coef4(i,j+2)=-ylw(i,j)
          enddo
          do i=3,4
            coef4(i,j)=yup(i+2,j)
            coef4(i,j+2)=-ylw(i+2,j)
          enddo
        enddo
        key=0
        call cdsvd500(coef4,b4,4,2,0.d0,key)
        if(key.eq.0)then
          print *,' Warning in qpspropg: anormal exit from cdsvd500!'
          return
        endif
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).lt.lys)then
            do istp=1,2
              do i=1,6
                do j=1,2
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)-b4(j,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          else
            do istp=1,2
              do i=1,6
                do j=1,2
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)-b4(j+2,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          endif
        enddo
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          do istp=3,4
            do i=1,6
              ypsv(i,istp,iz)=(0.d0,0.d0)
            enddo
          enddo
        enddo
      else
        do istp=1,4
          do i=1,6
            b6(i,istp)=(0.d0,0.d0)
          enddo
          b6(istp,istp)=(1.d0,0.d0)
        enddo
        do j=1,3
          do i=1,6
            coef6(i,j)=yup(i,j)
            coef6(i,j+3)=-ylw(i,j)
          enddo
        enddo
        key=0
        call cdsvd500(coef6,b6,6,4,0.d0,key)
        if(key.eq.0)then
          print *,' Warning in qpspropg: anormal exit from cdsvd500!'
          return
        endif
        do iz=1,ndepth
          if(rec_layer(iz).lt.lyup.or.rec_layer(iz).gt.lylw)cycle
          if(rec_layer(iz).lt.lys)then
            do istp=1,4
              do i=1,6
                do j=1,3
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)-b6(j,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          else
            do istp=1,4
              do i=1,6
                do j=1,3
                  ypsv(i,istp,iz)=ypsv(i,istp,iz)-b6(j+3,istp)*y0(i,j,iz)
                enddo
              enddo
            enddo
          endif
        enddo
      endif
c
      return
      end