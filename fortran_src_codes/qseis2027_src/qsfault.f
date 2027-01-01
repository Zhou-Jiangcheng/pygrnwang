      subroutine qsfault(patch,npatch,srate,grouped)
c     Midpoint quadrature over one or more rectangular dislocations.
c     All coordinates are north/east/down, with lengths in km on input.
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      include 'qsglobal.h'
      integer*4 npatch
      real*8 patch(15,npatch),srate
      logical grouped
      integer*4 nfull,limit,first,batch,ip,id,i,it,nch,nout
      integer*4 ich(19,6),channel(19),idx(ndepmax),order(nr)
      integer*4,parameter :: family(19)=
     &    (/1,1,1,2,3,3,3,3,3,3,4,4,4,4,4,4,5,5,5/)
      real*8 pi,deg,refaz(nr),refdist(nr),north(nr),east(nr)
      character*176 names(19)
      complex*16,allocatable :: bank(:,:,:,:),total(:,:,:,:)
      complex*16,allocatable :: grns(:,:,:),local(:,:,:),phase(:)
c
      if(any(.not.ieee_is_finite(patch)).or.any(patch(3:5,:).lt.0.d0)
     &   .or.any(patch(7,:).lt.0.d0).or.any(patch(7,:).gt.90.d0)
     &   .or.any(patch(9:10,:).lt.0.d0).or.any(patch(13,:).lt.0.d0))
     &  error stop 'Invalid fault geometry, moment or rupture timing'
      if(any(patch(11:12,:).lt.1.d0).or.
     &   any(patch(11:12,:).ge.huge(i)).or.
     &   any(patch(11:12,:).ne.aint(patch(11:12,:))))
     &  error stop 'Fault mesh counts must be positive integers'
      do ip=1,npatch
        if(any(patch(4:5,ip).eq.0.d0).and.
     &    (any(patch(4:5,ip).ne.0.d0).or.any(patch(11:12,ip).ne.1.d0)))
     &    error stop 'Point patches require L=W=0 and a 1 by 1 mesh'
      enddo
      pi=4.d0*datan(1.d0)
      deg=pi/180.d0
      refaz=azimuth(1:nr)
      refdist=ranges(1:nr,1)
      if(any(refdist.lt.0.d0).or.any(.not.ieee_is_finite(refdist))
     &   .or.any(.not.ieee_is_finite(refaz)))
     &  error stop 'Invalid receiver distance or azimuth'
      north=refdist*dcos(refaz*deg)
      east=refdist*dsin(refaz*deg)
      names=outfile(:,7)
      nfull=n0
      iexist=0
      calsh=.true.
      ich=0
      channel=0
      nout=0
      do i=1,19
        if(outsel(family(i)).ne.1)cycle
        nout=nout+1
        channel(i)=nout
        do it=1,4
          ich(i,it)=4*(nout-1)+it
        enddo
      enddo
      if(nout.eq.0)error stop 'No observable selected'
      nch=4*nout
      allocate(grns(nf,nr,7),local(nf,nr,nout),phase(nf))
c     Use the same one-GiB target as the point-source bank.
      limit=int(max(1_8,67108864_8/(int(nf,8)*nr*(nch+nout))))
      if(grouped)limit=1
      do first=1,nreq,limit
        batch=min(nreq-first+1,limit)
        allocate(total(nf,nr,nout,batch),bank(nf,nr,nch,batch))
        total=(0.d0,0.d0)
        do ip=1,npatch
          call rectangle(patch(:,ip))
        enddo
        r(1:nr)=refdist
        azimuth(1:nr)=refaz
        do id=1,batch
          call emit(first+id-1)
        enddo
        deallocate(total,bank)
      enddo
      contains

      subroutine rectangle(p)
      real*8 p(15),along(3),down(3),normal(3),slip(3)
      real*8 st,di,ra,a,b,delay,m(3,3)
      integer*4 nx,ny,j,k
      st=p(6)*deg
      di=p(7)*deg
      ra=p(8)*deg
      nx=int(p(11))
      ny=int(p(12))
      along=(/dcos(st),dsin(st),0.d0/)
      down=(/-dsin(st)*dcos(di),dcos(st)*dcos(di),dsin(di)/)
      normal=(/-dsin(st)*dsin(di),dcos(st)*dsin(di),-dcos(di)/)
      slip=dcos(ra)*along-dsin(ra)*down
      do j=1,3
        m(:,j)=(slip*normal(j)+normal*slip(j))*(p(9)/nx/ny)
      enddo
      mtensor=(/m(1,1),m(2,2),m(3,3),m(1,2),m(2,3),m(3,1)/)
      do k=1,ny
        b=(k-0.5d0)*p(5)/ny
        do j=1,nx
          a=(j-0.5d0)*p(4)/nx
          delay=p(10)
          if(p(13).gt.0.d0)
     &      delay=delay+hypot(a-p(14),b-p(15))/p(13)
          call cell(km2m*(p(:3)+a*along+b*down),delay)
        enddo
      enddo
      end subroutine

      subroutine cell(x,delay)
      real*8 x(3),delay,dist(nr),azi(nr),span,dn,de
      integer*4 ir,j,n,nb,lf,ierr
      zs=x(3)
      if(zs.ge.rr0)error stop 'Invalid source depth'
c     The propagation grid and time-window cut use sorted distances.
c     Keep the inverse mapping to restore the station files on output.
      do ir=1,nr
        dn=north(ir)-x(1)
        de=east(ir)-x(2)
        dist(ir)=hypot(dn,de)
        azi(ir)=refaz(ir)
        if(dist(ir).gt.0.d0)azi(ir)=datan2(de,dn)/deg
        j=ir
        do while(j.gt.1)
          if(dist(order(j-1)).le.dist(ir))exit
          order(j)=order(j-1)
          j=j-1
        enddo
        order(j)=ir
      enddo
      r(1:nr)=dist(order)
      azimuth(1:nr)=azi(order)
      ndepth=1
      span=0.d0
      nb=0
      do j=1,batch
        n0=nfull
        zr=zlist(first+j-1)
        if(zr.eq.zs.and.r(1).eq.0.d0)
     &    error stop 'Receiver coincides with fault quadrature point'
        zrrs=zr
        zrec(1)=zr
        call qslayer(ierr)
        call qscut
        nb=max(nb,n0)
        span=max(span,srate*r(nr),3.d0*sum(hp(1:lp-1)))
        marine(j)=.false.
        if(lzr.lt.lp)marine(j)=vs(nno(lzr)).lt.vspmin*vp(nno(lzr))
     &       .and.vs(nno(lzr+1)).lt.vspmin*vp(nno(lzr+1))
        ranges(1:nr,j)=r(1:nr)
        idx(j)=j
      enddo
      if(span.le.0.d0)error stop 'Empty fault wavenumber grid'
      n0=nb
      ndepth=batch
      zrec(:batch)=zlist(first:first+batch-1)
      zr=zrec(1)
      zrrs=zr
      call qslayer(ierr)
      call qsfilters
      n=nno(ls)
      if(vs(n).le.vspmin*vp(n))error stop 'Fault in fluid layer'
      call qssource(ro(n),vp(n),vs(n))
      call qswvint(span,bank,ich,nch,idx)
c     A delay is a translation on the damped Fourier contour.
      do lf=1,nf
        phase(lf)=cdexp(-2.d0*pi*delay*dcmplx(-fi,(lf-1)*df))
      enddo
      do id=1,batch
        do i=1,19
          if(channel(i).eq.0)cycle
          do it=1,4
            grns(:,:,it)=bank(:,:,ich(i,it),id)
          enddo
          call qsmultis(.false.,i,grns)
          local(:,:,channel(i))=grns(:,:,7)
        enddo
        do ir=1,nr
          j=order(ir)
          call accumulate(ir,j,(azimuth(ir)-refaz(j))*deg)
        enddo
      enddo
      end subroutine

      subroutine accumulate(ir,j,angle)
c     Convert local radial and transverse axes to the reference axes
c     at this receiver. The tensor blocks store tt before rr.
      integer*4 ir,j,k,lf
      real*8 angle,c,s
      complex*16 v(19),vr,vt,tt,rr,rt
      c=dcos(angle)
      s=dsin(angle)
      do lf=1,nf
        do k=1,19
          if(channel(k).gt.0)v(k)=local(lf,ir,channel(k))
        enddo
        do k=1,17,16
          if(channel(k).eq.0)cycle
          vr=v(k+1)
          vt=v(k+2)
          v(k+1)=c*vr-s*vt
          v(k+2)=s*vr+c*vt
        enddo
        do k=5,11,6
          if(channel(k).eq.0)cycle
          vr=v(k+1)
          vt=v(k+2)
          v(k+1)=c*vr-s*vt
          v(k+2)=s*vr+c*vt
          tt=v(k+3)
          rr=v(k+4)
          rt=v(k+5)
          v(k+3)=c*c*tt+s*s*rr+2.d0*c*s*rt
          v(k+4)=s*s*tt+c*c*rr-2.d0*c*s*rt
          v(k+5)=(c*c-s*s)*rt+c*s*(rr-tt)
        enddo
        do k=1,19
          if(channel(k).eq.0)cycle
          total(lf,j,channel(k),id)=total(lf,j,channel(k),id)
     &                             +phase(lf)*v(k)
        enddo
      enddo
      end subroutine

      subroutine emit(index_z)
      integer*4 index_z,pos,k
      character*6 suffix
      if(multir)then
        suffix='_z0000'
        pos=index_z
        do k=6,3,-1
          suffix(k:k)=achar(iachar('0')+mod(pos,10))
          pos=pos/10
        enddo
      endif
      do k=1,19
        if(channel(k).eq.0.or.(k.le.3.and.marine(id)))cycle
        if(multir)then
          pos=index(names(k),'.',back=.true.)
          outfile(k,7)=names(k)(:pos-1)//suffix//names(k)(pos:)
          flen(k,7)=len_trim(outfile(k,7))
        endif
        call qsfftinv(k,7,total(:,:,channel(k),id),' ')
      enddo
      end subroutine
      end
