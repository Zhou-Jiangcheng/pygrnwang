c     Point sources in north/east/down coordinates. Columns are
c     x,y,z [m], NN,NE,ND,EE,ED,DD [N m], FN,FE,FD [N].
      subroutine edcfull(ns,nrec,src,folder)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      include 'edcglobal.h'
      integer ns,nrec
      double precision src(12,ns)
      character*(*) folder
      double precision x(NRECMAX),y(NRECMAX),zr
      double precision disp(NRECMAX,3),strain(NRECMAX,6)
      double precision tilt(NRECMAX,2),lambda,mu
      common/obsarray/x,y,zr,disp,strain,tilt
      common/elasticity/lambda,mu
      integer i,j,k,iz,ir,nt,nr,nz,mode,ncol,ntyp(6)
      integer na,nb
      double precision head(7),h(7),dr,dz,r,a,b,dx,dy
      double precision c,s,c2,s2,u,v,p,q,m(6),f(3),iso
      double precision d(10),w(10),er,et,ez,ert,erz,etz
      double precision gr,gt,ur,ut,tol,zlow
      double precision, allocatable :: t(:,:,:)
      character*512 line
      character*16 label
      character*9 files(6)
      data files/'edgrn.mss','edgrn.mds','edgrn.mcl',
     &           'edgrn.iso','edgrn.fz','edgrn.fx'/
      data ntyp/1,2,3,0,4,5/
      if(.not.all(ieee_is_finite(src)))
     &    error stop 'Nonfinite point data'
      disp(1:nrec,:)=0.d0
      strain(1:nrec,:)=0.d0
      tilt(1:nrec,:)=0.d0
c     Keep one radial table resident. Validate normalization and
c     geometry before summing any sources from the next table.
      do nt=1,6
        open(21,file=trim(folder)//files(nt),status='old')
        call getdata(21,line)
        read(line,*)na,h(1:2),nb,h(3:7),label,mode
        if(label.ne.'FULL'.or.mode.ne.ntyp(nt))
     &    error stop 'Wrong EDGRN FULL kernel'
        if(nt.eq.1)then
          nr=na
          nz=nb
          head=h
          if(nr.lt.2.or.nz.lt.2.or.h(1).lt.0.d0.or.
     &       nr.gt.10001.or.nz.gt.402.or.h(7).le.0.d0.or.
     &       .not.all(ieee_is_finite(h)).or.
     &       h(2).le.h(1).or.h(4).le.h(3))
     &      error stop 'Invalid EDGRN FULL grid'
          dr=(h(2)-h(1))/dble(nr-1)
          dz=(h(4)-h(3))/dble(nz-1)
          zr=h(5)
          lambda=h(6)
          mu=h(7)
        else if(na.ne.nr.or.nb.ne.nz.or.any(h.ne.head))then
          error stop 'Incompatible EDGRN FULL grids'
        endif
        ncol=7
        if(nt.eq.1.or.nt.eq.2.or.nt.eq.6)ncol=10
        allocate(t(ncol,nr,nz))
        read(21,*)t
        close(21)
        if(.not.all(ieee_is_finite(t)))
     &    error stop 'Nonfinite EDGRN FULL table'
        do j=1,ns
          m=src(4:9,j)
          f=src(10:12,j)
          iso=(m(1)+m(4)+m(6))/3.d0
c         Avoid applying an out-of-range depth to a zero-weight row.
          if(nt.eq.1.and.m(2).eq.0.d0.and.m(1).eq.m(4))cycle
          if(nt.eq.2.and.m(3).eq.0.d0.and.m(5).eq.0.d0)cycle
          if(nt.eq.3.and.m(6).eq.iso)cycle
          if(nt.eq.4.and.iso.eq.0.d0)cycle
          if(nt.eq.5.and.f(3).eq.0.d0)cycle
          if(nt.eq.6.and.f(1).eq.0.d0.and.f(2).eq.0.d0)cycle
          v=(src(3,j)-head(3))/dz
          if(v.lt.-1.d-8.or.v.gt.nz-1+1.d-8)
     &      error stop 'Point depth outside FULL table'
          v=max(0.d0,min(v,dble(nz-1)))
          iz=min(int(v)+1,nz-1)
          b=v-(iz-1)
          tol=1.d-12*max(1.d0,zr,head(4))
          zlow=head(3)+dble(iz-1)*dz
          do i=1,nrec
            dx=x(i)-src(1,j)
            dy=y(i)-src(2,j)
            r=hypot(dx,dy)
            if(r.eq.0.d0.and.src(3,j).eq.zr)
     &        error stop 'Coincident point source and receiver'
            u=(r-head(1))/dr
            if(u.lt.-1.d-8.or.u.gt.nr-1+1.d-8)
     &        error stop 'Range outside FULL table'
            u=max(0.d0,min(u,dble(nr-1)))
            ir=min(int(u)+1,nr-1)
            a=u-(ir-1)
c           A zero at the singular grid node is only a placeholder.
            if(head(1).eq.0.d0.and.ir.eq.1.and.
     &         a.lt.1.d0-1.d-12)then
              if((abs(zlow-zr).le.tol.and.b.lt.1.d0-1.d-12)
     &          .or.(abs(zlow+dz-zr).le.tol.and.b.gt.1.d-12))
     &          error stop 'Interpolation touches singular node'
            endif
            c=1.d0
            s=0.d0
            if(r.gt.0.d0)then
              c=dx/r
              s=dy/r
            endif
            c2=c*c-s*s
            s2=2.d0*c*s
            q=0.d0
            select case(nt)
            case(1)
              p=m(2)*s2+0.5d0*(m(1)-m(4))*c2
              q=m(2)*c2-0.5d0*(m(1)-m(4))*s2
            case(2)
              p=m(3)*c+m(5)*s
              q=m(3)*s-m(5)*c
            case(3)
              p=m(6)-iso
            case(4)
              p=iso
            case(5)
              p=f(3)
            case(6)
              p=f(1)*c+f(2)*s
              q=f(1)*s-f(2)*c
            end select
            do k=1,ncol
              w(k)=(1.d0-b)*((1.d0-a)*t(k,ir,iz)
     &              +a*t(k,ir+1,iz))
     &              +b*((1.d0-a)*t(k,ir,iz+1)
     &              +a*t(k,ir+1,iz+1))
            enddo
c           Order two has uz=O(r**2). A linear first cell would
c           leave a false constant in the azimuthal tilt uz/r.
            if(nt.eq.1.and.ir.eq.1.and.head(1).eq.0.d0)
     &        w(1)=a*w(1)
            if(ncol.eq.7)then
              d=(/w(1),w(2),0.d0,w(3),w(4),w(5),
     &             w(6),0.d0,0.d0,w(7)/)
            else
              d=w
            endif
            ur=p*d(2)
            ut=q*d(3)
            ez=p*d(4)
            er=p*d(5)
            et=p*d(6)
            erz=p*d(7)
            ert=q*d(8)
            etz=q*d(9)
            gr=p*d(10)
            gt=0.d0
            if(nt.eq.1.and.r.gt.0.d0)then
              gt=2.d0*q*d(1)/r
            else if(nt.eq.2.or.nt.eq.6)then
c             The two order-one kernels share the same axis limit.
              if(r.eq.0.d0)then
                gt=-q*d(10)
              else
                gt=-q*d(1)/r
              endif
            endif
            disp(i,1)=disp(i,1)+ur*c-ut*s
            disp(i,2)=disp(i,2)+ur*s+ut*c
            disp(i,3)=disp(i,3)+p*d(1)
            strain(i,1)=strain(i,1)+er*c*c+et*s*s-ert*s2
            strain(i,2)=strain(i,2)+er*s*s+et*c*c+ert*s2
            strain(i,3)=strain(i,3)+ez
            strain(i,4)=strain(i,4)+0.5d0*(er-et)*s2+ert*c2
            strain(i,5)=strain(i,5)+erz*s+etz*c
            strain(i,6)=strain(i,6)+erz*c-etz*s
            tilt(i,1)=tilt(i,1)+(2.d0*erz-gr)*c-(2.d0*etz-gt)*s
            tilt(i,2)=tilt(i,2)+(2.d0*erz-gr)*s+(2.d0*etz-gt)*c
          enddo
        enddo
        deallocate(t)
      enddo
      end
