      module qpalloc
c
c     CONSTANTS
c     =========
      integer*4 ndmax
      parameter(ndmax=2)
      real*8 PI,PI2
      parameter(PI=3.14159265358979d0,PI2=6.28318530717959d0)
      real*8 DEG2RAD,KM2M
      parameter(DEG2RAD=1.745329251994328d-02,KM2M=1.0d+03)
      real*8 BIGG
      parameter(BIGG=6.6732d-11)
      real*8 RESOLUT
      parameter(RESOLUT=0.01d0)
      real*8 FLTAPER
      parameter(FLTAPER=0.2d0)
      real*8 FSBUP,FSBLW,FSBREF
      parameter(FSBUP=1.0d+02,FSBLW=2.5d-04,FSBREF=1.0d+00)
      real*8 fbvatm,vlamb
      parameter(fbvatm=3.0d-03,vlamb=0.315d+03)
c
      logical*2 selpsv,selsh,setzh12a,setzh12t,isotherm
      logical*2 nogravity,freesurf
      logical*2 dispersion
c     Optional QSSP2027 record. Untagged decks use 2024 quadrature.
c     basis6 selects six output moment labels. nbasis counts the
c     work slots, four in compact mode on the reference meridian.
      logical :: basis6=.false., exact_decay=.false.
      logical :: compact_basis=.false.
      integer :: nbasis=1
      real*8 :: decay_limit=24.d0
      logical :: harmonic_mode=.false.
      real*8 :: harmonic_tol=0.d0
      real*8,allocatable :: source_slow(:)
      integer,allocatable :: source_base(:),source_cap(:)
      integer :: radial_max=-1
      integer,parameter :: nquad=200
      character*512 :: outprefix
c     Receiver grid in input order. rec_depth is measured from the
c     atmospheric top after reading the Earth model (metres).
      integer :: ndepth=1
      integer, allocatable :: rec_layer(:)
      real*8, allocatable :: rec_depth(:)
      character*512, allocatable :: rec_spec(:),rec_out(:)
      logical :: multi_input=.false.
c
      integer*4 ngrn,nt,ntcut,ntcutout,nf,nfcut,nhpf,nlpf,ilph,ihph
      integer*4 lyadd,ipatha,ipathb,ldeggr,ldegmin,ldegcut,ldegmax
      integer*4 nr,igfirst,iglast
      integer*4 ns,neq,nsf,l0,lymax
      integer*4 lys,lyr,lylwa,lylwb,lyos,lyob,lycm,lycc,ly0
      integer*4 icmp(11)
c
      real*8 dt,dtout,df,fi,fcut,fgr,rratmos,depatmos
      real*8 rearth,minpath,maxpath
      real*8 slwmax,slwlwcut,slwupcut,f1corner,f2corner
      real*8 dpr,freeairgrd
      real*8 qsmin,togsmin
c
      complex*16 comi,comi2
c
      character*512 dispout(3),veloout(3),acceout(3),
     &             rotaout(3),rotarateout(3),
     &             strainout(6),strainrateout(6),
     &             stressout(6),stressrateout(6),
     &             gravout(3),grmout
c
      logical*2,allocatable:: ksmallp(:),ksmalls(:),ksmallt(:)
c
      integer*4,allocatable:: lygrn(:),grnsel(:),ldegpsv(:),ldegsh(:)
      integer*4,allocatable:: nruku(:,:)
      integer*4,allocatable:: isg1(:),isg2(:),nsg(:)
      integer*4,allocatable:: lylwp(:),lylws(:),lylwt(:),
     &                        lyupp(:),lyups(:),lyupt(:)
c
      real*8,allocatable:: latr(:),lonr(:),tred(:),grndep(:),grnrr0(:)
      integer*4,allocatable:: istfsf(:)
      real*8,allocatable:: sfrsf(:),sftsf(:),sfpsf(:),
     &                     latssf(:),lonssf(:),depssf(:),
     &                     togssf(:),trsssf(:)
      integer*4,allocatable:: istfeq(:)
      real*8,allocatable:: mtteq(:),mppeq(:),mrreq(:),
     &                     mtpeq(:),mpreq(:),mrteq(:),
     &                     latseq(:),lonseq(:),depseq(:),
     &                     togseq(:),trsseq(:)
      logical*2,allocatable:: eqs(:)
      integer*4,allocatable:: istf(:)
      real*8,allocatable:: sfr(:),sft(:),sfp(:),
     &                     mtt(:),mpp(:),mrr(:),
     &                     mtp(:),mpr(:),mrt(:),
     &                     lats(:),lons(:),deps(:),
     &                     togs(:),trss(:)
      real*8,allocatable:: dis(:,:),plm(:,:)
      real*8,allocatable:: dp0(:),dp0up(:),dp0lw(:),
     &                     vp0(:),vp0up(:),vp0lw(:),
     &                     vs0(:),vs0up(:),vs0lw(:),
     &                     ro0(:),ro0up(:),ro0lw(:),
     &                     qp0(:),qp0up(:),qp0lw(:),
     &                     qs0(:),qs0up(:),qs0lw(:)
      real*8,allocatable:: rrup(:),rrlw(:),vpup(:),vplw(:),
     &                     vsup(:),vslw(:),roup(:),rolw(:),
     &                     qpup(:),qplw(:),qsup(:),qslw(:)
      real*8,allocatable:: xp(:),xs(:),xt(:)
      real*8,allocatable:: disk(:)
      logical,allocatable :: grn_gaussian(:)
c
      complex*16,allocatable:: ul0(:,:),vl0(:,:),wl0(:,:),
     &                         el0(:,:),fl0(:,:),gl0(:,:),
     &                         pl0(:,:),ql0(:,:)
      complex*16,allocatable:: urlm(:,:,:),utlm(:,:,:),uplm(:,:,:),
     &       errlm(:,:,:),ertlm(:,:,:),erplm(:,:,:),etrlm(:,:,:),
     &       ett0lm(:,:,:),ettalm(:,:,:),ettblm(:,:,:),etp0lm(:,:,:),
     &       etpalm(:,:,:),etpblm(:,:,:),eprlm(:,:,:),ept0lm(:,:,:),
     &       eptalm(:,:,:),eptblm(:,:,:),epp0lm(:,:,:),eppalm(:,:,:),
     &       eppblm(:,:,:),grlm(:,:,:),gtlm(:,:,:),gplm(:,:,:)
      complex*16,allocatable:: ue(:,:,:),un(:,:,:),uz(:,:,:),
     &                      roe(:,:,:),ron(:,:,:),roz(:,:,:),
     &                      uee(:,:,:),uen(:,:,:),uez(:,:,:),
     &                      unn(:,:,:),unz(:,:,:),uzz(:,:,:),
     &                      see(:,:,:),sen(:,:,:),sez(:,:,:),
     &                      snn(:,:,:),snz(:,:,:),szz(:,:,:),
     &                      ge(:,:,:),gn(:,:,:),gz(:,:,:),gm(:,:,:)
      complex*16,allocatable:: ssa(:,:),ss2a(:,:),csa(:,:),cs2a(:,:),
     &                  ssb(:,:),csb(:,:),ssd(:,:),csd(:,:),ssf(:,:)
      complex*16,allocatable:: crrup(:),crrlw(:),
     &           cro(:),croup(:),crolw(:),cla(:),claup(:),clalw(:),
     &           cmu(:),cmuup(:),cmulw(:),cvp(:),cvpup(:),cvplw(:),
     &           cvs(:),cvsup(:),cvslw(:),cgr(:),cgrup(:),cgrlw(:),
     &           cga(:),cgaup(:),cgalw(:)
      complex*16,allocatable:: cps(:,:),cpt(:,:),kp(:),ks(:),kt(:)
      complex*16,allocatable:: mat2x2up(:,:,:),mat2x2lw(:,:,:),
     &        mat2x2inv(:,:,:),mas3x3up(:,:,:),mas3x3lw(:,:,:),
     &        mas3x3inv(:,:,:),mas4x4up(:,:,:),mas4x4lw(:,:,:),
     &        mas4x4inv(:,:,:),mas6x6up(:,:,:),mas6x6lw(:,:,:),
     &        mas6x6inv(:,:,:)
      complex*16,allocatable:: zjup(:,:,:),zjlw(:,:,:),
     &       zhup(:,:,:),zhlw(:,:,:),wj(:,:,:),wh(:,:,:),
     &       zh12p(:,:,:),zh12sv(:,:,:),zh12sh(:,:,:)
      complex*16,allocatable:: zjupg(:),zjlwg(:),
     &           zhupg(:),zhlwg(:),wjg(:),whg(:)
      complex*16,allocatable:: cua(:,:),cypnorm(:,:)
      complex*16,allocatable:: wvf(:,:)
      complex*16,allocatable:: sf1(:),sf2(:),sf3(:),
     &                         expl(:),clvd(:),ss12(:),
     &                         ss11(:),ds31(:),ds23(:)
c
      character*512,allocatable:: specfile(:),uspecfile(:),vspecfile(:),
     &  wspecfile(:),especfile(:),fspecfile(:),gspecfile(:),
     &  pspecfile(:),qspecfile(:)
      character*10,allocatable:: rname(:)
c
      contains
c
c     A spectral window affects both the truncation diagnostic and
c     station synthesis. Never write the tapered arrays to the cache.
      pure subroutine qp_source_window(n,radius,a,gaussian,weights)
      implicit none
      integer,intent(in) :: n
      real*8,intent(in) :: radius,a
      logical,intent(in) :: gaussian
      real*8,intent(out) :: weights(0:n)
      real*8 x
      integer l
      weights(0)=1.d0
      if(n.lt.1)return
      if(a.le.0.d0)then
        weights(1:n)=1.d0
      else if(gaussian)then
c       Heat kernel on the source sphere. a is the local standard
c       deviation in each tangent-plane direction, in metres.
        x=-0.5d0*(a/radius)**2
        do l=1,n
          weights(l)=exp(x*dble(l)*dble(l+1))
        enddo
      else
c       Original compact cap with a quadratic taper in cos(distance).
        x=cos(a/radius)
        weights(1)=(3.d0+x)/4.d0
        do l=2,n
          weights(l)=(dble(2*l-1)*x*weights(l-1)
     &               +dble(4-l)*weights(l-2))/dble(l+3)
        enddo
      endif
      end subroutine qp_source_window
c
      pure real*8 function qplinmass(rb,r,rhob,rho)
c     Integrate 4*pi*s**2*rho(s) from the inner boundary rb to r.
c     Simpson's rule is exact for this cubic. Positive endpoint
c     weights avoid a density slope and a thin-shell subtraction.
      implicit none
      real*8,intent(in) :: rb,r,rhob,rho
      real*8 cross
      cross=(rb+r)**2
      qplinmass=(PI/3.d0)*(r-rb)*(rhob*(cross+2.d0*rb**2)
     &                          +rho *(cross+2.d0*r**2))
      end function qplinmass
c
c     A finite exponential representation of the inverse powers keeps
c     the add-back well conditioned at low degree. Use identical nodes
c     for the finite subtraction and for the analytic infinite sum.
      subroutine qp_plane_basis(n,basis,z,wt)
      implicit none
      integer,intent(in) :: n
      real*8,intent(out) :: basis(0:n,-3:2),z(nquad),wt(3,nquad)
      real*8,parameter :: x(4)=(/0.183434642495649805d0,
     &  0.525532409916328986d0,0.796666477413626740d0,
     &  0.960289856497536232d0/)
      real*8,parameter :: w(4)=(/0.362683783378361983d0,
     &  0.313706645877887287d0,0.222381034453374471d0,
     &  0.101228536290376259d0/)
      integer i,k,l,s,block
      real*8 left,right,h,t,g
      do l=0,n
        basis(l,0)=1.d0
        basis(l,1)=(l+0.5d0)/n
        basis(l,2)=basis(l,1)**2
      enddo
      basis(:,-3:-1)=0.d0
      left=0.d0
      i=0
      do block=1,nquad/8
        right=64.d0*2.d0**(block-nquad/8)
        h=0.5d0*(right-left)
        do s=-1,1,2
          do k=1,4
            i=i+1
            t=left+h*(1.d0+s*x(k))
            z(i)=exp(-t/n)
            wt(:,i)=h*w(k)*exp(-0.5d0*t/n)*(/1.d0,t,0.5d0*t*t/)
            g=1.d0
            do l=0,n
              basis(l,-1)=basis(l,-1)+wt(1,i)*g
              basis(l,-2)=basis(l,-2)+wt(2,i)*g
              basis(l,-3)=basis(l,-3)+wt(3,i)*g
              g=g*z(i)
            enddo
          enddo
        enddo
        left=right
      enddo
      end subroutine qp_plane_basis
c
      subroutine qp_plane_fit(n,a,j,ch,basis,c,ok)
c     Fit the smooth high-degree symbol after removing the angular
c     normalization. Reserve the top 15 percent for extrapolation tests.
      implicit none
      integer,intent(in) :: n,j,ch
      complex*16,intent(in) :: a(0:n)
      real*8,intent(in) :: basis(0:n,-3:2)
      complex*16,intent(out) :: c(-3:2)
      logical,intent(out) :: ok
      integer,parameter :: power(8)=(/1,0,0,2,1,1,0,1/)
      integer,parameter :: mlist(6)=(/0,0,0,1,1,2/)
      integer m,l,k,h,p,hi,it,lo,mid,stride,ntst,nfit
      real*8 r(-3:2,-3:2),qr(160,-3:2),b(160,-3:2)
      real*8 norm,err,best,scale,v,projection,row(-3:2)
      complex*16 data(160),hold(160),d(-3:2),resid(160)
      ok=.false.
      c=0.d0
      if(n.lt.48)return
      hi=power(ch)
      if(j.eq.1.or.j.eq.4)hi=hi-1
      m=mlist(j)
      lo=3*n/5
      mid=17*n/20
      stride=1+n/512
      nfit=0
      ntst=0
      do l=lo,n,stride
        v=1.d0
        if(m.ge.1)v=dble(l+1)
        if(m.ge.2)v=v*dble(l+2)
c       Fit exact powers, so quadrature roundoff cannot leak into
c       the leading terms, which are singular close to the axis.
        row(0:2)=basis(l,0:2)
        row(-1)=1.d0/row(1)
        row(-2)=row(-1)**2
        row(-3)=row(-1)**3
        if(l.le.mid)then
          nfit=nfit+1
          qr(nfit,:)=row
          data(nfit)=a(l)*v
        else
          ntst=ntst+1
          b(ntst,:)=row
          hold(ntst)=a(l)*v
        endif
      enddo
      scale=sum(abs(hold(:ntst))**2)
      if(scale.le.tiny(1.d0))return
      best=huge(1.d0)
      do p=hi,-3,-1
        r(:,p)=0.d0
        do it=1,2
          do k=hi,p+1,-1
            projection=dot_product(qr(:nfit,k),qr(:nfit,p))
            r(k,p)=r(k,p)+projection
            qr(:nfit,p)=qr(:nfit,p)-projection*qr(:nfit,k)
          enddo
        enddo
        norm=sqrt(sum(qr(:nfit,p)**2))
        if(norm.le.1.d-12)exit
        qr(:nfit,p)=qr(:nfit,p)/norm
        r(p,p)=norm
        resid(:ntst)=hold(:ntst)
        do k=p,hi
          d(k)=sum(qr(:nfit,k)*data(:nfit))
          do h=p,k-1
            d(k)=d(k)-r(k,h)*d(h)
          enddo
          d(k)=d(k)/r(k,k)
          resid(:ntst)=resid(:ntst)-b(:ntst,k)*d(k)
        enddo
        err=sum(abs(resid(:ntst))**2)/scale
        if(err.lt.0.25d0*best.and.err.le.1.d-5)then
          ok=.true.
          best=err
          c(p:hi)=d(p:hi)
          if(err.lt.1.d-20)exit
        endif
      enddo
      end subroutine qp_plane_fit
c
      subroutine qp_plane_subtract(n,a,m,basis,c)
      implicit none
      integer,intent(in) :: n,m
      complex*16,intent(inout) :: a(0:n)
      real*8,intent(in) :: basis(0:n,-3:2)
      complex*16,intent(in) :: c(-3:2)
      integer l,k
      real*8 beta
      complex*16 ref
      do l=m,n
        beta=1.d0
        if(m.ge.1)beta=beta/dble(l+1)
        if(m.ge.2)beta=beta/dble(l+2)
        ref=0.d0
        do k=-3,2
          ref=ref+basis(l,k)*c(k)
        enddo
        a(l)=a(l)-beta*ref
      enddo
      end subroutine qp_plane_subtract
      end module
