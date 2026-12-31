      program qseis
      implicit none
c
      include 'qsglobal.h'
c
c     work space
c
      integer*4 i,istp,nssel,runtime
      real*8 pi,srate
      logical*4 grnexist
      integer*4 time
      integer*4 id,j,first,idx(ndepmax),ich(19,6),nch,limit,ierr
      integer*4 base_sel(19,7),pos
      logical done(ndepmax)
      character*176 basefile(19,7)
      character*6 suffix
      complex*16,allocatable :: bank(:,:,:,:),grns(:,:,:,:)
c
c     read input file file
c
      print *,'######################################################'
      print *,'#                                                    #'
      print *,'#               Welcome to the program               #'
      print *,'#                                                    #'
      print *,'#                                                    #'
      print *,'#        QQQ     SSSS    EEEEE    III     SSSS       #'
      print *,'#       Q   Q   S        E         I     S           #'
      print *,'#       Q Q Q    SSS     EEEE      I      SSS        #'
      print *,'#       Q  QQ       S    E         I         S       #'
      print *,'#        QQQQ   SSSS     EEEEE    III    SSSS        #'
      print *,'#                                                    #'
      print *,'#                  (Version 2025)                    #'
      print *,'#                                                    #'
      print *,'#                                                    #'
      print *,'#                      by                            #'
      print *,'#                 Rongjiang Wang                     #'
      print *,'#              (wang@gfz-potsdam.de)                 #'
      print *,'#                                                    #'
      print *,'#           GeoForschungsZentrum Potsdam             #'
      print *,'#           Last modified by Zhou Jiangcheng         #'
      print *,'#              Beijing, Peking University            #'
      print *,'######################################################'
      print *,'                          '
      write(*,'(a,$)')' the input data file is '
      read(*,'(a)')inputfile
      runtime=time()
c
      pi=4.d0*datan(1.d0)
c
      open(10,file=inputfile,status='old')
      call qsgetinp(10,srate,nssel)
      close(10)
c
      grnexist=nssel.eq.ssel(7)
      basefile=outfile
      base_sel=fsel
      iexist=0
c
c     Only retain spectra for requested components and sources.
c     Include the basis for an optional moment tensor or force.
      ich=0
      nch=0
      do istp=1,6
        do i=1,19
          if(fsel(i,istp).eq.1.or.
     &       (istp.le.4.and.ssel(7).ne.3.and.fsel(i,7).eq.1).or.
     &       (istp.ge.5.and.ssel(7).eq.3.and.fsel(i,7).eq.1))then
            nch=nch+1
            ich(i,istp)=nch
          endif
        enddo
      enddo
      if(nch.eq.0)error stop 'No observable selected'
      allocate(grns(nf,19,nr,7))
c     Bound the packed spectral buffer to about 1 GiB per batch.
      limit=max(1,67108864/(nf*nr*nch))
      if(ipath.ne.0.or.ipartial.ne.0.or.n0rs.gt.0.or.
     &   isurf.eq.2.or.grnexist)limit=1
      done=.false.
      do first=1,nreq
        if(done(first))cycle
        ndepth=0
        n0=nbase(first)
        do j=first,nreq
          if(done(j).or.nbase(j).ne.n0)cycle
          if(abs(gridlen(j)-gridlen(first)).gt.
     &       1.d-12*gridlen(first))cycle
          ndepth=ndepth+1
          idx(ndepth)=j
          if(n0rs.eq.0)zrec(ndepth)=zlist(j)
          done(j)=.true.
          if(ndepth.ge.limit)exit
        enddo
        zr=zrec(1)
        zrrs=zlist(first)
        call qslayer(ierr)
        call qsfilters
        if(multir)write(*,'(a,i5,a,i5)')' Depth batch: ',ndepth,
     &                    ' receivers, layers: ',n0
        if(.not.grnexist)then
          allocate(bank(nf,nr,nch,ndepth))
          call qswvint(gridlen(first),bank,ich,nch,idx)
        endif
        do id=1,ndepth
          j=idx(id)
c         The time reduction in qsfftinv uses this receiver profile.
          r(1:nr)=ranges(1:nr,j)
          fsel=base_sel
          if(marine(j))fsel(1:3,:)=0
          if(multir)then
            write(suffix,'(a,i4.4)')'_z',j
            write(*,*)suffix,' receiver depth (km): ',depthkm(j)
            do istp=1,7
              do i=1,19
                pos=index(basefile(i,istp),'.',back=.true.)
                outfile(i,istp)=basefile(i,istp)(:pos-1)//suffix
     &                         //basefile(i,istp)(pos:)
                flen(i,istp)=len_trim(outfile(i,istp))
              enddo
            enddo
          endif
          grns=(0.d0,0.d0)
          if(.not.grnexist)then
            do istp=1,6
              do i=1,19
                if(ich(i,istp).gt.0)
     &            grns(:,i,:,istp)=bank(:,:,ich(i,istp),id)
              enddo
            enddo
          endif
          if(ssel(7).gt.0)call qsmultis(grnexist,grns)
          if(.not.grnexist)then
            do istp=1,7
              do i=1,19
                if(fsel(i,istp).eq.1)call qsfftinv(i,istp,grns)
              enddo
            enddo
          endif
        enddo
        if(allocated(bank))deallocate(bank)
      enddo
c
      runtime=time()-runtime
      write(*,'(a)')' #############################################'
      write(*,'(a)')' #                                           #'
      write(*,'(a)')' #      End of computations with qseis2025    #'
      write(*,'(a)')' #                                           #'
      write(*,'(a,i10,a)')' #       Run time: ',runtime,
     +                                           ' sec            #'
      write(*,'(a)')' #############################################'
1001  format(2i7,E12.4,a)
1002  format(i4,a,E12.4,a,$)
1003  format(E12.5,$)
1004  format(2E12.4,$)
1005  format(2E12.4)
 500  stop
      end
