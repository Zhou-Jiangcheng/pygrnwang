      program qssp
      use qpalloc
      implicit none
c
c     work space
c
      integer*4 ig,ierr,runtime,iz
      integer*4 time
      character*512 inputfile
c
c     read input file file
c
      print *,'######################################################'
      print *,'#                                                    #'
      print *,'#               Welcome to the program               #'
      print *,'#                                                    #'
      print *,'#    QQQQ         SSSSS        SSSSS       PPPPP     #'
      print *,'#   Q    Q       S            S            P    P    #'
      print *,'#   Q    Q        SSSS         SSSS        PPPPP     #'
      print *,'#   Q   QQ            S            S       P         #'
      print *,'#    QQQQQ       SSSSS        SSSSS        P         #'
      print *,'#                                                    #'
      print *,'#          Complete synthetic seismograms            #'
      print *,'#      (displacement/strain/stress/rotation)         #' 
      print *,'#                     based on                       #'
      print *,'#          a spherically symmetric earth model       #'
      print *,'#                                                    #'
      print *,'#                  (Version 2027)                    #'
      print *,'#                                                    #'
      print *,'#                      by                            #'
      print *,'#                 Rongjiang Wang                     #'
      print *,'#              (wang@gfz-potsdam.de)                 #'
      print *,'#                                                    #'
      print *,'#              Helmholtz Centre Potsdam              #'
      print *,'#    GFZ German Research Centre for Geosciences      #'
      print *,'#              Based on QSSP, June 2024              #'
      print *,'#                                                    #'
      print *,'######################################################'
      print *,'                                                      '
      write(*,'(a,$)')' the input data file is '
      read(*,'(a)')inputfile
      runtime=time()
c
      open(10,file=inputfile,status='old')
      call qpgetinp(10)
      close(10)
c
      call qpsublayer(ierr)
c
      igfirst=0
      do ig=ngrn,1,-1
        if(grnsel(ig).eq.1)igfirst=ig
      enddo
      iglast=ngrn+1
      do ig=1,ngrn
        if(grnsel(ig).eq.1)iglast=ig
      enddo
c
      do ig=1,ngrn
        if(grnsel(ig).eq.1)then
          lys=lygrn(ig)
          call qpgrnspec(ig)
        endif
      enddo
      if(nr.gt.0.and.any(icmp.eq.1))then
        do iz=1,ndepth
          call qpselectdepth(iz)
          write(*,*)'Receiver depth (km): ',(dpr-depatmos)/KM2M
          call qpwvint(ierr)
          call qpfftinv(ierr)
        enddo
      endif
c
      runtime=time()-runtime
      write(*,'(a)')' #############################################'
      write(*,'(a)')' #                                           #'
      write(*,'(a)')' #      End of computations with qssp2027    #'
      write(*,'(a)')' #                                           #'
      write(*,'(a,i10,a)')' #       Run time: ',runtime,
     +                                           ' sec            #'
      write(*,'(a)')' #############################################'
      stop
      end
