      subroutine qpselectdepth(iz)
      use qpalloc
      implicit none
      integer iz,ig
      character*512 dir
      lyr=rec_layer(iz)
      dpr=rec_depth(iz)
      freeairgrd=-dreal(cgrup(lyr))*2.d0/rrup(lyr)
      if(lyr.gt.1)freeairgrd=freeairgrd+4.d0*PI*BIGG*rolw(lyr-1)
      outprefix=rec_out(iz)
      call qpfilenames(outprefix)
      dir=rec_spec(iz)
      do ig=1,ngrn
        uspecfile(ig)=trim(dir)//'U_'//specfile(ig)
        vspecfile(ig)=trim(dir)//'V_'//specfile(ig)
        wspecfile(ig)=trim(dir)//'W_'//specfile(ig)
        especfile(ig)=trim(dir)//'E_'//specfile(ig)
        fspecfile(ig)=trim(dir)//'F_'//specfile(ig)
        gspecfile(ig)=trim(dir)//'G_'//specfile(ig)
        pspecfile(ig)=trim(dir)//'P_'//specfile(ig)
        qspecfile(ig)=trim(dir)//'Q_'//specfile(ig)
      enddo
      end
