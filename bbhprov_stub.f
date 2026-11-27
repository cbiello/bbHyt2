c     Stand-ins for the provider library of the full-theory matrix
c     elements (libbbhprovider.a, see BBHPROVIDER in the Makefile),
c     compiled only when that library is not found: the generator
c     builds, and stops if  fulltheory 1  is used.
      subroutine bbhprov_init(mt,mb,mh,vev)
      implicit none
      real * 8 mt,mb,mh,vev
      write(*,*) '*****************************************'
      write(*,*) ' fulltheory 1 needs the provider library'
      write(*,*) ' libbbhprovider.a (BBHPROVIDER in the'
      write(*,*) ' Makefile). It was not found when pwhg_main'
      write(*,*) ' was built. Exiting ...'
      write(*,*) '*****************************************'
      call exit(-1)
      end

      subroutine bbhprov_born(theory,p,flav,alphas,born)
      implicit none
      integer theory,flav(*)
      real * 8 p(0:3,*),alphas,born
      born = 0d0
      call exit(-1)
      end

      subroutine bbhprov_point(sqrts,m34,ct5,phi5,ct3,phi3,p)
      implicit none
      real * 8 sqrts,m34,ct5,phi5,ct3,phi3,p(0:3,*)
      call exit(-1)
      end

      subroutine bbhprov_virtual(p,flav,alphas,mur,virt,err)
      implicit none
      integer flav(*)
      real * 8 p(0:3,*),alphas,mur,virt,err
      virt = 0d0
      err = 0d0
      call exit(-1)
      end

      subroutine bbhprov_rand01(p,flav,mur,xi)
      implicit none
      integer flav(*)
      real * 8 p(0:3,*),mur,xi
      xi = 1d0
      call exit(-1)
      end

      subroutine bbhprov_borncorr(theory,p,flav,alphas,born,bornjk,
     $     bmunu)
      implicit none
      integer theory,flav(*)
      real * 8 p(0:3,*),alphas,born,bornjk(*),bmunu(*)
      born = 0d0
      call exit(-1)
      end

      subroutine bbhprov_real(theory,p,flav,alphas,amp2)
      implicit none
      integer theory,flav(*)
      real * 8 p(0:3,*),alphas,amp2
      amp2 = 0d0
      call exit(-1)
      end
