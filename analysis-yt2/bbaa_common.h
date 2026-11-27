c -*- Fortran -*-
c     parameters of the bbaa analyses, set in bbaa_setpar (bbaa_common.f)
      real * 8 rjet,ptjmin,etajmax,mbbmin,mbbmax,etagmax,ptg1frac,
     1     ptg2frac,mggmin,mggmax,mhnom,brfac
      integer ndir
      logical dirini
      common/cbbaa_par/rjet,ptjmin,etajmax,mbbmin,mbbmax,etagmax,
     1     ptg1frac,ptg2frac,mggmin,mggmax,mhnom,brfac,ndir,dirini
      save /cbbaa_par/
c     internal H -> gam gam: default and maximal number of directions
      integer ndirdef,maxdir
      parameter (ndirdef=2000,maxdir=100000)
c     histogram tags of the two b-jet definitions
      character * 3 tag(2)
      parameter (tag=(/'EXP','IFN'/))
