c=======================================================================
c     pwhg_analysis-bbaa-fo.f            (make ANALYSIS=bbaa-fo)
c
c     b b~ H as a background to HH -> b b~ gam gam, FIXED ORDER:
c     to be filled during POWHEG stage 2 (testplots 1 -> pwg-*NLO.top),
c     or on Les Houches events with a stable Higgs (lhef_analysis).
c
c     The Higgs is stable in the record, so it is decayed here:
c     isotropic H -> gam gam, averaged over a fixed set of directions
c     (bbaa_isodecay_acc in bbaa_common.f; no random numbers are drawn).
c
c     Jets: anti-kt R=0.4 on the final-state partons (b, b~ and the extra
c     parton).  Selection, histogram names and binning are those of the
c     event-level analysis pwhg_analysis-bbaa.f: both call the same
c     routines of bbaa_common.f (see the header of that file).
c
c     powheg.input:  bbaa_ndir  number of decay directions (default 2000)
c                    bbaa_br    overall factor, e.g. BR(H->gam gam)
c                               (default 1: no branching ratio)
c=======================================================================
      subroutine init_hist
      implicit none
      call bbaa_book
      end


      subroutine analysis(dsig0)
      implicit none
      real * 8 dsig0
      integer maxw,maxtrk
      parameter (maxw=500,maxtrk=4000)
      real * 8, save :: dsig(maxw),ptrk(4,maxtrk)
      integer, save :: idtrk(maxtrk)
      real * 8 pH(4),wgam
      integer nw,ntrk,nh

      call bbaa_weights(dsig0,dsig,maxw,nw)
      if(all(dsig(1:nw).eq.0d0)) return
c     NaN or infinite weight
      if(.not.(sum(abs(dsig(1:nw))).lt.huge(1d0))) then
         write(*,*) ' bbaa analysis: weight not finite, call skipped'
         return
      endif

      call bbaa_find_higgs(pH,nh)
      if(nh.ne.1) then
         write(*,*) ' bbaa-fo analysis: ',nh,' stable Higgs bosons in'
         write(*,*) ' the record, 1 expected. For events with a decayed'
         write(*,*) ' Higgs use ANALYSIS=bbaa. Exiting ...'
         call exit(-1)
      endif
      call bbaa_isodecay_acc(pH,wgam)

      call bbaa_get_tracks(maxtrk,ntrk,ptrk,idtrk)
      call bbaa_fill(dsig,nw,ntrk,ptrk,idtrk,pH,wgam)
      end
