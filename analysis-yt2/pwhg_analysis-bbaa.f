c=======================================================================
c     pwhg_analysis-bbaa.f               (make ANALYSIS=bbaa)
c
c     b b~ H as a background to HH -> b b~ gam gam, EVENT LEVEL:
c     showered events with H -> gam gam done by the shower
c     (main-PYTHIA8-lhef-gamgam).  Short version of
c     analysis-yb2/pwhg_analysis-flavantikt-bbgamgam.f, restricted to the
c     HH-background selection; same m* and pt_H binning.
c
c     Photons: the two hardest final-state photons that descend from
c     the Higgs.  If instead the record holds a stable Higgs (Les Houches
c     level, or a shower without the decay) it is decayed here with the
c     same isotropic average as in the fixed-order analysis
c     pwhg_analysis-bbaa-fo.f, so that the two can be compared directly.
c
c     Jets: anti-kt R=0.4 on all final-state partons/hadrons (no leptons,
c     no photons).  Selection, histogram names and binning are in
c     bbaa_common.f, shared with the fixed-order analysis.
c
c     Unlike the yb^2 analysis, NO branching ratio is applied (that one
c     multiplies every weight by 0.00227 when run with PYTHIA8); set
c     bbaa_br 0.00227  in powheg.input to get it back.
c=======================================================================
      subroutine init_hist
      implicit none
      call bbaa_book
      end


      subroutine analysis(dsig0)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_rad.h'
      real * 8 dsig0
      integer maxw,maxtrk
      parameter (maxw=500,maxtrk=4000)
      real * 8, save :: dsig(maxw),ptrk(4,maxtrk)
      integer, save :: idtrk(maxtrk)
      real * 8 pH(4),pg1(4),pg2(4),wgam,corrfactor
      integer nw,ntrk,nh,ngam
      character * 6 whcprg
      common/cwhcprg/whcprg
      logical, save :: ini = .true., warn = .true.
      logical bbaa_photon_pass
      external bbaa_photon_pass
      real * 8 powheginput
      external powheginput

      call bbaa_weights(dsig0,dsig,maxw,nw)
      if(all(dsig(1:nw).eq.0d0)) return
      if(.not.(sum(abs(dsig(1:nw))).lt.huge(1d0))) then
         write(*,*) ' bbaa analysis: weight not finite, event skipped'
         return
      endif

c     correction for upper-bound violations (as in the yb^2 analyses)
      if(whcprg.ne.'NLO   ') then
         if(powheginput("#btildeviol").eq.1) then
            corrfactor = 1d0
            if(rad_type.eq.1) then
               corrfactor = powheginput('corr_btilde')
            elseif(rad_type.eq.2) then
               corrfactor = powheginput('corr_remnant')
            endif
            dsig(1:nw) = dsig(1:nw)*corrfactor
         endif
      endif

      call bbaa_find_photons(pg1,pg2,ngam)
      if(ngam.ge.2) then
         if(ngam.gt.2.and.warn) then
            write(*,*) ' bbaa analysis: ',ngam,' photons from the Higgs,'
            write(*,*) ' the two hardest are used (warning printed once)'
            warn = .false.
         endif
         pH = pg1 + pg2
         wgam = 0d0
         if(bbaa_photon_pass(pg1,pg2)) wgam = 1d0
      else
         call bbaa_find_higgs(pH,nh)
         if(nh.ne.1) then
            write(*,*) ' bbaa analysis: ',ngam,' photons from the Higgs'
            write(*,*) ' and ',nh,' stable Higgs bosons. Exiting ...'
            call exit(-1)
         endif
         if(ini) then
            write(*,*) ' bbaa analysis: stable Higgs in the record,'
            write(*,*) ' internal isotropic H -> gam gam is used'
            ini = .false.
         endif
         call bbaa_isodecay_acc(pH,wgam)
      endif

      call bbaa_get_tracks(maxtrk,ntrk,ptrk,idtrk)
      call bbaa_fill(dsig,nw,ntrk,ptrk,idtrk,pH,wgam)
      end
