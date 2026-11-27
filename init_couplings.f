      subroutine init_couplings
      implicit none
      include 'pwhg_par.h'
      include 'PhysPars.h'
      include "pwhg_flg.h"
      real * 8 powheginput
      external powheginput
c Avoid multiple calls to this subroutine. The parameter file is opened
c but never closed ...
      logical called
      data called/.false./
      save called
      if(called) then
         return
      else
         called=.true.
      endif

      ! there can be issues, especially when having Born cuts, when the
      ! first 100 times the amplitude is zero, then it will set the whole
      ! amplitude falsely to zero; the following flag prevents this
      flg_cachediscardzeroamps = .false.

      flg_doublefsr=.true.
      if(powheginput("#doublefsr").eq.0) flg_doublefsr=.false.

      if(powheginput("#verytinypars").eq.1) then
         par_isrtinycsi = 1d-12
         par_isrtinyy = 1d-12
         par_fsrtinycsi = 1d-12
         par_fsrtinyy = 1d-12
      endif

c     tinypars x (x > 0): technical cuts of the radiation phase space,
c     csi and 1-|y| of the emitted parton above x (POWHEG default 1d-6,
c     1d-5 for the final-state csi).  With fulltheory 1 use 1d-3: the
c     subtracted real needs R to a relative accuracy much better than
c     sqrt(csi (1-|y|)), which the one-loop 2->4 amplitudes do not have
c     in the soft-collinear corner (one call there made 29% of the
c     result of a seed, 2026-11-26)
      if(powheginput("#tinypars").gt.0) then
         par_isrtinycsi = powheginput("#tinypars")
         par_isrtinyy = powheginput("#tinypars")
         par_fsrtinycsi = powheginput("#tinypars")
         par_fsrtinyy = powheginput("#tinypars")
         write(*,*) ' technical cuts of the radiation phase space:',
     $        par_isrtinycsi
      endif

      call param_readin()
      call tophys()

*********************************************************
* Print out of all the relevant couplings
* so that they are in a log file
*********************************************************
      write(*,*) '**************************************************'
      write(*,*) '* init_couplings.f writeout   (bbH, yt^2, 4FS)'
      write(*,*) '**************************************************'
      write(*,*) 'alpha=', alpha
      write(*,*) 'gfermi=', gfermi
      write(*,*) 'alfas=', alfas
      write(*,*) 'zmass=', zmass
      write(*,*) 'tmass=', tmass
      write(*,*) 'tmass_phsp=', ph_tmass_phsp
      write(*,*) 'lmass=', lmass
      write(*,*) 'cmass=', cmass
      write(*,*) 'bmass=', bmass
      write(*,*) 'wmass=', wmass
      write(*,*) 'zwidth=', zwidth
      write(*,*) 'wwidth=', wwidth
      write(*,*) 'twidth=', twidth
      write(*,*) 'bwidth=', bwidth
      write(*,*) 'hmass=', hmass
      write(*,*) 'hwidth=', hwidth
      write(*,*) 'Vud=', Vud
      write(*,*) 'Vus=', Vus
      write(*,*) 'Vub=', Vub
      write(*,*) 'Vcd=', Vcd
      write(*,*) 'Vcs=', Vcs
      write(*,*) 'Vcb=', Vcb
      write(*,*) 'Vtd=', Vtd
      write(*,*) 'Vts=', Vts
      write(*,*) 'Vtb=', Vtb
      write(*,*) '--------------------------------------------------'
      write(*,*) 'This is the yt^2 (gluon-fusion) component of bbH.'
      write(*,*) 'The Higgs couples via the heavy-top effective'
      write(*,*) 'Hgg vertex; there is NO bottom Yukawa coupling and'
      write(*,*) 'hence no running Yukawa mass.'
      write(*,*) '**************************************************'
      end

      subroutine param_readin
        implicit none
        include 'PhysPars.h'
        include 'pwhg_st.h'
        include 'pwhg_flg.h'

        double precision, parameter :: Pi = 3.14159265358979323846d0
        integer             :: ewscheme
        real * 8, external  :: powheginput
        complex * 16         :: cwmass2, czmass2

        zmass=powheginput('#zmass')
        if(zmass<0d0) zmass = 91.1876d0
        tmass=powheginput('#tmass')
        if(tmass<0d0) tmass=173.2d0
        ph_tmass_phsp=powheginput('#tmass_phsp')
        if(ph_tmass_phsp<0d0) ph_tmass_phsp=tmass
        wmass=powheginput('#wmass')
        if(wmass<0d0) wmass = 80.385d0
c       4-flavour scheme: the bottom quark IS massive. Note that the
c       default differs from the yb^2 generator bbH4FS, where bmass
c       defaults to zero.
        bmass=powheginput('#bmass')
        if(bmass<0d0) bmass = 4.92d0
        hmass=powheginput('#hmass')
        if(hmass<0d0) hmass = 125d0

        zwidth=powheginput('#zwidth')
        if(zwidth<0d0) zwidth=2.4952d0
        wwidth=powheginput('#wwidth')
        if(wwidth<0d0) wwidth=2.0854d0
        twidth = powheginput('#twidth')
        if(twidth<0d0) twidth=1.442620d0
        hwidth=powheginput('#hwidth')
        if(hwidth<0d0) hwidth=0.407d-2

c       The b quark is stable here.
        bwidth = 0d0

        ewscheme=powheginput('#ewscheme')
        if(ewscheme<1.or.ewscheme>2) ewscheme = 2

        if (ewscheme.eq.1) then  ! MW, MZ, Gmu scheme
          gfermi=powheginput('#gfermi')
          if(gfermi<0d0) gfermi = 1.16639d-5
          if (powheginput("#complexGFermi").eq.0) then
            alpha=sqrt(2d0)/pi*gfermi*abs(wmass**2*(1d0-(wmass/zmass)**2))
          else
            cwmass2=DCMPLX(wmass**2,-wwidth*wmass)
            czmass2=DCMPLX(zmass**2,-zwidth*zmass)
            alpha=sqrt(2d0)/pi*gfermi*abs(cwmass2*(1d0-cwmass2/czmass2))
          endif
        else  ! MW, MZ, alpha scheme
          alpha=powheginput('#alpha')
          if(alpha<0d0) alpha = 1/132.50698d0
          if (powheginput("#complexGFermi").eq.0) then
            gfermi=alpha/sqrt(2d0)*pi/(1d0-(wmass/zmass)**2)/wmass**2
          else
            cwmass2=DCMPLX(wmass**2,-wwidth*wmass)
            czmass2=DCMPLX(zmass**2,-zwidth*zmass)
            gfermi=alpha/sqrt(2d0)*pi/abs((1d0-cwmass2/czmass2)*cwmass2)
          endif
        end if

        alfas = 0.119d0
c       Light quarks and leptons are massless: with a massive b this
c       gives st_nlight = 4, i.e. the 4-flavour scheme.
        lmass = 0d0
        cmass = 0d0
        cwidth = 0d0
        taumass = 0d0
        tauwidth = 0d0
        mumass = 0d0
        muwidth = 0d0

c     POWHEG CKM matrix
c
c        d     s     b
c    u
c    c
c    t
        Vud=1d0
        Vus=1d-10
        Vub=1d-10
        Vcd=1d-10
        Vcs=1d0
        Vcb=1d-10
        Vtd=1d-10
        Vts=1d-10
        Vtb=1d0

      end subroutine param_readin


      subroutine tophys
        implicit none
        include 'PhysPars.h'
        include 'pwhg_math.h'
        include 'pwhg_physpar.h'
        real * 8 e_em,g_weak
        real * 8 powheginput
        external powheginput
        integer j
        logical massive_leptons

        ph_alphaem=alpha
        ph_gfermi=gfermi

        ph_Zmass = zmass
        ph_Wmass = wmass
        ph_Hmass = hmass
        ph_tmass = tmass
        ph_bmass = bmass
        ph_cmass = cmass
        ph_taumass = taumass
        ph_mumass = mumass

        ph_Zwidth = zwidth
        ph_Wwidth = wwidth
        ph_Hwidth = hwidth
        ph_twidth = twidth
        ph_bwidth = bwidth
        ph_cwidth = cwidth
        ph_tauwidth = tauwidth
        ph_muwidth = muwidth

        ph_CKM(1,1)=Vud
        ph_CKM(1,2)=Vus
        ph_CKM(1,3)=Vub
        ph_CKM(2,1)=Vcd
        ph_CKM(2,2)=Vcs
        ph_CKM(2,3)=Vcb
        ph_CKM(3,1)=Vtd
        ph_CKM(3,2)=Vts
        ph_CKM(3,3)=Vtb

c set up masses and widths for resonance damping factors
        physpar_pdgmasses(25) = ph_Hmass
        physpar_pdgmasses(24) = ph_Wmass
        physpar_pdgmasses(23) = ph_Zmass
        physpar_pdgmasses(5) = ph_bmass
        physpar_pdgmasses(6) = ph_tmass
        physpar_pdgmasses(22) = 0
        physpar_pdgwidths(25) = ph_Hwidth
        physpar_pdgwidths(24) = ph_Wwidth
        physpar_pdgwidths(23) = ph_Zwidth
        physpar_pdgwidths(6) = ph_twidth
        physpar_pdgwidths(22) = 0

        do j=1,physpar_npdg
           physpar_pdgmasses(-j) = physpar_pdgmasses(j)
           physpar_pdgwidths(-j) = physpar_pdgwidths(j)
        enddo

        physpar_phspmasses = physpar_pdgmasses
        physpar_phspwidths = physpar_pdgwidths

        physpar_phspmasses(6) = ph_tmass_phsp
        physpar_phspmasses(-6) = ph_tmass_phsp

!   Provide charm and bottom (and lepton) masses for momenta reshuffling in event generation
!   NOTE: it overrides masses (in particular bmass) only for the event generation
        physpar_mq(4)= 1.40d0
        if(powheginput('#c_mass').gt.0) physpar_mq(4)=powheginput('#c_mass')
        physpar_mq(5)= 4.92d0
        if(powheginput('#b_mass').gt.0) physpar_mq(5)=powheginput('#b_mass')

        massive_leptons=.false.
        if(powheginput('#massive_leptons').eq.1) massive_leptons=.true.
        if(massive_leptons)then
           physpar_ml(1)=0.511d-3
           if(powheginput('#e_mass').gt.0) physpar_ml(1)=powheginput('#e_mass')
           physpar_ml(2)=0.1057d0
           if(powheginput('#mu_mass').gt.0) physpar_ml(2)=powheginput('#mu_mass')
           physpar_ml(3)=1.777d0
           if(powheginput('#tau_mass').gt.0) physpar_ml(3)=powheginput('#tau_mass')
        endif

      end subroutine tophys
