c     Full-theory (exact top-mass dependence) matrix elements for the
c     yt^2 contribution to b bbar H, key  fulltheory 1  in powheg.input.
c
c     The amplitudes come from the C++ engine integrand_bbH of the
c     project bbH_yt2_mt through its provider library libbbhprovider.a
c     (see BBHPROVIDER in the Makefile). Without that library the
c     generator still builds (bbhprov_stub.f) and stops if the key is
c     used.
c
c     fulltheory_born: the loop-induced Born, |one-loop amplitude|^2
c     with the top-quark loop and the top Yukawa coupling, exact in
c     the top mass (tensor integrals from COLLIER), in place of the
c     HEFT tree-level Born of Recola. Same conventions as setborn:
c     summed over final-state and averaged over initial-state spins
c     and colours, no flux factor.
c
c     Inputs taken from POWHEG: tmass, bmass, hmass, the strong
c     coupling st_alpha at the renormalisation scale, and the vacuum
c     expectation value v = (sqrt(2) ph_gfermi)^(-1/2). This is the v
c     of the HEFT model file of Recola in this generator (checked:
c     with it the HEFT Born of the engine and of Recola agree to all
c     digits, see fulltheorycheck), so that the two theories use the
c     same v. Note that ph_gfermi is the value consistent with alpha
c     and the complex W and Z masses of init_couplings.f, not
c     necessarily the input gfermi.
c
c     fulltheorycheck N : for the first N calls the HEFT Born of the
c     engine and the HEFT Born of Recola are evaluated at the same
c     point and printed next to the full-theory Born. The first ratio
c     must be 1: it checks momenta, flavours, parameters and
c     normalisation of the interface.
      subroutine fulltheory_born(p,bflav,born)
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'PhysPars.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: bflav(nlegs)
      real * 8, intent(out) :: born
      real * 8 powheginput
      external powheginput
      logical, save :: ini = .true.
      integer, save :: ncheck = 0
      real * 8 vev,bheft,brcl

      if(ini) then
         ini = .false.
         vev = 1d0/sqrt(sqrt(2d0)*ph_gfermi)
         write(*,*) '*****************************************'
         write(*,*) ' fulltheory 1: the Born is the one-loop'
         write(*,*) ' amplitude squared with the exact top-mass'
         write(*,*) ' dependence (engine integrand_bbH), not the'
         write(*,*) ' HEFT Born of Recola.'
         write(*,*) '*****************************************'
         call bbhprov_init(ph_tmass,ph_bmass,ph_Hmass,vev)
         ncheck = int(powheginput("#fulltheorycheck"))
         if(ncheck.lt.0) ncheck = 0
      endif

      call bbhprov_born(1,p,bflav,st_alpha,born)

      if(ncheck.gt.0) then
         ncheck = ncheck - 1
         call bbhprov_born(0,p,bflav,st_alpha,bheft)
         call recola_born(p,bflav,brcl)
         write(*,'(a,2i4,3es18.10,a,f14.10,a,f12.8)')
     $        ' fulltheory check: ',bflav(1),bflav(2),born,bheft,brcl,
     $        '  HEFT engine/Recola =',bheft/brcl,
     $        '  full/HEFT =',born/brcl
      endif

      end subroutine fulltheory_born


c     fulltheory_virtual: the two-loop virtual of the full theory in
c     the convention of setvirtual (finite part of 2 Re <A_LO|A_2loop>
c     divided by alphas/(2 pi), normalisation (4 pi)^eps/Gamma(1-eps),
c     mu_IR = mu_UV = muR; alpha_s in the four-flavour scheme with the
c     bottom and the top quark decoupled, as Recola's Nf4 scheme used
c     by this generator; m_b, m_t and y_t on shell).
c
c     Unlike all other matrix elements of the generator this one is a
c     Monte Carlo integral over the loop momenta: the provider runs
c     the integration programs of the engine for every new
c     phase-space point (work directories in BBH_VIRT_WORKDIR, default
c     ./bbhvirt; statistics BBH_VIRT_LEVEL; threads BBH_VIRT_THREADS,
c     see src/provider.cpp and pipeline/virt_point.py of
c     integrand_bbH). The value has a statistical error, which the
c     phase-space integration averages over. A point costs CPU hours:
c     use very small ncall2, itmx2 1, and the grids of a Born run
c     (use-old-grid 1).
      subroutine fulltheory_virtual(p,bflav,virt)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'PhysPars.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: bflav(nlegs)
      real * 8, intent(out) :: virt
      logical, save :: ini = .true.
      real * 8 vev,err

      if(ini) then
         ini = .false.
         vev = 1d0/sqrt(sqrt(2d0)*ph_gfermi)
         call bbhprov_init(ph_tmass,ph_bmass,ph_Hmass,vev)
      endif
      call bbhprov_virtual(p,bflav,st_alpha,sqrt(st_muren2),virt,err)
      write(*,'(a,2i4,a,es16.8,a,es10.2,a,f10.4,a,f8.5)')
     $     ' fulltheory_virtual: ',bflav(1),bflav(2),'  V =',virt,
     $     ' +-',err,'  muR =',sqrt(st_muren2),'  alphas =',st_alpha

      end subroutine fulltheory_virtual

c     fulltheory_virtual_cv (key fulltheorycv 1): the same quantity for
c     a PHASE-SPACE INTEGRATION (stage 2 with bornonly 1, virtinBorn 1,
c     fulltheory 1). A two-loop point costs CPU hours, and an
c     integration needs 10^4-10^5 points. The integrand is therefore
c     the unbiased estimator
c        V_est = V_cv + xi/p * (V_full - V_cv),
c     V_cv = V_HEFT(Recola) * B_full/B_HEFT  (control variate, ms),
c     xi = 1 with probability p, else 0. V_full is computed only where
c     xi = 1. Any p > 0 that depends only on the point leaves the
c     integral unchanged; the variance is smallest for p proportional
c     to the weight of the point in the integration,
c        p = min(1, ntarget * c / (ncalls * sigref)),
c     c = B_full/(2s) * pdf1 * pdf2 * jacobian * (weight of the
c     integrator, from our copy of btilde.f) = contribution of this
c     call to the Born cross section times ncalls. The integration then
c     computes about ntarget two-loop points per seed, distributed
c     like the Born cross section. xi is a hash of the point
c     (bbhprov_rand01): a restarted job takes the same decisions and
c     finds the points already computed in the work directory of the
c     provider.
c       ftcv_ntarget  expected two-loop points per seed (default 4)
c       ftcv_sigref   Born cross section in pb used in p (default 0.3)
c       ftcv_test 1   test of the machinery without the two-loop
c                     amplitude: V_full is replaced by 1.25 * V_cv,
c                     the result must be 1.25 times the integral of
c                     V_cv (run once with ftcv_test 2: V_cv alone)
c       ftcv_qqboost, ftcv_ggscale  factors on the selection
c                     probability of the q qbar and of the g g calls
c       ftcv_debug 1  one line per call on unit 78 (kinematics, V_HEFT,
c                     B_HEFT, B_full, c, muR, stage)
c     Efficient use: three passes driven by pipeline/cv_run.py of the
c     engine. (A) all seeds on one core each with BBH_VIRT_MODE=collect:
c     the selected points are only written to a request list; (B) one
c     job per point, all in parallel; (C) the seeds again with
c     BBH_VIRT_MODE=read, which is the run that counts. The seeds never
c     hold idle cores and the points do not wait for each other.
c     Two-loop points are computed only in the integration stage
c     (mintw_current_stage = 1, set by mintwrapper): the grid
c     iterations of stage 1 see the control variate alone. Run stage 1
c     and stage 2 in the same job (use-old-grid 0), with numevts 0.
c     DO NOT start from a stored pwgxgrid-btl.dat with use-old-grid 1:
c     loadxgridsn (mintwrapper.f) regrids once more a grid that the
c     single-run stage 1 has already regridded, and the importance
c     sampling is spoiled (errors five times larger).
      subroutine fulltheory_virtual_cv(p,bflav,virt)
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'pwhg_kn.h'
      include 'pwhg_pdf.h'
      include 'PhysPars.h'
      include 'pwhg_mintw.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: bflav(nlegs)
      real * 8, intent(out) :: virt
      real * 8 powheginput
      external powheginput
      logical, save :: ini = .true.
      integer, save :: itest = 0, nsel = 0, ncall = 0, idebug = 0
      real * 8, save :: xntarget = 4d0, sigref = 0.3d0, xncalls = 1d0
      real * 8, save :: qqboost = 1d0, ggscale = 1d0
      real * 8 suppf
      real * 8 pdf1(-pdf_nparton:pdf_nparton),
     1     pdf2(-pdf_nparton:pdf_nparton)
      real * 8 vev,vheft,bheft,bfull,vcv,vfull,err,c,prob,xi,mur
      real * 8 ft_www
      common/cft_www/ft_www

      if(ini) then
         ini = .false.
         vev = 1d0/sqrt(sqrt(2d0)*ph_gfermi)
         call bbhprov_init(ph_tmass,ph_bmass,ph_Hmass,vev)
         if(powheginput("#ftcv_ntarget").gt.0d0)
     $        xntarget = powheginput("#ftcv_ntarget")
         if(powheginput("#ftcv_sigref").gt.0d0)
     $        sigref = powheginput("#ftcv_sigref")
         itest = int(powheginput("#ftcv_test"))
         if(itest.lt.0) itest = 0
         idebug = int(powheginput("#ftcv_debug"))
         if(powheginput("#ftcv_qqboost").gt.0d0)
     $        qqboost = powheginput("#ftcv_qqboost")
         if(powheginput("#ftcv_ggscale").ge.0d0)
     $        ggscale = powheginput("#ftcv_ggscale")
         write(*,*) ' fulltheorycv: selection factors q qbar, g g:',
     $        qqboost,ggscale
         xncalls = powheginput("ncall2")*powheginput("itmx2")
         write(*,*) '*****************************************'
         write(*,*) ' fulltheorycv 1: two-loop virtual of the full'
         write(*,*) ' theory with the HEFT virtual as control'
         write(*,*) ' variate; two-loop points per seed (expected):'
         write(*,*) xntarget,' of ',xncalls,' calls; sigref =',sigref
         if(itest.ne.0) write(*,*) ' TEST MODE ftcv_test =',itest
         write(*,*) '*****************************************'
      endif
      ncall = ncall + 1
      mur = sqrt(st_muren2)
c     control variate
      call setvirtual_heft(p,bflav,vheft)
      call recola_born(p,bflav,bheft)
      call bbhprov_born(1,p,bflav,st_alpha,bfull)
      vcv = vheft*bfull/bheft
      virt = vcv
c     selection probability: contribution of this call to the Born
c     cross section (the q qbar channels: four flavours share the call)
      call pdfcall(1,kn_xb1,pdf1)
      call pdfcall(2,kn_xb2,pdf2)
      c = bfull/(2*kn_sborn)*pdf1(bflav(1))*pdf2(bflav(2))
     $     *kn_jacborn*abs(ft_www)
      if(bflav(1).ne.0) c = 4*c
c     ftcv_debug 1: one line per call on unit 78 (fort.78)
      if(idebug.eq.1) write(78,'(i9,2i3,9es14.6,i3)') ncall,bflav(1),
     $     bflav(2),sqrt(kn_sborn),
     $     sqrt((p(0,4)+p(0,5))**2-(p(1,4)+p(1,5))**2
     $     -(p(2,4)+p(2,5))**2-(p(3,4)+p(3,5))**2),
     $     sqrt(p(1,3)**2+p(2,3)**2),p(3,3)/sqrt(p(1,3)**2+p(2,3)**2
     $     +p(3,3)**2),vheft,bheft,bfull,c,mur,mintw_current_stage
      if(itest.eq.2) return
c     two-loop points only in the integration stage (stage 1 of
c     mintwrapper, mintw_current_stage): the grid stage (0) and
c     everything else see the control variate alone
      if(mintw_current_stage.ne.1) return
c     with a Born suppression factor (bornsuppfact > 0, Born_phsp.f)
c     the two-loop points follow the suppressed density, i.e. they are
c     drawn where the integration samples; ftcv_sigref is then the
c     suppressed Born cross section (the total printed by a bornonly
c     run with the same suppression)
      call born_suppression(suppf)
      prob = min(1d0,xntarget*c*suppf/(xncalls*sigref))
c     selection factors per channel (any factor keeps the estimator
c     unbiased): ftcv_qqboost multiplies the probability of the
c     q qbar calls, which carry 0.5% of the Born cross section and
c     would otherwise hardly ever be drawn; ftcv_ggscale that of the
c     g g calls (0: no g g point, e.g. to measure the q qbar correction
c     alone with the seeds of an earlier run)
      if(bflav(1).ne.0) then
         prob = min(1d0,prob*qqboost)
      else
         prob = min(1d0,prob*ggscale)
      endif
      if(prob.le.0d0) return
      call bbhprov_rand01(p,bflav,mur,xi)
      if(xi.ge.prob) return
      nsel = nsel + 1
      if(itest.eq.1) then
         vfull = 1.25d0*vcv
         err = 0d0
      else
         call bbhprov_virtual(p,bflav,st_alpha,mur,vfull,err)
         if(err.eq.-4d0) then
c           collect mode of the provider (BBH_VIRT_MODE=collect): the
c           point has been written to the request list and is computed
c           later in its own job; this run only lists the points, the
c           control variate stands in and the result is NOT the answer
            write(*,'(a,i6,a,i9,a,es10.3,a)')
     $           ' fulltheory_virtual_cv: point',nsel,' at call',ncall,
     $           ' p =',prob,' REQUESTED (collect mode)'
            return
         endif
         if(err.lt.0d0) then
            write(*,*) ' fulltheory_virtual_cv: the two-loop virtual'
            write(*,*) ' is not available at a selected point (err ='
     $           ,err,'). Exiting ...'
            call exit(-1)
         endif
      endif
      virt = vcv + (vfull-vcv)/prob
      write(*,'(a,i6,a,i9,a,2i3,a,es10.3,3(a,es13.5))')
     $     ' fulltheory_virtual_cv: point',nsel,' at call',ncall,
     $     ' flav',bflav(1),bflav(2),' p =',prob,' V_full =',vfull,
     $     ' +-',err,' V_cv =',vcv
      end subroutine fulltheory_virtual_cv

c     fulltheorybench 1 (debugging aid, any run mode): at start-up the
c     Born and the virtual of Recola (HEFT, the conventions of this
c     generator) and the Born of the engine are printed at the two
c     reference phase-space points of the notes of bbH_yt2_mt,
c        A: sqrt(s) = 500, m_bb = 180;   B: sqrt(s) = 300, m_bb = 100
c     (cos th_H = 0.3, phi_H = 0.7, cos th_b = -0.4, phi_b = 2.1),
c     with alpha_s = fulltheorybench_as (default 0.118) and
c     muR = fulltheorybench_mu (default 100 GeV). Then the run stops.
c     It is used to fix the conversion between the renormalisation
c     and infrared conventions of the engine and those of POWHEG.
      subroutine fulltheory_bench
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'PhysPars.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8 p(0:3,nlegs),bh,bf,brcl,vrcl,vev,as,mu,sav_a,sav_m
      real * 8 pts(2,2)
      integer flav(nlegs,2),ip,ic
      real * 8 powheginput
      external powheginput
      data pts/500d0,180d0,300d0,100d0/
      data flav/0,0,25,5,-5, 1,-1,25,5,-5/

      vev = 1d0/sqrt(sqrt(2d0)*ph_gfermi)
      call bbhprov_init(ph_tmass,ph_bmass,ph_Hmass,vev)
      as = powheginput("#fulltheorybench_as")
      if(as.le.0d0) as = 0.118d0
      mu = powheginput("#fulltheorybench_mu")
      if(mu.le.0d0) mu = 100d0
      sav_a = st_alpha
      sav_m = st_muren2
      st_alpha = as
      st_muren2 = mu**2
      write(*,*) ' fulltheorybench: alpha_s, muR = ',as,mu
      do ip=1,2
         call bbhprov_point(pts(1,ip),pts(2,ip),0.3d0,0.7d0,-0.4d0,
     $        2.1d0,p)
         do ic=1,2
            call recola_born(p,flav(:,ic),brcl)
            call setvirtual_heft(p,flav(:,ic),vrcl)
            call bbhprov_born(0,p,flav(:,ic),as,bh)
            call bbhprov_born(1,p,flav(:,ic),as,bf)
            write(*,'(a,i2,a,2i3,5(a,es19.12))') ' fulltheorybench: point',
     $           ip,' flav',flav(1,ic),flav(2,ic),' B_recola',brcl,
     $           ' B_heft_engine',bh,' B_full_engine',bf,
     $           ' V_recola',vrcl,' V/B',vrcl/brcl
         enddo
      enddo
      st_alpha = sav_a
      st_muren2 = sav_m
      write(*,*) ' fulltheorybench: done, stopping.'
      call exit(0)
      end subroutine fulltheory_bench


c=======================================================================
c     NLO run in the full theory (fulltheory 1 without bornonly)
c=======================================================================
c     fulltheory_born_corr: Born of the full theory with its colour
c     correlations bornjk(j,k) = -<A|T_j.T_k|A> and, for the incoming
c     gluons, its spin correlations bmunu (conventions of setborn).
c     fulltheory_real: real emission of the full theory, one-loop
c     amplitudes of  g g -> b bbar H g,  q qbar -> b bbar H g,
c     q g -> b bbar H q  and the crossed channels (top loops with three
c     to five propagators, tensor integrals from COLLIER), divided by
c     alphas/(2 pi) as setreal requires.
c     fulltheory_virtual_resc: V_HEFT(Recola) * B_full/B_HEFT.
c
c     fulltheorycheck N: at the first N calls of each routine the same
c     quantity is computed in HEFT by the engine and by Recola and the
c     ratios are printed (they must be 1: momenta, flavours, colour and
c     spin conventions of the interface).
c
c     Checks of the engine (notes of bbH_yt2_mt): the real amplitudes
c     agree with Recola's SM model to 14 digits, and their soft limit
c     with the eikonal factor times the colour-correlated Born. The
c     limits as POWHEG takes them: softtest 1, colltest 1.
      subroutine fulltheory_init
      implicit none
      include 'PhysPars.h'
      logical, save :: ini = .true.
      real * 8 vev
      if(ini) then
         ini = .false.
         vev = 1d0/sqrt(sqrt(2d0)*ph_gfermi)
         call bbhprov_init(ph_tmass,ph_bmass,ph_Hmass,vev)
      endif
      end subroutine fulltheory_init

      subroutine fulltheory_born_corr(p,bflav,born,bornjk,bmunu)
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: bflav(nlegs)
      real * 8, intent(out) :: born,bornjk(nlegs,nlegs),
     $     bmunu(0:3,0:3,nlegs)
      real * 8 powheginput
      external powheginput
      logical, save :: ini = .true.
      integer, save :: ncheck = 0
      real * 8 bh,bjh(nlegs,nlegs),bmh(0:3,0:3,nlegs)
      real * 8 br,bjr(nlegs,nlegs),bmr(0:3,0:3,nlegs),d1,d2
      integer j,k

      if(ini) then
         ini = .false.
         call fulltheory_init
         ncheck = int(powheginput("#fulltheorycheck"))
         if(ncheck.lt.0) ncheck = 0
      endif
      call bbhprov_borncorr(1,p,bflav,st_alpha,born,bornjk,bmunu)
      if(ncheck.gt.0) then
         ncheck = ncheck - 1
         call bbhprov_borncorr(0,p,bflav,st_alpha,bh,bjh,bmh)
         call recola_born(p,bflav,br,bjr,bmr)
         d1 = 0d0
         d2 = 0d0
         do j=1,nlegs
            do k=1,nlegs
               if(j.ne.k) d1 = max(d1,abs(bjh(j,k)-bjr(j,k))/br)
            enddo
            if(bflav(j).eq.0) d2 = max(d2,maxval(abs(bmh(:,:,j)
     $           -bmr(:,:,j)))/br)
         enddo
         write(*,'(a,2i3,a,f14.10,2(a,es9.2),a,es13.6)')
     $        ' fulltheory_born_corr check: flav',bflav(1),bflav(2),
     $        ' HEFT engine/Recola: B',bh/br,' max |dB_jk|/B',d1,
     $        ' max |dB^mu^nu|/B',d2,'   B_full/B_HEFT',born/br
      endif
      end subroutine fulltheory_born_corr

      subroutine fulltheory_real(p,rflav,amp2)
      use recola_powheg, only: recola_real
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      integer, parameter :: nlegs=nlegrealexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: rflav(nlegs)
      real * 8, intent(out) :: amp2
      real * 8 powheginput
      external powheginput
      logical, save :: ini = .true.
      integer, save :: ncheck = 0
      real * 8, save :: rdebug = 0d0
      integer, save :: onlycall = 0
      logical, save :: realratio = .true.
      integer ft_nent
      common/cft_nent/ft_nent
      real * 8 rh,rr
      integer j

      if(ini) then
         ini = .false.
         call fulltheory_init
         ncheck = int(powheginput("#fulltheorycheck"))
         if(ncheck.lt.0) ncheck = 0
         rdebug = powheginput("#fulltheoryrealdebug")
         if(rdebug.lt.0d0) rdebug = 0d0
         onlycall = int(powheginput("#ftrealonlycall"))
c     fulltheoryrealratio 0 switches the form below off (default: on)
         realratio = powheginput("#fulltheoryrealratio").ne.0d0
      endif
c     ftrealonlycall N (N > 0, a debugging tool): the one-loop real of
c     the full theory only in call N of btilde, with all its points
c     written to unit 79; the HEFT real of Recola in all other calls
c     (same random numbers, so that one call of an integration can be
c     replayed in minutes)
      if(onlycall.gt.0) then
         call recola_real(p,rflav,rr)
         amp2 = rr
         if(ft_nent.eq.onlycall) then
            call fulltheory_real_ratio(p,rflav,rr,amp2)
            write(79,'(a,6i4,3es24.16)') 'R',rflav,amp2,rr,amp2/rr
            do j=1,nlegs
               write(79,'(4es24.16)') p(:,j)
            enddo
            flush(79)
         endif
         return
      endif
      if(realratio) then
         call recola_real(p,rflav,rr)
         call fulltheory_real_ratio(p,rflav,rr,amp2)
      else
         call bbhprov_real(1,p,rflav,st_alpha,amp2)
      endif
      if(ncheck.gt.0) then
         ncheck = ncheck - 1
         call bbhprov_real(0,p,rflav,st_alpha,rh)
         call recola_real(p,rflav,rr)
         write(*,'(a,6i4,a,f14.10,a,es13.6)')
     $        ' fulltheory_real check: flav',rflav,
     $        ' HEFT engine/Recola',rh/rr,'   R_full/R_HEFT',amp2/rr
      endif
c     fulltheoryrealdebug x (x > 0): the HEFT real of Recola is
c     computed as well and every point with R_full/R_HEFT > x or not
c     finite is written to unit 79 with its momenta (a monitor of the
c     numerical stability of the one-loop real amplitudes)
      if(rdebug.gt.0d0) then
         call recola_real(p,rflav,rr)
         if(.not.(amp2/rr.le.rdebug).or..not.(amp2.ge.0d0)) then
            write(79,'(a,6i4,3es16.8)') 'R',rflav,amp2,rr,amp2/rr
            do j=1,nlegs
               write(79,'(4es24.16)') p(:,j)
            enddo
            flush(79)
         endif
      endif
      end subroutine fulltheory_real

      subroutine fulltheory_real_ratio(p,rflav,rr,amp2)
c     Real of the full theory as
c        R_HEFT(Recola) * R_full(engine)/R_HEFT(engine).
c     Where the emitted parton is hard the two HEFT trees agree to 14
c     digits and this is the engine value.  Where it is very soft or
c     collinear (energies of 1e-6 GeV occur) the engine, whose diagram
c     files have the momentum of the emitted parton eliminated by
c     momentum conservation, loses digits that Recola, which uses that
c     momentum directly, keeps; the ratio of the two engine values is
c     insensitive to this (both see the same momenta), and POWHEG's
c     counterterms are matched by the Recola tree (2026-11-27).
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      integer, parameter :: nlegs=nlegrealexternal
      real * 8, intent(in)  :: p(0:3,nlegs),rr
      integer,  intent(in)  :: rflav(nlegs)
      real * 8, intent(out) :: amp2
      real * 8 rf,rh
      call bbhprov_real(1,p,rflav,st_alpha,rf)
      call bbhprov_real(0,p,rflav,st_alpha,rh)
      if(rh.gt.0d0.and.rr.gt.0d0) then
         amp2 = rr*rf/rh
      else
         amp2 = rf
      endif
      end subroutine fulltheory_real_ratio

      subroutine fulltheory_virtual_resc(p,vflav,virtual)
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: vflav(nlegs)
      real * 8, intent(out) :: virtual
      real * 8 vheft,bheft,bfull
      call fulltheory_init
      call setvirtual_heft(p,vflav,vheft)
      call recola_born(p,vflav,bheft)
      call bbhprov_born(1,p,vflav,st_alpha,bfull)
      virtual = vheft*bfull/bheft
      end subroutine fulltheory_virtual_resc


      block data fullth_init
      implicit none
      include 'pwhg_fullth.h'
      data ft_virtinborn/-1/
      end
