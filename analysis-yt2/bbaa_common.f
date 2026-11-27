c=======================================================================
c     bbaa_common.f
c
c     Shared core of the two "b b~ H as a background to HH -> b b~ gam gam"
c     analyses
c         pwhg_analysis-bbaa.f      event level (photons from the record)
c         pwhg_analysis-bbaa-fo.f   fixed order (stage 2, H decayed here)
c     Booking, selection and filling live here and ONLY here, so the two
c     analyses have identical histogram names, binning and cuts by
c     construction.  The front ends differ only in where the photons
c     come from.
c
c     Selection (arXiv:2307.09992, used in arXiv:2510.18815 Table 5/Fig.11)
c       jets     anti-kt R=0.4, pt > 25 GeV, |eta| < 2.5 (pseudorapidity)
c       b jet    jet with at least one b or b~ (parton) / B hadron
c                (a jet holding both b and b~ is ONE b jet)       [-EXP]
c                or IFN flavour (needs the IFNPlugin, else empty)  [-IFN]
c       >= 2 b jets, b1, b2 = the two hardest;  80 < m(b1,b2) < 140 GeV
c       photons  |eta| < 2.37, pt(gam1) > 0.35 m_gg, pt(gam2) > 0.25 m_gg,
c                105 < m_gg < 160 GeV
c       m*_2b2g  = m(b1 b2 gam gam) - m(b1 b2) - m_gg + 2 mH
c
c     No branching ratio is applied unless  bbaa_br  is set in
c     powheg.input (default 1).
c
c     Histograms (X = EXP, IFN):
c       xsec                     total cross section, no cut
c       pt_Higgs                 no cut
c       total-aa                 photon cuts only
c       n_b_jets-X               no other cut
c       n_light_jets-X           no other cut
c       total-2bjet-X            >= 2 b jets
c       total-2bjet-aa-X         >= 2 b jets + photon cuts
c       m_bb-X-nombb             >= 2 b jets + photon cuts (no m_bb cut)
c       total-fid-X              fiducial
c       total-fid-m2b2g-500-X    fiducial, m* < 500 GeV
c       total-fid-m2b2g-350-X    fiducial, m* < 350 GeV
c       mass_2b2gam-X-fid        m*, fiducial
c       pt_Higgs-X-fid           fiducial
c       m_bb-X-fid, pt_bjet1-X-fid, pt_bjet2-X-fid, n_light_jets-X-fid
c=======================================================================

      subroutine bbaa_setpar
c     cuts and switches; called by bbaa_book
      implicit none
      include 'bbaa_common.h'
      real * 8 powheginput
      external powheginput
      rjet     = 0.4d0
      ptjmin   = 25d0
      etajmax  = 2.5d0
      mbbmin   = 80d0
      mbbmax   = 140d0
      etagmax  = 2.37d0
      ptg1frac = 0.35d0
      ptg2frac = 0.25d0
      mggmin   = 105d0
      mggmax   = 160d0
c     nominal Higgs mass in m*: the one of the run
      mhnom = powheginput('#hmass')
      if(mhnom.le.0d0) mhnom = 125d0
c     optional overall factor (e.g. BR(H->gam gam)); default none
      brfac = powheginput('#bbaa_br')
      if(brfac.le.0d0) brfac = 1d0
c     number of decay directions of the internal isotropic H -> gam gam
      ndir = nint(powheginput('#bbaa_ndir'))
      if(ndir.le.0) ndir = ndirdef
      if(ndir.gt.maxdir) then
         write(*,*) ' bbaa_setpar: bbaa_ndir too large, max is ',maxdir
         call exit(-1)
      endif
      dirini = .true.
      write(*,*) '*****************************************************'
      write(*,*) ' bbaa analysis (bbH as background to HH->bb gam gam)'
      write(*,*) ' anti-kt R =',rjet,', pt_j >',ptjmin,', |eta_j| <',etajmax
      write(*,*) ' >= 2 b jets,',mbbmin,' < m_bb <',mbbmax
      write(*,*) ' |eta_gam| <',etagmax,', pt_gam1/m_gg >',ptg1frac,
     1     ', pt_gam2/m_gg >',ptg2frac
      write(*,*) mggmin,' < m_gg <',mggmax
      write(*,*) ' mH in m* =',mhnom,', overall factor (BR) =',brfac
      write(*,*) ' internal H->gam gam: ',ndir,' fixed directions'
      write(*,*) '*****************************************************'
      end


      subroutine bbaa_book
      implicit none
      include 'bbaa_common.h'
      integer, parameter :: nbins_m_2b2g=31
      real * 8 xx_m_2b2g(nbins_m_2b2g+1)
c     same m* binning as analysis-yb2/pwhg_analysis-flavantikt-bbgamgam.f
      data xx_m_2b2g /100d0,140d0,180d0,220d0,240d0,260d0,280d0,300d0,
     1     320d0,340d0,360d0,380d0,400d0,420d0,440d0,460d0,480d0,500d0,
     2     520d0,540d0,560d0,580d0,600d0,620d0,640d0,660d0,680d0,700d0,
     3     750d0,800d0,850d0,900d0/
      integer i

      call inihists
      call bbaa_setpar

      call bookupeqbins('xsec',1d0,0d0,1d0)
      call bookupeqbins('pt_Higgs',10d0,0d0,800d0)
      call bookupeqbins('total-aa',1d0,0d0,1d0)
      do i=1,2
         call bookupeqbins('n_b_jets-'//tag(i),1d0,-0.5d0,6.5d0)
         call bookupeqbins('n_light_jets-'//tag(i),1d0,-0.5d0,6.5d0)
         call bookupeqbins('total-2bjet-'//tag(i),1d0,0d0,1d0)
         call bookupeqbins('total-2bjet-aa-'//tag(i),1d0,0d0,1d0)
         call bookupeqbins('m_bb-'//tag(i)//'-nombb',5d0,0d0,500d0)
         call bookupeqbins('total-fid-'//tag(i),1d0,0d0,1d0)
         call bookupeqbins('total-fid-m2b2g-500-'//tag(i),1d0,0d0,1d0)
         call bookupeqbins('total-fid-m2b2g-350-'//tag(i),1d0,0d0,1d0)
         call bookup('mass_2b2gam-'//tag(i)//'-fid',nbins_m_2b2g,xx_m_2b2g)
         call bookupeqbins('pt_Higgs-'//tag(i)//'-fid',10d0,0d0,800d0)
         call bookupeqbins('m_bb-'//tag(i)//'-fid',5d0,0d0,200d0)
         call bookupeqbins('pt_bjet1-'//tag(i)//'-fid',5d0,0d0,400d0)
         call bookupeqbins('pt_bjet2-'//tag(i)//'-fid',5d0,0d0,400d0)
         call bookupeqbins('n_light_jets-'//tag(i)//'-fid',1d0,-0.5d0,6.5d0)
      enddo
      end


c=======================================================================
c     weights: one weight at fixed order; for events the reweighting
c     weights of the file if there are any (same convention as the
c     yb^2 analyses: W1 is the first weight of the file), else xwgtup
c=======================================================================
      subroutine bbaa_weights(dsig0,dsig,maxw,nw)
      implicit none
      integer maxw,nw
      real * 8 dsig0,dsig(maxw)
      include 'pwhg_weights.h'
      include 'pwhg_rwl.h'
      include 'bbaa_common.h'
      character * 6 whcprg
      common/cwhcprg/whcprg
      logical, save :: ini = .true.
      integer, save :: mode = 0, nwsave = 1
      if(ini) then
         mode = 0
         nwsave = 1
         if(whcprg.ne.'NLO   ') then
            if(rwl_initialized.eq.rwl_initialized_const
     1           .and.rwl_num_weights.gt.0) then
               mode = 1
               nwsave = rwl_num_weights
            elseif(weights_num.gt.0) then
               mode = 2
               nwsave = weights_num
            endif
         endif
         if(nwsave.gt.maxw) then
            write(*,*) ' bbaa_weights: ',nwsave,' weights, max is ',maxw
            call exit(-1)
         endif
         call setupmulti(nwsave)
         write(*,*) ' bbaa analysis: ',whcprg,', number of weights ',nwsave
         ini = .false.
      endif
      nw = nwsave
      dsig(1:maxw) = 0d0
      if(mode.eq.1) then
         dsig(1:nw) = rwl_weights(1:nw)
      elseif(mode.eq.2) then
         dsig(1:nw) = weights_val(1:nw)
      else
         dsig(1) = dsig0
      endif
      dsig(1:nw) = dsig(1:nw)*brfac
      end


c=======================================================================
c     event record -> jet input, Higgs, photons   (all from HEPEVT, which
c     every driver fills: NLO, LHE and shower)
c=======================================================================
      subroutine bbaa_get_tracks(maxtrk,ntrk,ptrk,idtrk)
c     final-state partons and hadrons; no leptons, photons, bosons
c     (same choice as the yb^2 analyses)
      implicit none
      include 'hepevt.h'
      integer maxtrk,ntrk,idtrk(maxtrk)
      real * 8 ptrk(4,maxtrk)
      integer j,ida
      ntrk = 0
      do j=1,nhep
         if(isthep(j).ne.1) cycle
         ida = abs(idhep(j))
         if(.not.(ida.le.5.or.ida.eq.21.or.ida.ge.40)) cycle
         if(ntrk.eq.maxtrk) then
            write(*,*) ' bbaa_get_tracks: increase maxtrk'
            call exit(-1)
         endif
         ntrk = ntrk + 1
         ptrk(1:4,ntrk) = phep(1:4,j)
         idtrk(ntrk) = idhep(j)
      enddo
      end

      subroutine bbaa_find_higgs(pH,nfound)
c     stable Higgs bosons in the record
      implicit none
      include 'hepevt.h'
      real * 8 pH(4)
      integer nfound,j
      nfound = 0
      do j=1,nhep
         if(idhep(j).eq.25.and.isthep(j).eq.1) then
            nfound = nfound + 1
            pH(1:4) = phep(1:4,j)
         endif
      enddo
      end

      subroutine bbaa_find_photons(pg1,pg2,nfound)
c     final-state photons from the Higgs decay (the mother chain may go
c     through copies of the photon); pg1 is the harder of the two hardest
      implicit none
      include 'hepevt.h'
      real * 8 pg1(4),pg2(4),pt2,pt2a,pt2b
      integer nfound,j,k,i1,i2,nstep
      nfound = 0
      i1 = 0
      i2 = 0
      pt2a = -1d0
      pt2b = -1d0
      do j=1,nhep
         if(idhep(j).ne.22.or.isthep(j).ne.1) cycle
         k = jmohep(1,j)
         nstep = 0
         do while(k.ge.1.and.k.le.nhep.and.nstep.lt.nhep)
            if(idhep(k).ne.22) exit
            k = jmohep(1,k)
            nstep = nstep + 1
         enddo
         if(k.lt.1.or.k.gt.nhep) cycle
         if(idhep(k).ne.25) cycle
         nfound = nfound + 1
         pt2 = phep(1,j)**2+phep(2,j)**2
         if(pt2.gt.pt2a) then
            i2 = i1
            pt2b = pt2a
            i1 = j
            pt2a = pt2
         elseif(pt2.gt.pt2b) then
            i2 = j
            pt2b = pt2
         endif
      enddo
      if(nfound.ge.2) then
         pg1(1:4) = phep(1:4,i1)
         pg2(1:4) = phep(1:4,i2)
      endif
      end


c=======================================================================
c     photon cuts
c=======================================================================
      function bbaa_photon_pass(pg1,pg2)
      implicit none
      include 'bbaa_common.h'
      logical bbaa_photon_pass
      real * 8 pg1(4),pg2(4)
      real * 8 mgg2,mgg,pt1,pt2,pthard,ptsoft,pa1,pa2
      logical, save :: ini = .true.
      real * 8, save :: tanhmax
      if(ini) then
         tanhmax = tanh(etagmax)
         ini = .false.
      endif
      bbaa_photon_pass = .false.
      mgg2 = (pg1(4)+pg2(4))**2-(pg1(1)+pg2(1))**2
     1      -(pg1(2)+pg2(2))**2-(pg1(3)+pg2(3))**2
      mgg = sqrt(max(mgg2,0d0))
      if(mgg.le.mggmin.or.mgg.ge.mggmax) return
      pt1 = sqrt(pg1(1)**2+pg1(2)**2)
      pt2 = sqrt(pg2(1)**2+pg2(2)**2)
      pthard = max(pt1,pt2)
      ptsoft = min(pt1,pt2)
      if(pthard.le.ptg1frac*mgg) return
      if(ptsoft.le.ptg2frac*mgg) return
c     |eta| < etamax  <=>  |pz| < tanh(etamax) |p|
      pa1 = sqrt(pt1**2+pg1(3)**2)
      pa2 = sqrt(pt2**2+pg2(3)**2)
      if(abs(pg1(3)).ge.tanhmax*pa1) return
      if(abs(pg2(3)).ge.tanhmax*pa2) return
      bbaa_photon_pass = .true.
      end


c=======================================================================
c     internal isotropic H -> gam gam
c
c     acc = fraction of the decay solid angle (H rest frame) for which
c     the two photons pass the photon cuts, obtained as the equal-weight
c     average over a FIXED set of ndir directions (Fibonacci lattice on
c     the sphere, polar axis tilted away from the beam).  No random
c     numbers: the POWHEG sequence is untouched, and the photons are a
c     continuous function of the Higgs momentum alone, so real emission
c     and counterterms see the same decay in the soft/collinear limits.
c
c     None of the histograms depends on the photon momenta except
c     through the cuts (m* and pt_H depend on p_gam1+p_gam2 = p_H only),
c     so filling once with weight dsig*acc is identical to filling ndir
c     times with dsig/ndir.
c=======================================================================
      subroutine bbaa_isodecay_acc(pH,acc)
      implicit none
      include 'bbaa_common.h'
      real * 8 pH(4),acc
      real * 8, save :: dirs(3,maxdir)
      real * 8, save :: pHold(4) = (/0d0,0d0,0d0,-1d0/), accold = 0d0
      real * 8 mh2,mh,pdotn,fac,pg1(4),pg2(4)
      integer i,npass
      logical bbaa_photon_pass
      external bbaa_photon_pass

      if(dirini) then
         call bbaa_setdirs(ndir,dirs)
         dirini = .false.
         pHold(4) = -1d0
      endif
c     same Higgs momentum as in the previous call (Born-like terms of
c     one phase-space point): reuse
      if(all(pH.eq.pHold)) then
         acc = accold
         return
      endif

      mh2 = pH(4)**2-pH(1)**2-pH(2)**2-pH(3)**2
      mh = sqrt(max(mh2,0d0))
      npass = 0
      if(mh.gt.0d0) then
         do i=1,ndir
c     photon 1: (mh/2)(n,1) boosted with the velocity of the Higgs
            pdotn = pH(1)*dirs(1,i)+pH(2)*dirs(2,i)+pH(3)*dirs(3,i)
            fac = 0.5d0*(pdotn/(pH(4)+mh)+1d0)
            pg1(1:3) = 0.5d0*mh*dirs(1:3,i)+fac*pH(1:3)
            pg1(4) = 0.5d0*(pH(4)+pdotn)
            pg2(1:4) = pH(1:4)-pg1(1:4)
            if(bbaa_photon_pass(pg1,pg2)) npass = npass + 1
         enddo
      endif
      acc = dble(npass)/dble(ndir)
      pHold = pH
      accold = acc
      end

      subroutine bbaa_setdirs(n,dirs)
c     Fibonacci lattice of n points on the unit sphere, with its polar
c     axis along u (not the beam, nor transverse to it)
      implicit none
      integer n,i
      real * 8 dirs(3,n)
      real * 8 pi,golden,z,s,phi,u(3),e1(3),e2(3)
      parameter (pi=3.141592653589793238d0)
      u = (/0.36d0,0.48d0,0.80d0/)
      e1 = (/0.8d0,-0.6d0,0d0/)
c     e2 = u x e1
      e2(1) = u(2)*e1(3)-u(3)*e1(2)
      e2(2) = u(3)*e1(1)-u(1)*e1(3)
      e2(3) = u(1)*e1(2)-u(2)*e1(1)
      golden = 0.5d0*(1d0+sqrt(5d0))
      do i=1,n
         z = 1d0-(2d0*i-1d0)/dble(n)
         s = sqrt(max(0d0,1d0-z**2))
         phi = 2d0*pi*mod(dble(i)/golden,1d0)
         dirs(1:3,i) = s*cos(phi)*e1(1:3)+s*sin(phi)*e2(1:3)+z*u(1:3)
      enddo
      end


c=======================================================================
c     jets, selection, filling
c
c     dsig(nw)   event weights
c     ptrk,idtrk jet input (px,py,pz,E) and PDG codes
c     pH         momentum of the Higgs = of the photon pair
c     wgam       photon-cut weight: 1/0 for photons from the record, the
c                decay acceptance for the internal decay
c=======================================================================
      subroutine bbaa_fill(dsig,nw,ntrk,ptrk,idtrk,pH,wgam)
      implicit none
      include 'bbaa_common.h'
      integer nw,ntrk,idtrk(*)
      real * 8 dsig(nw),ptrk(4,*),pH(4),wgam
      integer maxjet
      parameter (maxjet=4000)
      real * 8, save :: pj(4,maxjet)
      integer, save :: jetvec(maxjet),isb(maxjet),idifn(maxjet)
      real * 8 w(nw)
      real * 8 palg,ptj,etaj,pb1(4),pb2(4),pbb(4),p4(4)
      real * 8 ptb1,ptb2,mbb,m4,mgg,mstar,ptH
      integer idef,nj,i,j,nb,nl,ib1,ib2
      logical bbaa_hasb
      external bbaa_hasb
      real * 8 bbaa_mass
      external bbaa_mass

      if(ntrk.gt.maxjet) then
         write(*,*) ' bbaa_fill: increase maxjet'
         call exit(-1)
      endif

      w(1:nw) = dsig(1:nw)*wgam
      ptH = sqrt(pH(1)**2+pH(2)**2)
      mgg = bbaa_mass(pH)

      call filld('xsec',0.5d0,dsig)
      call filld('pt_Higgs',ptH,dsig)
      if(wgam.gt.0d0) call filld('total-aa',0.5d0,w)
      if(ntrk.lt.1) return

      do idef=1,2
         nj = 0
         jetvec(1:ntrk) = 0
         if(idef.eq.1) then
c     anti-kt; b jet = at least one b-flavoured constituent
            palg = -1d0
            call fastjetppgenkt(ptrk,ntrk,rjet,palg,ptjmin,pj,nj,jetvec)
            isb(1:max(nj,1)) = 0
            do j=1,ntrk
               if(jetvec(j).lt.1.or.jetvec(j).gt.nj) cycle
               if(bbaa_hasb(idtrk(j))) isb(jetvec(j)) = 1
            enddo
         else
c     IFN (nj = 0 if the plugin is not linked, see analysis-MA/ifn_stub.cc)
            do j=1,ntrk
               idifn(j) = idtrk(j)
               if(idifn(j).eq.0) idifn(j) = 21
            enddo
            call fastjetifn(ptrk,idifn,ntrk,rjet,ptjmin,pj,isb,nj,jetvec)
            if(nj.eq.0) cycle
         endif

c     jets within acceptance; the two hardest b jets
         nb = 0
         nl = 0
         ib1 = 0
         ib2 = 0
         ptb1 = -1d0
         ptb2 = -1d0
         do i=1,nj
            call bbaa_pteta(pj(1,i),ptj,etaj)
            if(ptj.le.ptjmin.or.abs(etaj).ge.etajmax) cycle
            if(isb(i).eq.1) then
               nb = nb + 1
               if(ptj.gt.ptb1) then
                  ib2 = ib1
                  ptb2 = ptb1
                  ib1 = i
                  ptb1 = ptj
               elseif(ptj.gt.ptb2) then
                  ib2 = i
                  ptb2 = ptj
               endif
            else
               nl = nl + 1
            endif
         enddo

         call filld('n_b_jets-'//tag(idef),dble(nb),dsig)
         call filld('n_light_jets-'//tag(idef),dble(nl),dsig)
         if(nb.lt.2) cycle
         call filld('total-2bjet-'//tag(idef),0.5d0,dsig)
         if(wgam.le.0d0) cycle
         call filld('total-2bjet-aa-'//tag(idef),0.5d0,w)

         pb1(1:4) = pj(1:4,ib1)
         pb2(1:4) = pj(1:4,ib2)
         pbb = pb1 + pb2
         p4 = pbb + pH
         mbb = bbaa_mass(pbb)
         m4 = bbaa_mass(p4)
         mstar = m4 - mbb - mgg + 2d0*mhnom
         call filld('m_bb-'//tag(idef)//'-nombb',mbb,w)
         if(mbb.le.mbbmin.or.mbb.ge.mbbmax) cycle

c     fiducial region
         call filld('total-fid-'//tag(idef),0.5d0,w)
         if(mstar.lt.500d0)
     1        call filld('total-fid-m2b2g-500-'//tag(idef),0.5d0,w)
         if(mstar.lt.350d0)
     1        call filld('total-fid-m2b2g-350-'//tag(idef),0.5d0,w)
         call filld('mass_2b2gam-'//tag(idef)//'-fid',mstar,w)
         call filld('pt_Higgs-'//tag(idef)//'-fid',ptH,w)
         call filld('m_bb-'//tag(idef)//'-fid',mbb,w)
         call filld('pt_bjet1-'//tag(idef)//'-fid',ptb1,w)
         call filld('pt_bjet2-'//tag(idef)//'-fid',ptb2,w)
         call filld('n_light_jets-'//tag(idef)//'-fid',dble(nl),w)
      enddo
      end


c=======================================================================
c     helpers
c=======================================================================
      function bbaa_hasb(id)
c     b quark or b-flavoured hadron (B mesons, bottomonium, b baryons)
      implicit none
      logical bbaa_hasb
      integer id,ida
      ida = abs(id)
      bbaa_hasb = ida.eq.5 .or. (ida.gt.500.and.ida.lt.600)
     1     .or. (ida.gt.5000.and.ida.lt.6000)
      end

      function bbaa_mass(p)
      implicit none
      real * 8 bbaa_mass,p(4)
      bbaa_mass = sqrt(max(0d0,p(4)**2-p(1)**2-p(2)**2-p(3)**2))
      end

      subroutine bbaa_pteta(p,pt,eta)
c     transverse momentum and pseudorapidity
      implicit none
      real * 8 p(4),pt,eta,pv
      pt = sqrt(p(1)**2+p(2)**2)
      pv = sqrt(pt**2+p(3)**2)
      if(pt.lt.1d-10*pv.or.pv.eq.0d0) then
         eta = sign(1d8,p(3))
      else
         eta = 0.5d0*log((pv+p(3))/(pv-p(3)))
      endif
      end
