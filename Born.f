      subroutine setborn(p,bflav,born,bornjk,bmunu)
c     Wrapper subroutine calling the Recola Born.
c     No bottom Yukawa is involved in the yt^2 contribution, hence
c     none of the running-Yukawa machinery of the yb^2 generator
c     (bbH4FS) is needed here.
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'pwhg_flg.h'
      include 'pwhg_flst.h'
      include 'pwhg_rwl.h'
      include 'pwhg_fullth.h'

      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: bflav(nlegs)
      real * 8, intent(out) :: born
      real * 8, intent(out) :: bornjk(nlegs,nlegs)
      real * 8, intent(out) :: bmunu(0:3,0:3,nlegs)
      real * 8 powheginput
      external powheginput
      logical virtnow
      logical, save :: ini = .true., virtinBorn = .false.,
     $     madebug = .false., fulltheory = .false.,
     $     fulltheorycv = .false.

c     virtinBorn 1 together with bornonly 1: the VIRTUAL of
c     virtual.f is returned in place of the Born, multiplied by
c     alphas/(2 pi), the factor that POWHEG applies to setvirtual. A
c     Born-only run then integrates the one-loop contribution alone,
c     in the Born phase space (use LOevents 1 as well).
c     The virtual that comes back is the exact one (MAapprox 0) or the
c     massified one (MAapprox 1); running the two jobs and comparing
c     them, and varying etascfact inside MAapprox, is what the
c     uncertainty estimate is built from.
c     The key is case sensitive, like all keys of powheg.input. The
c     old spelling with a small b is not accepted any more: a card that
c     still has it stops the run, so that it cannot silently produce
c     the plain Born.
c     Without bornonly the flag is IGNORED (with a warning): in an NLO
c     run the Born also enters the subtraction terms, the soft-virtual
c     term and the Sudakov, where the virtual must not replace it.
c     Since bornjk and bmunu are set to zero, and the equivalent
c     flavour structures are found by calling this routine, a run
c     directory must not mix runs with and without the flag (delete
c     sigborn_equiv* and the grids when switching).
      if(ini) then
         ini = .false.
         virtinBorn = powheginput("#virtinBorn").eq.1
c        the old key: all lower case
         if(powheginput("#virtin"//"born").ne.-1d6) then
            write(*,*) '*****************************************'
            write(*,*) ' setborn: the key virtin'//'born has been'
            write(*,*) ' renamed virtinBorn (capital B). Change it'
            write(*,*) ' in powheg.input. Exiting ...'
            write(*,*) '*****************************************'
            call exit(-1)
         endif
         if(virtinBorn .and. .not.flg_bornonly) then
            write(*,*) '*****************************************'
            write(*,*) ' setborn: virtinBorn 1 needs bornonly 1.'
            write(*,*) ' bornonly is off: virtinBorn is IGNORED,'
            write(*,*) ' the Born is the Born.'
            write(*,*) '*****************************************'
            virtinBorn = .false.
         endif
         if(virtinBorn) then
            write(*,*) '*****************************************'
            write(*,*) ' setborn: virtinBorn 1 and bornonly 1:'
            write(*,*) ' the VIRTUAL (times alphas/2pi) replaces'
            write(*,*) ' the Born.'
            write(*,*) '*****************************************'
         endif
         madebug = powheginput("#MAdebug").eq.1
c        fulltheory 1 together with bornonly 1: the Born is the
c        loop-induced one of the full theory (top-quark loop, exact
c        top-mass dependence), see fulltheory.f, instead of the HEFT
c        tree-level Born of Recola. The real and the virtual of the
c        full theory are not available, hence the key is refused
c        without bornonly. bornjk and bmunu are set to zero (a
c        Born-only integration does not use them); the colour flows of
c        the events are still chosen with the HEFT amplitudes. As for
c        virtinBorn, do not mix runs with and without the key in one
c        run directory.
c        fulltheory 1 without bornonly: NLO run with the Born (colour
c        and spin correlated) and the real emission of the full theory.
c        fulltheory 1 with virtinBorn 1 (and bornonly 1): the two-loop
c        virtual of the full theory in place of the Born, the
c        counterpart of the HEFT run with virtinBorn 1.
         if(powheginput("#fulltheorybench").eq.1) call fulltheory_bench
         fulltheory = powheginput("#fulltheory").eq.1
         fulltheorycv = powheginput("#fulltheorycv").eq.1
         if(fulltheory .and. .not.flg_bornonly) then
            write(*,*) '*****************************************'
            write(*,*) ' setborn: fulltheory 1 without bornonly:'
            write(*,*) ' Born (with colour and spin correlations)'
            write(*,*) ' and real emission of the FULL THEORY; the'
            write(*,*) ' virtual is the HEFT one rescaled with'
            write(*,*) ' B_full/B_HEFT (see virtual.f).'
            write(*,*) '*****************************************'
         endif
         if(fulltheory .and. virtinBorn) then
            write(*,*) '*****************************************'
            write(*,*) ' setborn: fulltheory 1 and virtinBorn 1:'
            write(*,*) ' the TWO-LOOP VIRTUAL of the full theory'
            write(*,*) ' (times alphas/2pi) replaces the Born.'
            write(*,*) ' Every new phase-space point costs CPU'
            write(*,*) ' hours: see fulltheory.f.'
            write(*,*) '*****************************************'
         endif
      endif
c     a weight of the reweighting can set virtinBorn (key virtinBorn
c     of the weight, see rwl_setup_param_weights_user.f)
      virtnow = virtinBorn
      if(ft_virtinborn.ge.0) then
         virtnow = ft_virtinborn.eq.1
         if(virtnow .and. .not.flg_bornonly) then
            write(*,*) ' setborn: a weight with virtinBorn=1 needs'
            write(*,*) ' bornonly 1. Exiting ...'
            call exit(-1)
         endif
      endif
      if(fulltheory .and. .not.flg_bornonly) then
c        NLO run in the full theory: Born with its colour and spin
c        correlations (subtraction terms, soft-virtual term)
         call fulltheory_born_corr(p,bflav,born,bornjk,bmunu)
         return
      endif
      if(fulltheory) then
         if(virtnow) then
c           two-loop virtual of the full theory, POWHEG conventions.
c           In a reweighting only the weight of the flavour structure
c           of the event (rwl_index) is used: the other initial states
c           (gg, q qbar, qbar q) are not computed, a point costs CPU
c           hours.
            if(ft_virtinborn.eq.1) then
               if(sign(1,bflav(1))*min(1,abs(bflav(1))).ne.
     $              sign(1,flst_born(1,rwl_index))
     $              *min(1,abs(flst_born(1,rwl_index)))) then
                  born = 0d0
                  bornjk = 0d0
                  bmunu  = 0d0
                  return
               endif
            endif
            if(fulltheorycv .and. ft_virtinborn.lt.0) then
c              phase-space integration: control-variate estimator
               call fulltheory_virtual_cv(p,bflav,born)
            else
               call fulltheory_virtual(p,bflav,born)
            endif
            born = born*st_alpha/(2d0*pi)
         else
            call fulltheory_born(p,bflav,born)
         endif
         bornjk = 0d0
         bmunu  = 0d0
         return
      endif
      if(virtnow) then
         call setvirtual(p,bflav,born)
         born = born*st_alpha/(2d0*pi)
c        MAdebug 1 : dump pT_b, pT_bbar, m_bb and the weight to fort.77
         if(madebug) write(77,'(2i4,4e16.8)')
     $        bflav(1),bflav(2),dsqrt(p(1,4)**2+p(2,4)**2),
     $        dsqrt(p(1,5)**2+p(2,5)**2),
     $        dsqrt((p(0,4)+p(0,5))**2-(p(1,4)+p(1,5))**2
     $        -(p(2,4)+p(2,5))**2-(p(3,4)+p(3,5))**2),born
         bornjk = 0d0
         bmunu  = 0d0
         return
      endif

      call recola_born(p,bflav,born,bornjk,bmunu)

      end subroutine setborn

      subroutine setbornonly(p,bflav,born)
      use recola_powheg, only: recola_born
      implicit none
      include 'nlegborn.h'
      integer, parameter :: nlegs=nlegbornexternal
      real * 8, intent(in)  :: p(0:3,nlegs)
      integer,  intent(in)  :: bflav(nlegs)
      real * 8, intent(out) :: born

      call recola_born(p,bflav,born)

      end subroutine setbornonly



      subroutine borncolour_lh
c Wrapper subroutine to call the Recola code to associate
c a (leading) color structure to an event.
      use recola_powheg, only: recola_borncolour_ifl
      implicit none
      include 'nlegborn.h'
      include 'LesHouches.h'
      include 'pwhg_rad.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      real * 8 p(0:3,nlegborn)
      integer bflav(nlegborn),is_fs_flav(nlegborn),
     1     is_fs(nlegborn),isfslength,color(2,nlegborn)
      integer i,j,iret,icount,iprint,ifl

      do i=1,flst_bornlength(rad_ubornsubp)
         bflav(i)=idup(i)
         if (bflav(i).eq.21) bflav(i)=0
      enddo
      call getisfsparticles(nup,bflav,flst_bornres(:,rad_ubornsubp),
     1     isfslength,is_fs)
      do j=1,isfslength
        is_fs_flav(j) = bflav(is_fs(j))
        p(:,j) = kn_cmpborn(:,is_fs(j))
      enddo

      icount = 0
      iprint = 2

      call allow_all_colors

 1    continue
      icount = icount + 1
      if(icount.gt.1000000) then
        write(*,*) ' borncolour_lh : cannot find colour configuration '
        write(*,*) ' consistent with resonance assignment. Exiting ... '
        call exit(-1)
      elseif(icount.gt.iprint) then
        write(*,*) ' borncolour_lh : try another one '
        write(*,*) ' borncolour_lh:',iprint,' tries; keep trying'
        iprint = iprint*10
      endif

      ! call Recola colour flow
      call recola_borncolour_ifl(p,is_fs_flav,color,ifl)

      do j=1,isfslength
         icolup(:,is_fs(j))=color(:,j)
      enddo

      call complete_resonance_colours(iret)
      if(iret.lt.0) then
         call disallow_color(ifl)
         goto 1
      endif

      end

      subroutine finalize_lh
      implicit none
      call check_leshouches
      call lhefinitemasses
      end


      subroutine complete_resonance_colours(iret)
      implicit none
      integer iret
      include 'LesHouches.h'
      integer iup,kup,moth,col(nup),acol(nup),ncol,nacol,jcol,jacol
      logical is_coloured
      external is_coloured
c Look for coloured resonances
      do iup = 3,nup
         if(istup(iup).gt.1) then
            ncol = 0
            nacol = 0
            do kup = 3,nup
               if(istup(kup).eq.1) then
                  moth = mothup(1,kup)
                  do while (moth.ne.0)
                     if(moth.eq.iup) exit
                     moth = mothup(1,moth)
                  enddo
                  if(moth.ne.0) then
                     if(icolup(1,kup).ne.0) then
                        ncol = ncol + 1
                        col(ncol) = icolup(1,kup)
                     endif
                     if(icolup(2,kup).ne.0) then
                        nacol = nacol + 1
                        acol(nacol) = icolup(2,kup)
                     endif
                  endif
               endif
            enddo
            do jacol = 1,nacol
               do jcol = 1,ncol
                  if(col(jcol).eq.acol(jacol)) then
                     col(jcol) = 0
                     acol(jacol) = 0
                  endif
               enddo
            enddo
c at most one colour and one anticolour should be left
            icolup(:,iup) = 0
            do jcol = 1,ncol
               if(col(jcol).ne.0) then
                  icolup(1,iup) = col(jcol)
                  col(jcol) = 0
                  if(.not.all(col(1:ncol).eq.0)) then
                     iret = -1
                     return
                  else
                     exit
                  endif
               endif
            enddo
            do jacol = 1,nacol
               if(acol(jacol).ne.0) then
                  icolup(2,iup) = acol(jacol)
                  acol(jacol) = 0
                  if(.not.all(acol(1:nacol).eq.0)) then
                     iret = -1
                     return
                  else
                     exit
                  endif
               endif
            enddo
c TODO : check that the colour assignment is consistent with flavour
            if(( idup(iup).eq. 6 .and. .not. (icolup(1,iup).ne.0.and.icolup(2,iup).eq.0) ) .or.
     1         ( idup(iup).eq.-6 .and. .not. (icolup(2,iup).ne.0.and.icolup(1,iup).eq.0) ) .or.
     2         ( abs(idup(iup)) .ne. 6 .and. .not. (icolup(1,iup).eq.0.and.icolup(2,iup).eq.0) ) ) then
               iret = -1
               return
            endif
         endif
      enddo
      iret = 0
      end


      integer function allowed_color(ifl)
      implicit none
      integer ifl,iallowed
      call pilot_allow_color(ifl,'g',iallowed)
      allowed_color = iallowed
      end

      subroutine disallow_color(ifl)
      implicit none
      integer ifl,iallowed
      call pilot_allow_color(ifl,'s',iallowed)
      end

      subroutine allow_all_colors
      implicit none
      integer ifl,iallowed
      call pilot_allow_color(ifl,'r',iallowed)
      end
 
      subroutine pilot_allow_color(ifl,mode,iallowed)
      implicit none
c mode = g,s,r for get, set, reset
      integer ifl,iallowed
      character * 1 mode
c
      integer, save :: maxforbid=0
      integer, allocatable, save :: forbidden(:)
      integer, allocatable :: saveforbidden(:)
      integer, save :: nforbid=0
      integer k
      if(mode == 'r') then
         nforbid = 0
      elseif(mode == 'g') then
         do k=1,nforbid
            if(forbidden(k) == ifl) then
               iallowed = 0
               return
            endif
         enddo
         iallowed = 1
      elseif(mode == 's') then
         if(nforbid >= maxforbid) then
            if(allocated(forbidden)) then
               allocate(saveforbidden(maxforbid))
               saveforbidden = forbidden
               deallocate(forbidden)
               allocate(forbidden(maxforbid+10))
               forbidden(1:maxforbid) = saveforbidden
               deallocate(saveforbidden)
               maxforbid = maxforbid+10
            else
               maxforbid = maxforbid+10
               allocate(forbidden(maxforbid))
            endif
         endif
         nforbid = nforbid + 1
         forbidden(nforbid) = ifl
      else
         write(*,*) ' pilot_allow_color: mode ',mode,' not allowed!'
         write(*,*) ' exiting ...'
         call exit(-1)
      endif
      end
