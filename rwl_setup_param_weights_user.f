c     Process-specific reweighting keys (see rwl_setup_param_weights.f
c     of POWHEG-BOX-RES), as in MiNNLOPS_res/ttH_NLO:
c        etascfact   massification scale factor eta (MAapprox 1)
c        lambdascvar share of m_b^2 moved into pT by the massless
c                    mapping (MAapprox_mapping 2), must be > 0
c        virtinBorn  0/1: overrides the key virtinBorn of powheg.input
c                    for this weight (bornonly 1 is needed). With it a
c                    file of Born events gets a weight in which the
c                    virtual (times alphas/2pi) replaces the Born at
c                    the phase-space point and flavour of each event:
c                    sum of these weights / sum of the Born weights
c                    = sigma_V / sigma_LO. With fulltheory 1 this is
c                    the way to evaluate the two-loop virtual of the
c                    full theory on a small number of events.
c     count = 0: store, count = -1: restore, count > 0: set weight count
      subroutine rwl_setup_params_weights_user(count)
      implicit none
      integer count
      include 'pwhg_rwl.h'
      include 'pwhg_MAeta.h'
      include 'pwhg_fullth.h'
      integer, save :: old_ft_virtinborn
      real * 8, save :: old_ma_eta,old_ma_lam
      logical rwl_keypresent
      real * 8 val
      if(count==0) then
         old_ma_eta = ma_eta
         old_ma_lam = ma_lam
         old_ft_virtinborn = ft_virtinborn
      elseif(count == -1) then
         ma_eta = old_ma_eta
         ma_lam = old_ma_lam
         ft_virtinborn = old_ft_virtinborn
      else
         ft_virtinborn = old_ft_virtinborn
         if(rwl_keypresent(count,'virtinBorn',val)) then
            ft_virtinborn = nint(val)
         endif
         if(rwl_keypresent(count,'etascfact',val)) then
            ma_eta = val
         endif
         if(rwl_keypresent(count,'lambdascvar',val)) then
            if(val.le.0d0) then
               write(*,*) ' lambdascvar must be > 0 (IR safety)'
               call exit(-1)
            endif
            ma_lam = val
         endif
      endif
      end
