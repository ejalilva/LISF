!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.5
!
! Copyright (c) 2024 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
!BOP
! !ROUTINE: NoahMP401_setsoilm_l1
!  \label{NoahMP401_setsoilm_l1}
!
! !REVISION HISTORY:
! 14 Mar 2017: Sujay Kumar; Initial Specification
! 29 May 2020: Bailing Li; single-layer version for Noah-MP4.0.1
!              (HydroGlobe branch, W. Nie / K. Nie, update/global-da-combined_r1)
! 25 Sep 2026: Ehsan Jalilvand; ported as a separate layer-1 routine for
!              NISAR DA. Same rules as the HydroGlobe branch, with two fixes:
!              (1) the bounds come from the soil type of the ensemble being
!                  checked (the original used the soil type of the last tile
!                  of the domain);
!              (2) each ensemble is addressed as a block of nensem tiles,
!                  so the routine is also correct with several tiles per
!                  grid cell (the original assumed one tile per grid cell).
!
! !INTERFACE:
subroutine NoahMP401_setsoilm_l1(n, LSM_State)
! !USES:
  use ESMF
  use LIS_coreMod
  use LIS_logMod
  use NoahMP401_lsmMod
  use NOAHMP_TABLES_401, ONLY : SMCMAX_TABLE, SMCWLT_TABLE

  implicit none
! !ARGUMENTS:
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
!
! !DESCRIPTION:
!
!  Writes the layer-1 analysis into Noah-MP. The rules are applied to each
!  ensemble (the nensem members of one tile) after the EnKF analysis and
!  after every state perturbation:
!
!  1. Ice point: if the prior smc(1) of any member is above porosity or
!     above 0.50, no member gets an increment.
!  2. Out of range: if any member's analysis is outside
!     [wilting point, porosity] and the members are not all equal, the
!     ensemble spread is shrunk toward the last (unperturbed) member by
!     (spread of the valid members) / (spread of all members). If no member
!     is valid, the update is cancelled.
!  3. Ice present: if smc(1) differs from sh2o(1) in any member, the
!     ensemble is not updated.
!  4. Otherwise smc(1) takes the analysis and sh2o(1) gets the same
!     increment. Layers 2 and below are not changed here.
!
!EOP
  type(ESMF_Field)       :: sm1Field
  real, pointer          :: soilm1(:)
  integer                :: i, t, t_ctl, nens
  integer                :: soiltyp
  integer                :: status
  real                   :: smc_wlt, smc_max, delta
  logical                :: ice_point, ice_present
  logical                :: out_of_range, members_differ, rescale_ok
  integer                :: n_ens, n_icepoint, n_rescaled, n_cancelled, n_icepresent

  external               :: noahmp401_l1_rescale_spread

  call ESMF_StateGet(LSM_State,"Soil Moisture Layer 1",sm1Field,rc=status)
  call LIS_verify(status,&
       "ESMF_StateGet: Soil Moisture Layer 1 failed in NoahMP401_setsoilm_l1")
  call ESMF_FieldGet(sm1Field,localDE=0,farrayPtr=soilm1,rc=status)
  call LIS_verify(status,&
       "ESMF_FieldGet: Soil Moisture Layer 1 failed in NoahMP401_setsoilm_l1")

  nens = LIS_rc%nensem(n)
  n_ens = 0
  n_icepoint = 0
  n_rescaled = 0
  n_cancelled = 0
  n_icepresent = 0

  do i=1,LIS_rc%npatch(n,LIS_rc%lsm_index),nens
     n_ens = n_ens + 1
     t_ctl = i + nens - 1                    ! last member: unperturbed control

     soiltyp = noahmp401_struc(n)%noahmp401(t_ctl)%soiltype
     smc_max = SMCMAX_TABLE(soiltyp)
     smc_wlt = SMCWLT_TABLE(soiltyp)

     ! 1. ice points: large prior soil moisture in any member
     ice_point = .false.
     do t=i,t_ctl
        if(noahmp401_struc(n)%noahmp401(t)%smc(1).gt.smc_max .or. &
             noahmp401_struc(n)%noahmp401(t)%smc(1).gt.0.50) then
           ice_point = .true.
        endif
     enddo
     if(ice_point) then
        n_icepoint = n_icepoint + 1
        do t=i,t_ctl
           soilm1(t) = noahmp401_struc(n)%noahmp401(t)%smc(1)
        enddo
        cycle
     endif

     ! 2. analysis outside [wilting point, porosity]: rescale the spread
     out_of_range   = .false.
     members_differ = .false.
     do t=i,t_ctl
        if(soilm1(t).lt.smc_wlt .or. soilm1(t).gt.smc_max) out_of_range = .true.
        if(soilm1(t).ne.soilm1(t_ctl)) members_differ = .true.
     enddo
     if(out_of_range .and. members_differ) then
        call noahmp401_l1_rescale_spread(nens, soilm1(i:t_ctl), &
             smc_wlt, smc_max, rescale_ok)
        if(rescale_ok) then
           n_rescaled = n_rescaled + 1
        else
           n_cancelled = n_cancelled + 1
           do t=i,t_ctl
              soilm1(t) = noahmp401_struc(n)%noahmp401(t)%smc(1)
           enddo
        endif
     endif

     ! 3. ice in layer 1 of any member: no update
     ice_present = .false.
     do t=i,t_ctl
        if(noahmp401_struc(n)%noahmp401(t)%smc(1).ne. &
             noahmp401_struc(n)%noahmp401(t)%sh2o(1)) ice_present = .true.
     enddo
     if(ice_present) then
        n_icepresent = n_icepresent + 1
        cycle
     endif

     ! 4. write the analysis into layer 1 (total and liquid water)
     do t=i,t_ctl
        delta = soilm1(t) - noahmp401_struc(n)%noahmp401(t)%smc(1)
        noahmp401_struc(n)%noahmp401(t)%smc(1)  = soilm1(t)
        noahmp401_struc(n)%noahmp401(t)%sh2o(1) = &
             noahmp401_struc(n)%noahmp401(t)%sh2o(1) + delta
     enddo
  enddo

  if(n_icepoint + n_rescaled + n_cancelled + n_icepresent .gt. 0) then
     write(LIS_logunit,'(a,i10,a,i8,a,i8,a,i8,a,i8)') &
          '[INFO] NoahMP401_setsoilm_l1: ensembles ', n_ens, &
          '; ice points ', n_icepoint, '; spread rescaled ', n_rescaled, &
          '; update cancelled ', n_cancelled, '; ice present ', n_icepresent
  endif

end subroutine NoahMP401_setsoilm_l1

!BOP
! !ROUTINE: noahmp401_l1_rescale_spread
!  \label{noahmp401_l1_rescale_spread}
!
! !REVISION HISTORY:
! 29 May 2020: Bailing Li; noahmp401_sm_reorderEnsForOutliers (HydroGlobe branch)
! 25 Sep 2026: Ehsan Jalilvand; renamed, logic unchanged
!
! !INTERFACE:
subroutine noahmp401_l1_rescale_spread(nensem, statevec, &
     minvalue, maxvalue, status)

  implicit none
! !ARGUMENTS:
  integer              :: nensem
  real                 :: statevec(nensem)
  real                 :: minvalue, maxvalue
  logical              :: status
!
! !DESCRIPTION:
!  Shrinks the ensemble toward its last (unperturbed) member:
!    x(k) = x(nensem) + (x(k) - x(nensem)) * (valid spread / total spread)
!  where the valid spread is max - min over the members strictly inside
!  (minvalue, maxvalue). Members keep their rank; the result is not
!  guaranteed to lie inside the bounds. status = .false. when no member
!  is valid.
!EOP
  real                 :: minvT, maxvT, minvG, maxvG
  integer              :: k
  real                 :: spread_total, spread_good, spread_ratio

  minvT = 1E10
  maxvT = -1E10
  minvG = 1E10
  maxvG = -1E10
  status = .true.

  do k=1,nensem
     if(statevec(k).lt.minvT) minvT = statevec(k)
     if(statevec(k).gt.maxvT) maxvT = statevec(k)
     if(statevec(k).gt.minvalue.and.statevec(k).lt.maxvalue) then
        if(statevec(k).lt.minvG) minvG = statevec(k)
        if(statevec(k).gt.maxvG) maxvG = statevec(k)
     endif
  enddo

  if(minvG.eq.1E10.and.maxvG.eq.-1E10) then
     ! all members are unphysical
     statevec = minvalue
     status = .false.
  else
     spread_total = (maxvT - minvT)
     spread_good  = (maxvG - minvG)
     spread_ratio = spread_good/spread_total
     do k=1,nensem-1
        statevec(k) = statevec(nensem) + &
             (statevec(k) - statevec(nensem))*spread_ratio
     enddo
  endif

end subroutine noahmp401_l1_rescale_spread
