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
! !ROUTINE: NoahMP401_updatesoilm_l1
!  \label{NoahMP401_updatesoilm_l1}
!
! !REVISION HISTORY:
! 27Feb2005: Sujay Kumar; Initial Specification
! 15 Dec 2018: Mahdi Navari; Modified for NoahMP401
! 29 May 2020: Bailing Li; single-layer version (HydroGlobe branch)
! 25 Sep 2026: Ehsan Jalilvand; separate layer-1 routine for NISAR DA,
!              ported from the HydroGlobe branch (update/global-da-combined_r1)
!
! !INTERFACE:
subroutine NoahMP401_updatesoilm_l1(n, LSM_State, LSM_Incr_State)
! !USES:
  use ESMF
  use LIS_coreMod
  use LIS_logMod
  use NoahMP401_lsmMod

  implicit none
! !ARGUMENTS:
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
  type(ESMF_State)       :: LSM_Incr_State
!
! !DESCRIPTION:
!
!  Adds the analysis increment to the layer-1 soil moisture in the
!  DA state vector (the model itself is updated in NoahMP401_setsoilm_l1).
!
!EOP
  type(ESMF_Field)       :: sm1Field
  type(ESMF_Field)       :: sm1IncrField
  real, pointer          :: soilm1(:)
  real, pointer          :: soilmIncr1(:)
  integer                :: t
  integer                :: status

  call ESMF_StateGet(LSM_State,"Soil Moisture Layer 1",sm1Field,rc=status)
  call LIS_verify(status,&
       "ESMF_StateGet: Soil Moisture Layer 1 failed in NoahMP401_updatesoilm_l1")
  call ESMF_FieldGet(sm1Field,localDE=0,farrayPtr=soilm1,rc=status)
  call LIS_verify(status,&
       "ESMF_FieldGet: Soil Moisture Layer 1 failed in NoahMP401_updatesoilm_l1")

  call ESMF_StateGet(LSM_Incr_State,"Soil Moisture Layer 1",sm1IncrField,rc=status)
  call LIS_verify(status,&
       "ESMF_StateGet: Soil Moisture Layer 1 increment failed in NoahMP401_updatesoilm_l1")
  call ESMF_FieldGet(sm1IncrField,localDE=0,farrayPtr=soilmIncr1,rc=status)
  call LIS_verify(status,&
       "ESMF_FieldGet: Soil Moisture Layer 1 increment failed in NoahMP401_updatesoilm_l1")

  do t=1,LIS_rc%npatch(n,LIS_rc%lsm_index)
     soilm1(t) = soilm1(t) + soilmIncr1(t)
  enddo

end subroutine NoahMP401_updatesoilm_l1
