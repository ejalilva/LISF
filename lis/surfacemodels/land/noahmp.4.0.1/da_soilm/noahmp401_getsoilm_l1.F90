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
! !ROUTINE: NoahMP401_getsoilm_l1
! \label{NoahMP401_getsoilm_l1}
!
! !REVISION HISTORY:
! 27Feb2005: Sujay Kumar; Initial Specification
! 15 Dec 2018: Mahdi Navari; Modified for NoahMP401
! 29 May 2020: Bailing Li; single-layer version (HydroGlobe branch)
! 25 Sep 2026: Ehsan Jalilvand; separate layer-1 routine for NISAR DA,
!              ported from the HydroGlobe branch (update/global-da-combined_r1)
!
! !INTERFACE:
subroutine NoahMP401_getsoilm_l1(n, LSM_State)

! !USES:
  use ESMF
  use LIS_coreMod, only : LIS_rc
  use LIS_logMod,  only : LIS_verify, LIS_logunit, LIS_endrun
  use NoahMP401_lsmMod

  implicit none
! !ARGUMENTS:
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
!
! !DESCRIPTION:
!
!  Copies the layer-1 soil moisture of every ensemble member into the
!  DA state vector. Only layer 1 is in the state: deeper layers respond
!  to the analysis through the model physics.
!
!  The state attributes file must list exactly one variable,
!  "Soil Moisture Layer 1"; the run stops otherwise.
!
!  The arguments are:
!  \begin{description}
!  \item[n] index of the nest \newline
!  \item[LSM\_State] ESMF State container for LSM state variables \newline
!  \end{description}
!EOP
  type(ESMF_Field)       :: sm1Field
  integer                :: t
  integer                :: nitems
  integer                :: status
  real, pointer          :: soilm1(:)

  call ESMF_StateGet(LSM_State, itemCount=nitems, rc=status)
  call LIS_verify(status, &
       'ESMF_StateGet (itemCount) failed in NoahMP401_getsoilm_l1')
  if(nitems.ne.1) then
     write(LIS_logunit,*) '[ERR] Noah-MP.4.0.1 layer-1 soil moisture DA: '// &
          'the state attributes file must list only "Soil Moisture Layer 1"'
     write(LIS_logunit,*) '[ERR] number of state variables found: ', nitems
     call LIS_endrun()
  endif

  call ESMF_StateGet(LSM_State,"Soil Moisture Layer 1",sm1Field,rc=status)
  call LIS_verify(status, &
       'ESMF_StateGet failed for sm1 in NoahMP401_getsoilm_l1')
  call ESMF_FieldGet(sm1Field,localDE=0,farrayPtr=soilm1,rc=status)
  call LIS_verify(status, &
       'ESMF_FieldGet failed for sm1 in NoahMP401_getsoilm_l1')

  do t=1,LIS_rc%npatch(n,LIS_rc%lsm_index)
     soilm1(t) = noahmp401_struc(n)%noahmp401(t)%smc(1)
  enddo

end subroutine NoahMP401_getsoilm_l1
