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
!
! !MODULE: NISARsm_Mod
!
! !DESCRIPTION:
!   This module contains interfaces and subroutines to handle the NISAR
!   L3 SME2 soil moisture retrievals (200 m, EASE-Grid 2.0).
!
!   The structure follows WSFsm_Mod. Differences:
!   \begin{itemize}
!   \item The granule grid is not fixed. Each granule is a tile of the
!     global 200 m EASE-Grid 2.0 ('M200', gridDesc(9)=6), so the grid
!     description and the nearest-neighbour indices are built from each
!     granule's coordinates in read\_NISARsm\_data and cached until the
!     granule footprint changes.
!   \item The retrieval algorithm (TSR, DSG, PMI, or the merged product) and
!     the retrievalQualityFlag bits that reject a pixel are lis.config
!     options.
!   \end{itemize}
!
! !REVISION HISTORY:
!  23 Sep 2026: Ehsan Jalilvand; initial specification (from WSFsm_Mod)
!
module NISARsm_Mod
! !USES:
  use ESMF
  use map_utils
  use LIS_constantsMod, only : LIS_CONST_PATH_LEN

  implicit none

  PRIVATE

!-----------------------------------------------------------------------------
! !PUBLIC MEMBER FUNCTIONS:
!-----------------------------------------------------------------------------
  public :: NISARsm_setup
!-----------------------------------------------------------------------------
! !PUBLIC TYPES:
!-----------------------------------------------------------------------------
  public :: NISARsm_struc
!-----------------------------------------------------------------------------
! !PUBLIC PARAMETERS:
!-----------------------------------------------------------------------------
  ! floor of the scaled observation error (useSsdevScal = 1)
  real, parameter, public :: NISARsm_minssdev = 0.05
!EOP
  type, public :: NISARsm_dec

     integer                    :: useSsdevScal
     logical                    :: startMode
     real,     allocatable      :: smobs(:,:)    ! obs on the LIS obs grid
     real*8,   allocatable      :: smtime(:,:)   ! acquisition time of smobs
     real                       :: ssdev_inp

     ! retrieval selection and QC
     character(len=20)          :: algorithm     ! TSR | DSG | PMI | merged
     integer                    :: qcmask        ! retrievalQualityFlag bits
                                                 ! that reject a pixel

     ! granule grid (M200 EASE-Grid 2.0, regional mode) and the cached
     ! nearest-neighbour indices for the current granule footprint
     real                       :: gridDesci(50)
     logical                    :: gridSet
     real,    allocatable       :: rlat(:)
     real,    allocatable       :: rlon(:)
     integer, allocatable       :: n11(:)

     ! CDF matching
     real,    allocatable       :: model_xrange(:,:,:)
     real,    allocatable       :: obs_xrange(:,:,:)
     real,    allocatable       :: model_cdf(:,:,:)
     real,    allocatable       :: obs_cdf(:,:,:)
     real,    allocatable       :: model_mu(:,:)
     real,    allocatable       :: obs_mu(:,:)
     real,    allocatable       :: model_sigma(:,:)
     real,    allocatable       :: obs_sigma(:,:)

     integer                    :: nbins
     integer                    :: ntimes
     integer                    :: cdf_read_mon  ! month currently in memory
                                                 ! (cdf_read_opt=1; 0 = none)
     integer                    :: cdf_read_opt  ! 0: read all months at once
                                                 ! 1: read only the current month
     character(len=LIS_CONST_PATH_LEN) :: modelcdffile
     character(len=LIS_CONST_PATH_LEN) :: obscdffile

  end type NISARsm_dec

  type(NISARsm_dec), allocatable :: NISARsm_struc(:)

contains

!BOP
!
! !ROUTINE: NISARsm_setup
! \label{NISARsm_setup}
!
! !INTERFACE:
  subroutine NISARsm_setup(k, OBS_State, OBS_Pert_State)
! !USES:
    use LIS_coreMod
    use LIS_timeMgrMod
    use LIS_historyMod
    use LIS_dataAssimMod
    use LIS_perturbMod
    use LIS_DAobservationsMod
    use LIS_logmod

    implicit none

! !ARGUMENTS:
    integer                ::  k
    type(ESMF_State)       ::  OBS_State(LIS_rc%nnest)
    type(ESMF_State)       ::  OBS_Pert_State(LIS_rc%nnest)
!
! !DESCRIPTION:
!
!   This routine completes the runtime initializations and creation of the
!   data structures required for handling NISAR soil moisture data.
!
!   The arguments are:
!   \begin{description}
!    \item[OBS\_State]   observation state
!    \item[OBS\_Pert\_State] observation perturbations state
!   \end{description}
!EOP
    integer                           ::  n, i, t, jj
    integer                           ::  ftn
    integer                           ::  status
    type(ESMF_Field)                  ::  obsField(LIS_rc%nnest)
    type(ESMF_ArraySpec)              ::  intarrspec, realarrspec
    type(ESMF_Field)                  ::  pertField(LIS_rc%nnest)
    type(ESMF_ArraySpec)              ::  pertArrSpec
    character(len=LIS_CONST_PATH_LEN) ::  smobsdir
    character*100                     ::  temp
    character*1                       ::  vid(2)
    character*40, allocatable         ::  vname(:)
    real        , allocatable         ::  varmin(:)
    real        , allocatable         ::  varmax(:)
    type(pert_dec_type)               ::  obs_pert
    real, pointer                     ::  obs_temp(:,:)
    real, allocatable                 ::  ssdev(:)
    integer                           ::  ngrid

    allocate(NISARsm_struc(LIS_rc%nnest))

    call ESMF_ArraySpecSet(intarrspec,rank=1,typekind=ESMF_TYPEKIND_I4,&
         rc=status)
    call LIS_verify(status)

    call ESMF_ArraySpecSet(realarrspec,rank=1,typekind=ESMF_TYPEKIND_R4,&
         rc=status)
    call LIS_verify(status)

    call ESMF_ArraySpecSet(pertArrSpec,rank=2,typekind=ESMF_TYPEKIND_R4,&
         rc=status)
    call LIS_verify(status)

!----------------------------------------------------------------------------
!   lis.config entries
!----------------------------------------------------------------------------
    call ESMF_ConfigFindLabel(LIS_config, &
         "NISAR soil moisture data directory:", rc=status)
    do n=1,LIS_rc%nnest
       call ESMF_ConfigGetAttribute(LIS_config,smobsdir,rc=status)
       call LIS_verify(status, &
            'NISAR soil moisture data directory: is missing')

       call ESMF_AttributeSet(OBS_State(n),"Data Directory",&
            smobsdir, rc=status)
       call LIS_verify(status)
    enddo

    ! TSR, DSG or PMI: science/LSAR/SME2/grids/algorithmCandidates/<name>
    ! merged         : science/LSAR/SME2/grids
    call ESMF_ConfigFindLabel(LIS_config, &
         "NISAR soil moisture algorithm:", rc=status)
    do n=1,LIS_rc%nnest
       call ESMF_ConfigGetAttribute(LIS_config, &
            NISARsm_struc(n)%algorithm, rc=status)
       call LIS_verify(status, 'NISAR soil moisture algorithm: is missing')
       if(trim(NISARsm_struc(n)%algorithm).ne."TSR" .and. &
          trim(NISARsm_struc(n)%algorithm).ne."DSG" .and. &
          trim(NISARsm_struc(n)%algorithm).ne."PMI" .and. &
          trim(NISARsm_struc(n)%algorithm).ne."merged") then
          write(LIS_logunit,*) '[ERR] NISAR soil moisture algorithm: ', &
               trim(NISARsm_struc(n)%algorithm), ' is not supported.'
          write(LIS_logunit,*) '[ERR] Use TSR, DSG, PMI or merged.'
          call LIS_endrun()
       endif
    enddo

    ! retrievalQualityFlag (JPL D-107677 Rev C): a set bit means an anomaly.
    ! bit 0 retrieval not recommended, 1 not attempted, 2 not successful,
    ! 3 soil moisture outside 0.02-0.60, 4-7 sigma0 HH/HV/VV/VH anomaly.
    ! A pixel is rejected when iand(flag, mask) /= 0; e.g. mask 15 = bits 0-3.
    call ESMF_ConfigFindLabel(LIS_config, &
         "NISAR soil moisture quality flag mask:", rc=status)
    do n=1,LIS_rc%nnest
       call ESMF_ConfigGetAttribute(LIS_config, &
            NISARsm_struc(n)%qcmask, rc=status)
       call LIS_verify(status, &
            'NISAR soil moisture quality flag mask: is missing')
    enddo

    call ESMF_ConfigFindLabel(LIS_config, &
         "NISAR soil moisture use scaled standard deviation model:", &
         rc=status)
    do n=1,LIS_rc%nnest
       call ESMF_ConfigGetAttribute(LIS_config, &
            NISARsm_struc(n)%useSsdevScal, rc=status)
       call LIS_verify(status, &
            'NISAR soil moisture use scaled standard deviation model: is missing')
    enddo

    do n=1,LIS_rc%nnest
       NISARsm_struc(n)%modelcdffile = "none"
       NISARsm_struc(n)%obscdffile   = "none"
       NISARsm_struc(n)%nbins        = 0
       NISARsm_struc(n)%ntimes       = 1
       NISARsm_struc(n)%cdf_read_opt = 0
       NISARsm_struc(n)%cdf_read_mon = 0
    enddo

    if(LIS_rc%dascaloption(k).ne."none") then
       call ESMF_ConfigFindLabel(LIS_config,"NISAR model CDF file:",&
            rc=status)
       do n=1,LIS_rc%nnest
          call ESMF_ConfigGetAttribute(LIS_config, &
               NISARsm_struc(n)%modelcdffile, rc=status)
          call LIS_verify(status, 'NISAR model CDF file: not defined')
       enddo

       call ESMF_ConfigFindLabel(LIS_config,"NISAR observation CDF file:",&
            rc=status)
       do n=1,LIS_rc%nnest
          call ESMF_ConfigGetAttribute(LIS_config, &
               NISARsm_struc(n)%obscdffile, rc=status)
          call LIS_verify(status, 'NISAR observation CDF file: not defined')
       enddo

       call ESMF_ConfigFindLabel(LIS_config, &
            "NISAR soil moisture number of bins in the CDF:", rc=status)
       do n=1,LIS_rc%nnest
          call ESMF_ConfigGetAttribute(LIS_config, &
               NISARsm_struc(n)%nbins, rc=status)
          call LIS_verify(status, &
               "NISAR soil moisture number of bins in the CDF: not defined")
       enddo

       ! 0: read CDF for all months at startup
       ! 1: read CDF for the current month only (recommended at 200 m)
       call ESMF_ConfigFindLabel(LIS_config, "NISAR CDF read option:", &
            rc=status)
       do n=1,LIS_rc%nnest
          call ESMF_ConfigGetAttribute(LIS_config, &
               NISARsm_struc(n)%cdf_read_opt, rc=status)
          call LIS_verify(status, "NISAR CDF read option: not defined")
       enddo
    endif

    do n=1,LIS_rc%nnest
       call ESMF_AttributeSet(OBS_State(n),"Data Update Status",&
            .false., rc=status)
       call LIS_verify(status)

       call ESMF_AttributeSet(OBS_State(n),"Data Update Time",&
            -99.0, rc=status)
       call LIS_verify(status)

       call ESMF_AttributeSet(OBS_State(n),"Data Assimilate Status",&
            .false., rc=status)
       call LIS_verify(status)

       call ESMF_AttributeSet(OBS_State(n),"Number Of Observations",&
            LIS_rc%obs_ngrid(k),rc=status)
       call LIS_verify(status)
    enddo

    write(LIS_logunit,*)&
         '[INFO] read NISAR soil moisture data specifications'

!----------------------------------------------------------------------------
!   Create the array containers that will contain the observations and
!   the perturbations. NISAR observations are in the grid space. Since
!   there is only one layer being assimilated, the array size is
!   LIS_rc%obs_ngrid(k).
!----------------------------------------------------------------------------
    do n=1,LIS_rc%nnest

       write(unit=temp,fmt='(i2.2)') 1
       read(unit=temp,fmt='(2a1)') vid

       obsField(n) = ESMF_FieldCreate(arrayspec=realarrspec,&
            grid=LIS_obsvecGrid(n,k),&
            name="Observation"//vid(1)//vid(2),rc=status)
       call LIS_verify(status)

!Perturbations State
       write(LIS_logunit,*) '[INFO] Opening attributes for observations ',&
            trim(LIS_rc%obsattribfile(k))
       ftn = LIS_getNextUnitNumber()
       open(ftn,file=trim(LIS_rc%obsattribfile(k)),status='old')
       read(ftn,*)
       read(ftn,*) LIS_rc%nobtypes(k)
       read(ftn,*)

       allocate(vname(LIS_rc%nobtypes(k)))
       allocate(varmax(LIS_rc%nobtypes(k)))
       allocate(varmin(LIS_rc%nobtypes(k)))

       do i=1,LIS_rc%nobtypes(k)
          read(ftn,fmt='(a40)') vname(i)
          read(ftn,*) varmin(i),varmax(i)
          write(LIS_logunit,*) '[INFO] ',vname(i),varmin(i),varmax(i)
       enddo
       call LIS_releaseUnitNumber(ftn)

       allocate(ssdev(LIS_rc%obs_ngrid(k)))

       NISARsm_struc(n)%ssdev_inp = 0.0

       if(trim(LIS_rc%perturb_obs(k)).ne."none") then
          if(allocated(obs_pert%vname)) then
             deallocate(obs_pert%vname, obs_pert%perttype, obs_pert%ssdev, &
                  obs_pert%stdmax, obs_pert%zeromean, obs_pert%tcorr, &
                  obs_pert%xcorr, obs_pert%ycorr, obs_pert%ccorr)
          endif
          allocate(obs_pert%vname(1))
          allocate(obs_pert%perttype(1))
          allocate(obs_pert%ssdev(1))
          allocate(obs_pert%stdmax(1))
          allocate(obs_pert%zeromean(1))
          allocate(obs_pert%tcorr(1))
          allocate(obs_pert%xcorr(1))
          allocate(obs_pert%ycorr(1))
          allocate(obs_pert%ccorr(1,1))

          call LIS_readPertAttributes(1,LIS_rc%obspertAttribfile(k),&
               obs_pert)

! Set obs err to be uniform (will be rescaled later for each grid point).
          ssdev = obs_pert%ssdev(1)
          NISARsm_struc(n)%ssdev_inp = obs_pert%ssdev(1)

          pertField(n) = ESMF_FieldCreate(arrayspec=pertArrSpec,&
               grid=LIS_obsensOnGrid(n,k),name="Observation"//vid(1)//vid(2),&
               rc=status)
          call LIS_verify(status)

! initializing the perturbations to be zero
          call ESMF_FieldGet(pertField(n),localDE=0,farrayPtr=obs_temp,&
               rc=status)
          call LIS_verify(status)
          obs_temp(:,:) = 0

          call ESMF_AttributeSet(pertField(n),"Perturbation Type",&
               obs_pert%perttype(1), rc=status)
          call LIS_verify(status)

          if(LIS_rc%obs_ngrid(k).gt.0) then
             call ESMF_AttributeSet(pertField(n),"Standard Deviation",&
                  ssdev,itemCount=LIS_rc%obs_ngrid(k),rc=status)
             call LIS_verify(status)
          endif

          call ESMF_AttributeSet(pertField(n),"Std Normal Max",&
               obs_pert%stdmax(1), rc=status)
          call LIS_verify(status)

          call ESMF_AttributeSet(pertField(n),"Ensure Zero Mean",&
               obs_pert%zeromean(1),rc=status)
          call LIS_verify(status)

          call ESMF_AttributeSet(pertField(n),"Temporal Correlation Scale",&
               obs_pert%tcorr(1),rc=status)
          call LIS_verify(status)

          call ESMF_AttributeSet(pertField(n),"X Correlation Scale",&
               obs_pert%xcorr(1),rc=status)

          call ESMF_AttributeSet(pertField(n),"Y Correlation Scale",&
               obs_pert%ycorr(1),rc=status)

          call ESMF_AttributeSet(pertField(n),"Cross Correlation Strength",&
               obs_pert%ccorr(1,:),itemCount=1,rc=status)

       else
          write(LIS_logunit,*) '[WARN] NISAR soil moisture: observation ', &
               'perturbation algorithm is "none".'
          write(LIS_logunit,*) '[WARN] The EnKF takes the observation ', &
               'error from the observation perturbation settings.'
       endif

       deallocate(vname)
       deallocate(varmax)
       deallocate(varmin)
       deallocate(ssdev)

    enddo
    write(LIS_logunit,*) &
         '[INFO] Created the States to hold the NISAR observations data'

!----------------------------------------------------------------------------
!   Observation buffers on the local LIS observation grid. The granule grid
!   and the interpolation indices are set when the first granule is read.
!----------------------------------------------------------------------------
    do n=1,LIS_rc%nnest
       allocate(NISARsm_struc(n)%smobs(LIS_rc%obs_lnc(k),LIS_rc%obs_lnr(k)))
       allocate(NISARsm_struc(n)%smtime(LIS_rc%obs_lnc(k),LIS_rc%obs_lnr(k)))
       NISARsm_struc(n)%smobs  = LIS_rc%udef
       NISARsm_struc(n)%smtime = -1

       allocate(NISARsm_struc(n)%rlat(LIS_rc%obs_lnc(k)*LIS_rc%obs_lnr(k)))
       allocate(NISARsm_struc(n)%rlon(LIS_rc%obs_lnc(k)*LIS_rc%obs_lnr(k)))
       allocate(NISARsm_struc(n)%n11(LIS_rc%obs_lnc(k)*LIS_rc%obs_lnr(k)))
       NISARsm_struc(n)%gridDesci = 0
       NISARsm_struc(n)%gridSet   = .false.
    enddo

!----------------------------------------------------------------------------
!   CDF arrays. With cdf_read_opt = 1 only one month is held in memory and
!   the reader loads the current month when the month changes.
!----------------------------------------------------------------------------
    do n=1,LIS_rc%nnest
       allocate(ssdev(LIS_rc%obs_ngrid(k)))
       ssdev = NISARsm_struc(n)%ssdev_inp

       if(LIS_rc%dascaloption(k).eq."CDF matching" .or. &
               LIS_rc%dascaloption(k).eq."Linear scaling" .or. &
               LIS_rc%dascaloption(k).eq."Anomaly scaling") then

          call LIS_getCDFattributes(k,NISARsm_struc(n)%modelcdffile,&
               NISARsm_struc(n)%ntimes,ngrid)

          ! a single-time CDF has no months to page through
          if(NISARsm_struc(n)%ntimes.eq.1) then
             NISARsm_struc(n)%cdf_read_opt = 0
          endif

          if (NISARsm_struc(n)%cdf_read_opt.eq.0) then
             jj = NISARsm_struc(n)%ntimes
          else
             jj = 1
          endif

          allocate(NISARsm_struc(n)%model_xrange(&
               LIS_rc%obs_ngrid(k), jj, NISARsm_struc(n)%nbins))
          allocate(NISARsm_struc(n)%obs_xrange(&
               LIS_rc%obs_ngrid(k), jj, NISARsm_struc(n)%nbins))
          allocate(NISARsm_struc(n)%model_cdf(&
               LIS_rc%obs_ngrid(k), jj, NISARsm_struc(n)%nbins))
          allocate(NISARsm_struc(n)%obs_cdf(&
               LIS_rc%obs_ngrid(k), jj, NISARsm_struc(n)%nbins))
          allocate(NISARsm_struc(n)%model_mu(LIS_rc%obs_ngrid(k),jj))
          allocate(NISARsm_struc(n)%model_sigma(LIS_rc%obs_ngrid(k),jj))
          allocate(NISARsm_struc(n)%obs_mu(LIS_rc%obs_ngrid(k),jj))
          allocate(NISARsm_struc(n)%obs_sigma(LIS_rc%obs_ngrid(k),jj))

!----------------------------------------------------------------------------
! Read the model and observation CDF data (all months at once)
!----------------------------------------------------------------------------
          if (NISARsm_struc(n)%cdf_read_opt.eq.0) then
             call LIS_readMeanSigmaData(n,k,&
                  NISARsm_struc(n)%ntimes,&
                  LIS_rc%obs_ngrid(k), &
                  NISARsm_struc(n)%modelcdffile, &
                  "SoilMoist",&
                  NISARsm_struc(n)%model_mu,&
                  NISARsm_struc(n)%model_sigma)

             call LIS_readMeanSigmaData(n,k,&
                  NISARsm_struc(n)%ntimes,&
                  LIS_rc%obs_ngrid(k), &
                  NISARsm_struc(n)%obscdffile, &
                  "SoilMoist",&
                  NISARsm_struc(n)%obs_mu,&
                  NISARsm_struc(n)%obs_sigma)

             call LIS_readCDFdata(n,k,&
                  NISARsm_struc(n)%nbins,&
                  NISARsm_struc(n)%ntimes,&
                  LIS_rc%obs_ngrid(k), &
                  NISARsm_struc(n)%modelcdffile, &
                  "SoilMoist",&
                  NISARsm_struc(n)%model_xrange,&
                  NISARsm_struc(n)%model_cdf)

             call LIS_readCDFdata(n,k,&
                  NISARsm_struc(n)%nbins,&
                  NISARsm_struc(n)%ntimes,&
                  LIS_rc%obs_ngrid(k), &
                  NISARsm_struc(n)%obscdffile, &
                  "SoilMoist",&
                  NISARsm_struc(n)%obs_xrange,&
                  NISARsm_struc(n)%obs_cdf)

             if(NISARsm_struc(n)%useSsdevScal.eq.1 .and. &
                  trim(LIS_rc%perturb_obs(k)).ne."none") then
                if(NISARsm_struc(n)%ntimes.eq.1) then
                   jj = 1
                else
                   jj = LIS_rc%mo
                endif
                do t=1,LIS_rc%obs_ngrid(k)
                   if(NISARsm_struc(n)%obs_sigma(t,jj).gt.0) then
                      ssdev(t) = ssdev(t)*NISARsm_struc(n)%model_sigma(t,jj)/&
                           NISARsm_struc(n)%obs_sigma(t,jj)
                      if(ssdev(t).lt.NISARsm_minssdev) then
                         ssdev(t) = NISARsm_minssdev
                      endif
                   endif
                enddo
             endif
          endif
       endif

       if(trim(LIS_rc%perturb_obs(k)).ne."none" .and. &
            LIS_rc%obs_ngrid(k).gt.0) then
          call ESMF_AttributeSet(pertField(n),"Standard Deviation",&
               ssdev,itemCount=LIS_rc%obs_ngrid(k),rc=status)
          call LIS_verify(status)
       endif

       deallocate(ssdev)
    enddo

    ! hourly: granules are assigned to the model time step that contains
    ! their acquisition start time
    call LIS_registerAlarm("NISAR SM read alarm", 3600.0, 3600.0)

    do n=1,LIS_rc%nnest
       NISARsm_struc(n)%startMode = .true.

       call ESMF_StateAdd(OBS_State(n),(/obsField(n)/),rc=status)
       call LIS_verify(status)

       if(trim(LIS_rc%perturb_obs(k)).ne."none") then
          call ESMF_StateAdd(OBS_Pert_State(n),(/pertField(n)/),rc=status)
          call LIS_verify(status)
       endif
    enddo

    write(LIS_logunit,*) '[INFO] NISAR soil moisture setup complete: ', &
         'algorithm ', trim(NISARsm_struc(1)%algorithm), &
         ', quality flag mask ', NISARsm_struc(1)%qcmask

  end subroutine NISARsm_setup
end module NISARsm_Mod
