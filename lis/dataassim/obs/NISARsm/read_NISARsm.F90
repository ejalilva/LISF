!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.5
!
! Copyright (c) 2024 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
#include "LIS_misc.h"
!BOP
! !ROUTINE: read_NISARsm
! \label{read_NISARsm}
!
! !REVISION HISTORY:
!  23 Sep 2026: Ehsan Jalilvand; initial specification (from read_WSFsm)
!
! !INTERFACE:
subroutine read_NISARsm(n, k, OBS_State, OBS_Pert_State)
! !USES:
   use ESMF
   use LIS_mpiMod
   use LIS_coreMod
   use LIS_logMod
   use LIS_timeMgrMod
   use LIS_dataAssimMod
   use LIS_DAobservationsMod
   use LIS_pluginIndices
   use LIS_constantsMod, only : LIS_CONST_PATH_LEN
   use NISARsm_Mod, only: NISARsm_struc, NISARsm_minssdev

   implicit none
! !ARGUMENTS:
   integer, intent(in) :: n
   integer, intent(in) :: k
   type(ESMF_State)    :: OBS_State
   type(ESMF_State)    :: OBS_Pert_State
!
! !DESCRIPTION:
!
!  Reads NISAR L3 SME2 soil moisture granules, rescales the retrievals to
!  the land surface model climatology, and fills the observation state.
!
!  Timing follows read_WSFsm: an hourly alarm reads every granule whose
!  acquisition START time falls in the current hour, and each observation
!  is assimilated at the model time step that contains its start time.
!  Several granules (frames) in the same hour are merged; where they
!  overlap, the granule read last wins.
!
!  Granule names follow the NISAR convention
!    NISAR_L3_PT_SME2_CYL_REL_P_FRM_MODE_POLE_S_YYYYMMDDTHHMMSS_YYYYMMDDTHHMMSS_...h5
!  The search pattern anchors on the source field (A or M) that precedes
!  the start time, so a granule that crosses an hour boundary is read
!  only once.
!
!  The arguments are:
!  \begin{description}
!  \item[n] index of the nest
!  \item[k] index of the data assimilation instance
!  \item[OBS\_State] observations state
!  \item[OBS\_Pert\_State] observation perturbations state
!  \end{description}
!
!EOP
   ! same limits as the LIS SMAP and WSF readers
   real, parameter        :: MAX_SM_VALUE = 0.45, MIN_SM_VALUE = 0.0001
   integer                :: status
   character(len=LIS_CONST_PATH_LEN) :: smobsdir
   character(len=LIS_CONST_PATH_LEN) :: fname
   character(len=LIS_CONST_PATH_LEN) :: list_files
   character(len=LIS_CONST_PATH_LEN) :: base
   logical                :: alarmCheck
   integer                :: t, c, r, jj, ntimes_eff
   real,          pointer :: obsl(:)
   type(ESMF_Field)       :: smfield, pertField
   integer                :: gid(LIS_rc%obs_ngrid(k))
   integer                :: assimflag(LIS_rc%obs_ngrid(k))
   real                   :: obs_unsc(LIS_rc%obs_ngrid(k))
   logical                :: data_update
   logical                :: data_upd_flag(LIS_npes)
   logical                :: data_upd_flag_local
   logical                :: data_upd
   real                   :: sm_current(LIS_rc%obs_lnc(k), LIS_rc%obs_lnr(k))
   real*8                 :: dt
   real                   :: gmt
   integer                :: fnd
   real, allocatable      :: ssdev(:)
   character*8            :: yyyymmdd
   character*2            :: hh
   integer                :: mn, ss, p, ib, ios
   integer                :: cyr, cmo, cda, chr, cmn, css
   integer                :: nyr, nmo, nda, nhr, nmn, nss
   real*8                 :: timenow, time1, time3
   integer                :: doy
   integer                :: ftn, ierr
   integer                :: rc
   integer, external      :: create_filelist ! C function (SMAP_NRTsm)

   external :: read_NISARsm_data
   external :: lsmdaqcobsstate

   call ESMF_AttributeGet(OBS_State, "Data Directory", &
                          smobsdir, rc=status)
   call LIS_verify(status)
   call ESMF_AttributeGet(OBS_State, "Data Update Status", &
                          data_update, rc=status)
   call LIS_verify(status)

   data_upd = .false.
   obs_unsc = LIS_rc%udef

   alarmCheck = LIS_isAlarmRinging(LIS_rc, "NISAR SM read alarm")

   ! time1 = now, time3 = end of the current model time step
   cyr = LIS_rc%yr
   cmo = LIS_rc%mo
   cda = LIS_rc%da
   chr = LIS_rc%hr
   cmn = LIS_rc%mn
   css = LIS_rc%ss
   call LIS_tick(time1,doy,gmt,cyr,cmo,cda,chr,cmn,css,0.0)

   nyr = LIS_rc%yr
   nmo = LIS_rc%mo
   nda = LIS_rc%da
   nhr = LIS_rc%hr
   nmn = LIS_rc%mn
   nss = LIS_rc%ss
   call LIS_tick(time3,doy,gmt,nyr,nmo,nda,nhr,nmn,nss,LIS_rc%ts)

!-------------------------------------------------------------------------
!  Once per hour: read all granules that started in this hour
!-------------------------------------------------------------------------
   if (alarmCheck .or. NISARsm_struc(n)%startMode) then
      NISARsm_struc(n)%startMode = .false.
      NISARsm_struc(n)%smobs = LIS_rc%udef
      NISARsm_struc(n)%smtime = -1.0

      write(yyyymmdd,'(i4.4,2i2.2)') LIS_rc%yr, LIS_rc%mo, LIS_rc%da
      write(hh,'(i2.2)') LIS_rc%hr

      if(LIS_masterproc) then
         list_files = trim(smobsdir)//'/NISAR_*_SME2_*_[AM]_' &
              //trim(yyyymmdd)//'T'//trim(hh)//'????_*.h5'
         write(LIS_logunit,*) '[INFO] Searching for ',trim(list_files)
         rc = create_filelist(trim(list_files)//char(0), &
              "NISAR_filelist.sm.dat"//char(0))
         if (rc .ne. 0) then
            write(LIS_logunit,*) &
                 '[WARN] Problem encountered when searching for NISAR files'
            write(LIS_logunit,*) 'Was searching for ',trim(list_files)
            write(LIS_logunit,*) 'LIS will continue...'
         endif
      end if
#if (defined SPMD)
      call mpi_barrier(lis_mpi_comm,ierr)
#endif

      ftn = LIS_getNextUnitNumber()
      open(ftn,file="./NISAR_filelist.sm.dat",status='old',iostat=ierr)

      do while(ierr.eq.0)
         read(ftn,'(a)',iostat=ierr) fname
         if(ierr.ne.0) then
            exit
         endif

         ! start time = first YYYYMMDDTHH in the file name (not the path)
         ib = index(fname, '/', back=.true.)
         base = fname(ib+1:)
         p = index(base, trim(yyyymmdd)//'T'//trim(hh))
         mn = 0
         ss = 0
         if(p.gt.0) then
            read(base(p+11:p+12),'(i2)',iostat=ios) mn
            if(ios.ne.0) mn = 0
            read(base(p+13:p+14),'(i2)',iostat=ios) ss
            if(ios.ne.0) ss = 0
         endif
         call LIS_tick(timenow,doy,gmt,LIS_rc%yr, LIS_rc%mo, LIS_rc%da, &
              LIS_rc%hr, mn, ss, 0.0)

         write(LIS_logunit,*) '[INFO] reading ',trim(fname)

         call read_NISARsm_data(n, k, fname, timenow)
      enddo
      call LIS_releaseUnitNumber(ftn)

   endif

   call ESMF_StateGet(OBS_State, "Observation01", smfield, &
                      rc=status)
   call LIS_verify(status, 'Error: StateGet Observation01')

   call ESMF_FieldGet(smfield, localDE=0, farrayPtr=obsl, rc=status)
   call LIS_verify(status, 'Error: FieldGet')

!-------------------------------------------------------------------------
!  Select the observations acquired during this model time step.
!  dt is not an absolute value, to avoid assimilating an observation twice.
!-------------------------------------------------------------------------
   fnd = 0
   sm_current = LIS_rc%udef

   do r=1,LIS_rc%obs_lnr(k)
      do c=1,LIS_rc%obs_lnc(k)
         if(LIS_obs_domain(n,k)%gindex(c,r).ne.-1) then
            dt = (NISARsm_struc(n)%smtime(c,r)-time1)
            if(dt.ge.0.and.dt.lt.(time3-time1)) then
               sm_current(c,r) = NISARsm_struc(n)%smobs(c,r)
               obs_unsc(LIS_obs_domain(n,k)%gindex(c,r)) = sm_current(c,r)
               if(sm_current(c,r).ne.LIS_rc%udef) then
                  fnd = 1
               endif
            endif
         endif
      enddo
   enddo

!-------------------------------------------------------------------------
!  Monthly CDF (cdf_read_opt = 1): load the current month when it changes.
!  Every process reads the full-domain slice for that month (see
!  read_CDFdata_month), so the number of bins drives the memory needed.
!-------------------------------------------------------------------------
   if (allocated(NISARsm_struc(n)%model_xrange) .and. &
       NISARsm_struc(n)%cdf_read_opt.eq.1) then
      if (NISARsm_struc(n)%cdf_read_mon.ne.LIS_rc%mo) then
         call LIS_readMeanSigmaData(n, k, &
              NISARsm_struc(n)%ntimes, &
              LIS_rc%obs_ngrid(k), &
              NISARsm_struc(n)%modelcdffile, &
              "SoilMoist", &
              NISARsm_struc(n)%model_mu, &
              NISARsm_struc(n)%model_sigma, &
              LIS_rc%mo)

         call LIS_readMeanSigmaData(n, k, &
              NISARsm_struc(n)%ntimes, &
              LIS_rc%obs_ngrid(k), &
              NISARsm_struc(n)%obscdffile, &
              "SoilMoist", &
              NISARsm_struc(n)%obs_mu, &
              NISARsm_struc(n)%obs_sigma, &
              LIS_rc%mo)

         call LIS_readCDFdata(n, k, &
              NISARsm_struc(n)%nbins, &
              NISARsm_struc(n)%ntimes, &
              LIS_rc%obs_ngrid(k), &
              NISARsm_struc(n)%modelcdffile, &
              "SoilMoist", &
              NISARsm_struc(n)%model_xrange, &
              NISARsm_struc(n)%model_cdf, &
              LIS_rc%mo)

         call LIS_readCDFdata(n, k, &
              NISARsm_struc(n)%nbins, &
              NISARsm_struc(n)%ntimes, &
              LIS_rc%obs_ngrid(k), &
              NISARsm_struc(n)%obscdffile, &
              "SoilMoist", &
              NISARsm_struc(n)%obs_xrange, &
              NISARsm_struc(n)%obs_cdf, &
              LIS_rc%mo)

         NISARsm_struc(n)%cdf_read_mon = LIS_rc%mo
      endif
   endif

   ! arrays hold one month when cdf_read_opt = 1
   if (NISARsm_struc(n)%cdf_read_opt.eq.1) then
      ntimes_eff = 1
   else
      ntimes_eff = NISARsm_struc(n)%ntimes
   endif

!-------------------------------------------------------------------------
!  Transform data to the LSM climatology
!-------------------------------------------------------------------------
   if (LIS_rc%dascaloption(k) .eq. "CDF matching" .and. fnd .ne. 0) then
      call LIS_rescale_with_CDF_matching( &
           n, k, &
           NISARsm_struc(n)%nbins, &
           ntimes_eff, &
           MAX_SM_VALUE, &
           MIN_SM_VALUE, &
           NISARsm_struc(n)%model_xrange, &
           NISARsm_struc(n)%obs_xrange, &
           NISARsm_struc(n)%model_cdf, &
           NISARsm_struc(n)%obs_cdf, &
           sm_current)
   elseif(LIS_rc%dascaloption(k).eq."Linear scaling".and.fnd.ne.0) then
      call LIS_rescale_with_linear_scaling( &
           n, k, &
           NISARsm_struc(n)%nbins, &
           ntimes_eff, &
           NISARsm_struc(n)%obs_xrange, &
           NISARsm_struc(n)%obs_cdf, &
           sm_current)
   elseif(LIS_rc%dascaloption(k).eq."Anomaly scaling".and.fnd.ne.0) then
      call LIS_rescale_with_anomaly( &
           n, k, &
           NISARsm_struc(n)%nbins, &
           ntimes_eff, &
           NISARsm_struc(n)%obs_mu, &
           NISARsm_struc(n)%model_mu, &
           sm_current)
   endif

   obsl = LIS_rc%udef
   do r = 1, LIS_rc%obs_lnr(k)
      do c = 1, LIS_rc%obs_lnc(k)
         if (LIS_obs_domain(n, k)%gindex(c, r) .ne. -1) then
            obsl(LIS_obs_domain(n, k)%gindex(c, r)) = sm_current(c, r)
         endif
      enddo
   enddo
!-------------------------------------------------------------------------
!  Apply LSM based QC and screening of observations
!-------------------------------------------------------------------------
   call lsmdaqcobsstate(trim(LIS_rc%lsm)//"+" &
                        //trim(LIS_NISARsmobsId)//char(0), n, k, OBS_state)

   call LIS_checkForValidObs(n, k, obsl, fnd, sm_current)

   if (fnd .eq. 0) then
      data_upd_flag_local = .false.
   else
      data_upd_flag_local = .true.
   endif

#if (defined SPMD)
   call MPI_ALLGATHER(data_upd_flag_local, 1, &
                      MPI_LOGICAL, data_upd_flag(:), &
                      1, MPI_LOGICAL, LIS_mpi_comm, status)
   data_upd = any(data_upd_flag)
#else
   data_upd = data_upd_flag_local
#endif

   if (data_upd) then

      do t = 1, LIS_rc%obs_ngrid(k)
         gid(t) = t
         if (obsl(t) .ne. -9999.0) then
            assimflag(t) = 1
         else
            assimflag(t) = 0
         endif
      enddo

      call ESMF_AttributeSet(OBS_State, "Data Update Status", &
                             .true., rc=status)
      call LIS_verify(status)

      if (LIS_rc%obs_ngrid(k) .gt. 0) then
         call ESMF_AttributeSet(smField, "Grid Number", &
                                gid, itemCount=LIS_rc%obs_ngrid(k), rc=status)
         call LIS_verify(status)

         call ESMF_AttributeSet(smField, "Assimilation Flag", &
                                assimflag, itemCount=LIS_rc%obs_ngrid(k), rc=status)
         call LIS_verify(status)

         call ESMF_AttributeSet(smfield, "Unscaled Obs", &
                                obs_unsc, itemCount=LIS_rc%obs_ngrid(k), rc=status)
         call LIS_verify(status, 'Error in setting Unscaled Obs attribute')
      endif

      if (LIS_rc%dascaloption(k) .eq. "CDF matching") then
         if (NISARsm_struc(n)%useSsdevScal .eq. 1 .and. &
             trim(LIS_rc%perturb_obs(k)).ne."none") then
            call ESMF_StateGet(OBS_Pert_State, "Observation01", pertfield, &
                               rc=status)
            call LIS_verify(status, 'Error: StateGet Observation01')

            allocate (ssdev(LIS_rc%obs_ngrid(k)))
            ssdev = NISARsm_struc(n)%ssdev_inp

            if (NISARsm_struc(n)%cdf_read_opt .eq. 1) then
               jj = 1
            elseif (NISARsm_struc(n)%ntimes .eq. 1) then
               jj = 1
            else
               jj = LIS_rc%mo
            endif
            do t = 1, LIS_rc%obs_ngrid(k)
               if (NISARsm_struc(n)%obs_sigma(t, jj) .gt. 0) then
                  ssdev(t) = ssdev(t)*NISARsm_struc(n)%model_sigma(t, jj)/ &
                             NISARsm_struc(n)%obs_sigma(t, jj)
                  if (ssdev(t) .lt. NISARsm_minssdev) then
                     ssdev(t) = NISARsm_minssdev
                  endif
               endif
            enddo

            if (LIS_rc%obs_ngrid(k) .gt. 0) then
               call ESMF_AttributeSet(pertField, "Standard Deviation", &
                                      ssdev, itemCount=LIS_rc%obs_ngrid(k), rc=status)
               call LIS_verify(status)
            endif
            deallocate (ssdev)
         endif
      endif
   else
      call ESMF_AttributeSet(OBS_State, "Data Update Status", &
                             .false., rc=status)
      call LIS_verify(status)
   endif

end subroutine read_NISARsm

!BOP
!
! !ROUTINE: read_NISARsm_data
! \label{read_NISARsm_data}
!
! !INTERFACE:
subroutine read_NISARsm_data(n, k, fname, time)
!
! !USES:
#if (defined USE_HDF5)
  use hdf5
#endif
  use LIS_coreMod
  use LIS_logMod
  use NISARsm_Mod, only : NISARsm_struc
  use, intrinsic :: ieee_arithmetic

  implicit none
!
! !INPUT PARAMETERS:
!
  integer                  :: n
  integer                  :: k
  character (len=*)        :: fname
  real*8                   :: time
!
! !DESCRIPTION:
!  Reads one NISAR L3 SME2 granule and merges it into NISARsm_struc(n)%smobs.
!
!  \begin{enumerate}
!  \item latitude and longitude (1-D) come from science/LSAR/SME2/grids;
!    soilMoisture and retrievalQualityFlag from the selected algorithm
!    group (algorithmCandidates/TSR, DSG or PMI, or the parent group for
!    "merged").
!  \item A pixel is kept when its flag is not the fill value, no bit of the
!    configured mask is set, and 0 < soil moisture <= 1.
!  \item The granule is a tile of the global 200 m EASE-Grid 2.0. Its
!    regional grid description (gridDesc(9)=6, 'M200') uses the
!    south-west pixel centre, and rows are stored south to north as
!    map_utils expects. Nearest-neighbour indices are recomputed only
!    when the granule footprint changes.
!  \end{enumerate}
!EOP
#if (defined USE_HDF5)
  character(len=*), parameter :: base_grp = "/science/LSAR/SME2/grids"
  character(len=200)      :: alg_grp
  integer(hid_t)          :: file_id
  integer                 :: nc, nr, mo, mi
  real,      allocatable  :: lat1d(:), lon1d(:)
  real,      allocatable  :: sm2d(:,:)
  integer,   allocatable  :: qf2d(:,:)
  real,      allocatable  :: sm_in(:)
  logical*1, allocatable  :: sm_b(:)
  real,      allocatable  :: smobs_ip(:)
  logical*1, allocatable  :: smobs_b_ip(:)
  real                    :: gd(50)
  real                    :: sm
  integer                 :: qf
  integer                 :: c, r, j, iret, status
  integer                 :: npass, nfill
  logical                 :: ok, north_first

  external :: neighbor_interp_input_withgrid
  external :: neighbor_interp

  if (trim(NISARsm_struc(n)%algorithm) .eq. "merged") then
     alg_grp = base_grp
  else
     alg_grp = base_grp//"/algorithmCandidates/"// &
          trim(NISARsm_struc(n)%algorithm)
  endif

  call h5open_f(status)
  call h5fopen_f(trim(fname), H5F_ACC_RDONLY_F, file_id, status)
  if (status .ne. 0) then
     write(LIS_logunit,*) '[WARN] NISAR: cannot open ', trim(fname), &
          ' (on a parallel file system, set HDF5_USE_FILE_LOCKING=FALSE)'
     call h5close_f(status)
     return
  endif

  ! --- coordinates (parent group) ---
  call read_1d(base_grp//"/latitude", lat1d, nr, ok)
  if (ok) call read_1d(base_grp//"/longitude", lon1d, nc, ok)
  if (.not. ok) then
     call close_file()
     return
  endif

  ! --- retrieval and quality flag (algorithm group) ---
  allocate(sm2d(nc, nr), qf2d(nc, nr))
  call read_2d_real(trim(alg_grp)//"/soilMoisture", sm2d, ok)
  if (ok) call read_2d_int(trim(alg_grp)//"/retrievalQualityFlag", qf2d, ok)
  call close_file()
  if (.not. ok) return

  ! --- orientation checks (spec: rows north to south, columns west to east)
  if (lon1d(1) .ge. lon1d(nc)) then
     write(LIS_logunit,*) '[WARN] NISAR: longitude does not increase ', &
          'with column; skipping ', trim(fname)
     deallocate(lat1d, lon1d, sm2d, qf2d)
     return
  endif
  north_first = (lat1d(1) .gt. lat1d(nr))

  ! --- regional M200 grid description of this granule
  gd = 0
  gd(1)  = 9                     ! EASE-Grid
  gd(2)  = nc
  gd(3)  = nr
  gd(4)  = min(lat1d(1), lat1d(nr))   ! south-west pixel centre
  gd(5)  = lon1d(1)
  gd(7)  = max(lat1d(1), lat1d(nr))   ! north-east pixel centre
  gd(8)  = lon1d(nc)
  gd(9)  = 6                     ! 'M200' (NISAR 200 m)
  gd(10) = 360.0/173520.0        ! used by get_fieldpos
  gd(11) = 0                     ! regional (not global) grid
  gd(20) = 64

  mi = nc*nr
  mo = LIS_rc%obs_lnc(k)*LIS_rc%obs_lnr(k)

  if (.not. NISARsm_struc(n)%gridSet .or. &
      any(gd(1:11) .ne. NISARsm_struc(n)%gridDesci(1:11))) then
     call neighbor_interp_input_withgrid(gd, &
          LIS_rc%obs_gridDesc(k,:), mo, &
          NISARsm_struc(n)%rlat, NISARsm_struc(n)%rlon, &
          NISARsm_struc(n)%n11)
     NISARsm_struc(n)%gridDesci = gd
     NISARsm_struc(n)%gridSet   = .true.
     write(LIS_logunit,'(a,i6,a,i6,a,2f10.4)') &
          ' [INFO] NISAR granule grid ', nc, ' x ', nr, &
          ' (cols x rows), SW pixel centre ', gd(4), gd(5)
  endif

  ! --- QC and flatten to the south-to-north order used by map_utils
  allocate(sm_in(mi), sm_b(mi))
  sm_in = LIS_rc%udef
  sm_b  = .false.
  npass = 0
  do r = 1, nr
     if (north_first) then
        j = nr - r + 1
     else
        j = r
     endif
     do c = 1, nc
        sm = sm2d(c, r)
        qf = qf2d(c, r)
        if (qf .eq. -9999) cycle
        if (iand(qf, NISARsm_struc(n)%qcmask) .ne. 0) cycle
        if (ieee_is_nan(sm)) cycle
        if (sm .le. 0.0 .or. sm .gt. 1.0) cycle
        sm_in(c + (j-1)*nc) = sm
        sm_b(c + (j-1)*nc)  = .true.
        npass = npass + 1
     enddo
  enddo
  deallocate(lat1d, lon1d, sm2d, qf2d)

  ! --- nearest neighbour to the local LIS observation grid
  allocate(smobs_ip(mo), smobs_b_ip(mo))
  call neighbor_interp(LIS_rc%obs_gridDesc(k,:), sm_b, sm_in, &
       smobs_b_ip, smobs_ip, mi, mo, &
       NISARsm_struc(n)%rlat, NISARsm_struc(n)%rlon, &
       NISARsm_struc(n)%n11, LIS_rc%udef, iret)

  nfill = 0
  do r = 1, LIS_rc%obs_lnr(k)
     do c = 1, LIS_rc%obs_lnc(k)
        if (smobs_b_ip(c+(r-1)*LIS_rc%obs_lnc(k)) .and. &
            smobs_ip(c+(r-1)*LIS_rc%obs_lnc(k)) .ne. LIS_rc%udef) then
           NISARsm_struc(n)%smobs(c,r)  = smobs_ip(c+(r-1)*LIS_rc%obs_lnc(k))
           NISARsm_struc(n)%smtime(c,r) = time
           nfill = nfill + 1
        endif
     enddo
  enddo
  write(LIS_logunit,'(a,i9,a,i9,a,i9,a)') ' [INFO] NISAR: ', npass, &
       ' of ', mi, ' granule pixels passed QC; ', nfill, &
       ' local LIS cells filled'

  deallocate(sm_in, sm_b, smobs_ip, smobs_b_ip)

contains

  subroutine close_file()
    integer :: st
    call h5fclose_f(file_id, st)
    call h5close_f(st)
  end subroutine close_file

  subroutine read_1d(path, arr, nlen, okay)
    character(len=*), intent(in)    :: path
    real, allocatable, intent(out)  :: arr(:)
    integer, intent(out)            :: nlen
    logical, intent(out)            :: okay
    integer(hid_t)   :: dset_id, space_id
    integer(hsize_t) :: dims(1), maxdims(1)
    integer          :: st

    okay = .false.
    nlen = 0
    call h5dopen_f(file_id, path, dset_id, st)
    if (st .ne. 0) then
       write(LIS_logunit,*) '[WARN] NISAR: cannot open ', path, &
            ' in ', trim(fname)
       return
    endif
    call h5dget_space_f(dset_id, space_id, st)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, st)
    call h5sclose_f(space_id, st)
    nlen = int(dims(1))
    allocate(arr(nlen))
    call h5dread_f(dset_id, H5T_NATIVE_REAL, arr, dims, st)
    call h5dclose_f(dset_id, st)
    if (st .ne. 0) then
       write(LIS_logunit,*) '[WARN] NISAR: cannot read ', path
       return
    endif
    okay = .true.
  end subroutine read_1d

  subroutine read_2d_real(path, arr, okay)
    character(len=*), intent(in) :: path
    real,    intent(inout)       :: arr(:,:)
    logical, intent(out)         :: okay
    integer(hid_t)   :: dset_id, space_id
    integer(hsize_t) :: dims(2), maxdims(2)
    integer          :: st

    okay = .false.
    call h5dopen_f(file_id, path, dset_id, st)
    if (st .ne. 0) then
       write(LIS_logunit,*) '[WARN] NISAR: cannot open ', path, &
            ' in ', trim(fname)
       return
    endif
    call h5dget_space_f(dset_id, space_id, st)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, st)
    call h5sclose_f(space_id, st)
    ! the Fortran API reports dimensions fastest-first: (columns, rows)
    if (dims(1) .ne. size(arr,1) .or. dims(2) .ne. size(arr,2)) then
       write(LIS_logunit,*) '[WARN] NISAR: unexpected shape of ', path, &
            int(dims)
       call h5dclose_f(dset_id, st)
       return
    endif
    call h5dread_f(dset_id, H5T_NATIVE_REAL, arr, dims, st)
    call h5dclose_f(dset_id, st)
    if (st .ne. 0) then
       write(LIS_logunit,*) '[WARN] NISAR: cannot read ', path
       return
    endif
    okay = .true.
  end subroutine read_2d_real

  subroutine read_2d_int(path, arr, okay)
    character(len=*), intent(in) :: path
    integer, intent(inout)       :: arr(:,:)
    logical, intent(out)         :: okay
    integer(hid_t)   :: dset_id, space_id
    integer(hsize_t) :: dims(2), maxdims(2)
    integer          :: st

    okay = .false.
    call h5dopen_f(file_id, path, dset_id, st)
    if (st .ne. 0) then
       write(LIS_logunit,*) '[WARN] NISAR: cannot open ', path, &
            ' in ', trim(fname)
       return
    endif
    call h5dget_space_f(dset_id, space_id, st)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, st)
    call h5sclose_f(space_id, st)
    if (dims(1) .ne. size(arr,1) .or. dims(2) .ne. size(arr,2)) then
       write(LIS_logunit,*) '[WARN] NISAR: unexpected shape of ', path, &
            int(dims)
       call h5dclose_f(dset_id, st)
       return
    endif
    ! stored as int16; HDF5 converts to the native integer type
    call h5dread_f(dset_id, H5T_NATIVE_INTEGER, arr, dims, st)
    call h5dclose_f(dset_id, st)
    if (st .ne. 0) then
       write(LIS_logunit,*) '[WARN] NISAR: cannot read ', path
       return
    endif
    okay = .true.
  end subroutine read_2d_int

#else
  write(LIS_logunit,*) '[ERR] NISAR soil moisture reader requires HDF5.'
  write(LIS_logunit,*) '[ERR] Reconfigure LIS with HDF5 support.'
  call LIS_endrun()
#endif

end subroutine read_NISARsm_data
