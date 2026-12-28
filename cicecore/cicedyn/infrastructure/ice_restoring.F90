!=======================================================================
!
! Reads and applies restoring data and external boundary conditions
! This handles both the interior restoring and ability to set external
!   boundary conditions as two separate features.
! The interior restoring is on if restore_ice is true and restore_flds is
!   not set to 'none' or ''.  Interior restoring is only done on interior gridcells
! The boundary conditions are on if setboundary_ice is true and 
!   setboundary_flds is not set to 'none' or ''.  setboundary if only done
!   on the outer halo.
!
! The restoring data and boundary condition share a lot of the infrastructure.
! They both specify the type of data to set, read and interpolate data as needed,
! and apply those data to the interior or boundary as needed.  The boundary
! conditions are specified whereas the restoring data has a mask and
! restoring timescale applied via the mask_restore and fval_restore arrays.  
! The interior restoring is specified by the restore_mask, restore_width, and 
! restore_timescale namelist inputs.
!
! A few basic options are supported for reading restoring data through the
! restore_data namelist inputa and the subroutine ice_restore_getdata.
! Users are encouraged to implement custom data reading to handle various
! file formats, fields, and possible spatial or temporal interpolation.
!
! The basic outline of both the setboundary and restore features are as follow
! During initialization
!    - call ice_restoring_init
!      - calls ice_restoring_setup('restore')     ! converts namelist to module data
!      - calls ice_restoring_setup('setboundary') ! and allocates arrays
!      - initializes masks and fval arrays
! During the timestep
!    - call ice_restoring_getdata    ! once per timestep
!      - reads, sets, and interpolates the external data to the timestep as needed
!        for both setboundary and restore in preparation for the timestep
!    - call ice_restoring_interior(fields)
!      - this should be called once per timestep per field
!      - calls ice_restoring_tocategory to split fields into categories if needed
!      - calls ice_restoring_restorecells for interior restoring
!    - call ice_restoring_setboundary(fields)
!      - this can be called as often as needed, sets outer halo values
!      - calls ice_restoring_tocategory to split fields into categories if needed
!      - calls ice_restoring_restorecells to set halo
!
! authors: T. Craig

   module ice_restoring

      use ice_kinds_mod
      use ice_blocks, only: block, get_block, nx_block, ny_block, nghost, &
          nblocks_x, nblocks_y, &
          ew_boundary_type, ns_boundary_type
      use ice_calendar, only: dt, myear, mmonth, mday, msec, calendar_date2time, lower_case
      use ice_communicate, only: my_task, master_task
      use ice_constants, only: c0, c1, c2, p2, p5, c4
      use ice_domain_size, only: nx_global, ny_global, ncat, max_blocks, &
          nilyr, nslyr, nfsd, n_iso, n_aero
      use ice_domain, only: nblocks, blocks_ice, num_setboundary_files, &
          max_setboundary_flds, num_setboundary_flds, setboundary_ice, &
          setboundary_data, setboundary_flds, setboundary_files, setboundary_cycling, &
          setboundary_startdate, setboundary_stopdate
      use ice_exit, only: abort_ice
      use ice_fileunits, only: nu_diag
      use icepack_intfc, only: icepack_warnings_flush, icepack_warnings_aborted
      use icepack_intfc, only: icepack_query_parameters, &
          icepack_query_tracer_sizes, icepack_query_tracer_flags, &
          icepack_query_tracer_indices
      use ice_state, only: aice, vice, vsno, trcr, uvel, vvel, &
          aicen, vicen, vsnon, trcrn
      use ice_timers, only: ice_timer_start, ice_timer_stop, timer_restore
      use ice_read_write, only: ice_read_nc, ice_open_nc, ice_close_nc, ice_check_nc
      use ice_broadcast, only: broadcast_scalar, broadcast_array

      implicit none
      private
      public :: ice_restoring_init, ice_restoring_getdata, &
                ice_restoring_interior, ice_restoring_setboundary

      integer (kind=int_kind), parameter, public :: &
         max_restore_flds = 16, &  ! max restoring fields
         max_restore_files = 100   ! max input restoring files

      integer (kind=int_kind), public :: &
         num_restore_flds, &       ! num restoring fields
         num_restore_files         ! num input restoring files

      !-----------------------------------------------------------------
      ! namelist inputs
      !-----------------------------------------------------------------

      logical (kind=log_kind), public :: &
         restore_ice, &              ! restore ice state if true
         debug_restore = .false.     ! turn on debugging in restoring code

      character (char_len_long), public :: &
         restore_cycling, &          ! restore data cycling option
         restore_startdate, &        ! restore data start date
         restore_stopdate, &         ! restore data stop date
         restore_data, &             ! restore data option
         restore_mask                ! restoring mask option

      character (char_len_long), dimension(max_restore_files), public :: &
         restore_files               ! restore data files

      logical (kind=log_kind), public :: &
         restore_ext                 ! restore files are on extended grid

      integer (kind=int_kind), public :: &
         restore_width               ! restoring boundary depth (gridcells)

      real (kind=dbl_kind), public :: &
         restore_timescale           ! restoring timescale (days)

      character (char_len), dimension(max_restore_flds), public :: &
         restore_flds   ! set interior restoring for these fields

      !-----------------------------------------------------------------
      ! potential restoring fields
      !-----------------------------------------------------------------

      logical (kind=log_kind) :: &
         do_aice_restore,  & ! flag for aice_restore
         do_vice_restore,  & ! flag for vice_restore
         do_vsno_restore,  & ! flag for vsno_restore
         do_hice_restore,  & ! flag for hice_restore
         do_hsno_restore,  & ! flag for hsno_restore
         do_uvel_restore,  & ! flag for uvel_restore
         do_vvel_restore,  & ! flag for vvel_restore
         do_trcr_restore,  & ! flag for trcr_restore
         do_aicen_restore, & ! flag for aicen_restore
         do_vicen_restore, & ! flag for vicen_restore
         do_vsnon_restore, & ! flag for vsnon_restore
         do_trcrn_restore    ! flag for trcrn_restore

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         aice_restore,  & ! concentration of ice
         vice_restore,  & ! volume per unit area of ice          (m)
         vsno_restore,  & ! volume per unit area of snow         (m)
         hice_restore,  & ! ice thickness                        (m)
         hsno_restore     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         uvel_restore,  & ! u velocity
         vvel_restore     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         trcr_restore     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         aicen_restore, & ! concentration of ice per category
         vicen_restore, & ! volume per unit area of ice per cat  (m)
         vsnon_restore    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, target :: &
         trcrn_restore    ! tracers per category

      !-----------------------------------------------------------------
      ! potential restoring fields read from file for time interpolation
      !-----------------------------------------------------------------

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         aice_restore1, aice_restore2,   & ! concentration of ice
         vice_restore1, vice_restore2,   & ! volume per unit area of ice          (m)
         vsno_restore1, vsno_restore2,   & ! volume per unit area of snow         (m)
         hice_restore1, hice_restore2,   & ! ice thickness                        (m)
         hsno_restore1, hsno_restore2      ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         uvel_restore1, uvel_restore2,   & ! u velocity
         vvel_restore1, vvel_restore2      ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         trcr_restore1, trcr_restore2      ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         aicen_restore1, aicen_restore2, & ! concentration of ice per category
         vicen_restore1, vicen_restore2, & ! volume per unit area of ice per cat  (m)
         vsnon_restore1, vsnon_restore2    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, target :: &
         trcrn_restore1, trcrn_restore2    ! tracers per category

      !-----------------------------------------------------------------
      ! restoring control fields
      !-----------------------------------------------------------------

      logical (kind=log_kind) :: &
         restore_startflag, & ! restoring start date flag
         restore_stopflag,  & ! restoring end date flag
         restore_on           ! flag if restoring is on at this timestep, for "extend"

      integer (kind=int_kind) ::  &
         restore_startyy,   & ! restore start date year
         restore_startmm,   & ! restore start date month
         restore_startdd,   & ! restore start date day
         restore_startss,   & ! restore start date secondsr
         restore_stopyy,    & ! restore stop date year
         restore_stopmm,    & ! restore stop date month
         restore_stopdd,    & ! restore stop date day
         restore_stopss       ! restore stop date secondsr

      logical (kind=log_kind), dimension (:,:,:), allocatable, target :: &
         mask_restore         ! mask where restoring is applied, namelist depenedent

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         fval_restore         ! restore forcing weight based on namelist restoring_time (0.-1.)

      ! time axis, 1d, all files

      integer (kind=int_kind) ::  &
         tindex_restore       ! current closest upper time index in time axis array

      integer (kind=int_kind) ::  &
         restore_ftimesize    ! number of elements in the time axis

      real (kind=dbl_kind), dimension(:), allocatable :: &
         restore_ftimevalu    ! time values on restore_files

      integer (kind=int_kind), dimension(:), allocatable :: &
         restore_ftimefile, & ! file this time value is associated with
         restore_ftimeindx    ! index on file this time value is associated with

      character (len=32), dimension(:), allocatable :: &
         restore_ftimedate    ! date values on restore files yyyymmddsssss

      !-----------------------------------------------------------------
      ! potential setboundary fields
      !-----------------------------------------------------------------

      logical (kind=log_kind) :: &
         do_aice_setboundary,  & ! flag for aice_setboundary
         do_vice_setboundary,  & ! flag for vice_setboundary
         do_vsno_setboundary,  & ! flag for vsno_setboundary
         do_hice_setboundary,  & ! flag for hice_setboundary
         do_hsno_setboundary,  & ! flag for hsno_setboundary
         do_uvel_setboundary,  & ! flag for uvel_setboundary
         do_vvel_setboundary,  & ! flag for vvel_setboundary
         do_trcr_setboundary,  & ! flag for trcr_setboundary
         do_aicen_setboundary, & ! flag for aicen_setboundary
         do_vicen_setboundary, & ! flag for vicen_setboundary
         do_vsnon_setboundary, & ! flag for vsnon_setboundary
         do_trcrn_setboundary    ! flag for trcrn_setboundary

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         aice_setboundary,  & ! concentration of ice
         vice_setboundary,  & ! volume per unit area of ice          (m)
         vsno_setboundary,  & ! volume per unit area of snow         (m)
         hice_setboundary,  & ! ice thickness                        (m)
         hsno_setboundary     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         uvel_setboundary,  & ! u velocity
         vvel_setboundary     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         trcr_setboundary     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         aicen_setboundary, & ! concentration of ice per category
         vicen_setboundary, & ! volume per unit area of ice per cat  (m)
         vsnon_setboundary    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, target :: &
         trcrn_setboundary    ! tracers per category

      !-----------------------------------------------------------------
      ! potential setboundary fields read from file for time interpolation
      !-----------------------------------------------------------------

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         aice_setboundary1, aice_setboundary2,   & ! concentration of ice
         vice_setboundary1, vice_setboundary2,   & ! volume per unit area of ice          (m)
         vsno_setboundary1, vsno_setboundary2,   & ! volume per unit area of snow         (m)
         hice_setboundary1, hice_setboundary2,   & ! ice thickness                        (m)
         hsno_setboundary1, hsno_setboundary2      ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         uvel_setboundary1, uvel_setboundary2,   & ! u velocity
         vvel_setboundary1, vvel_setboundary2      ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         trcr_setboundary1, trcr_setboundary2      ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, target :: &
         aicen_setboundary1, aicen_setboundary2, & ! concentration of ice per category
         vicen_setboundary1, vicen_setboundary2, & ! volume per unit area of ice per cat  (m)
         vsnon_setboundary1, vsnon_setboundary2    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, target :: &
         trcrn_setboundary1, trcrn_setboundary2    ! tracers per category

      !-----------------------------------------------------------------
      ! setboundary control fields
      !-----------------------------------------------------------------

      logical (kind=log_kind) :: &
         setboundary_startflag, & ! restoring start date flag
         setboundary_stopflag,  & ! restoring end date flag
         setboundary_on = .true.  ! flag if restoring is on at this timestep, for "extend"

      integer (kind=int_kind) ::  &
         setboundary_startyy,   & ! setboundary start date year
         setboundary_startmm,   & ! setboundary start date month
         setboundary_startdd,   & ! setboundary start date day
         setboundary_startss,   & ! setboundary start date secondsr
         setboundary_stopyy,    & ! setboundary stop date year
         setboundary_stopmm,    & ! setboundary stop date month
         setboundary_stopdd,    & ! setboundary stop date day
         setboundary_stopss       ! setboundary stop date secondsr

      logical (kind=log_kind), dimension (:,:,:), allocatable, target :: &
         mask_setboundary         ! mask where boundary is applied, NOT set by namelist

      real (kind=dbl_kind), dimension (:,:,:), allocatable, target :: &
         fval_setboundary         ! boundary forcing weight based, set to 1, NOT set by namelist

      ! time axis, 1d, all files

      integer (kind=int_kind) ::  &
         tindex_setboundary       ! current closest upper time index in time axis array

      integer (kind=int_kind) ::  &
         setboundary_ftimesize    ! number of elements in the time axis

      real (kind=dbl_kind), dimension(:), allocatable :: &
         setboundary_ftimevalu    ! time values on setboundary_files

      integer (kind=int_kind), dimension(:), allocatable :: &
         setboundary_ftimefile, & ! file this time value is associated with
         setboundary_ftimeindx    ! index on file this time value is associated with

      character (len=32), dimension(:), allocatable :: &
         setboundary_ftimedate    ! date values on setboundary files yyyymmddsssss

      !-----------------------------------------------------------------
      ! total drestoring fields
      !-----------------------------------------------------------------

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, public :: &
         aicendrestore, &  ! aicen restoring term
         vicendrestore, &  ! vicen restoring term
         vsnondrestore     ! vsnon restoring term

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, public :: &
         trcrndrestore     ! trcrn restoring term

      real (kind=dbl_kind), dimension (:,:,:), allocatable, public :: &
         uveldrestore, &   ! uvel restoring term
         vveldrestore      ! vvel restoring term

!=======================================================================

      contains

!=======================================================================

!  Allocates and initializes arrays needed for restoring the ice state
!  in cells surrounding the grid.


   subroutine ice_restoring_init

      integer (kind=int_kind) :: &
         i,j,iblk,           & ! indices
         ilo, ihi, jlo, jhi, & ! physical domain indices
         igmin, igmax,       & ! restoring indices
         jgmin, jgmax,       & ! restoring indices
         ierr,               & ! error status
         minn                  ! restoring index

      type (block) :: &
         this_block            ! block info for current block

      real (dbl_kind) :: &
         frestore, &           ! frestore computed from restore_timescale
         secday                ! seconds per day

      integer (kind=int_kind) :: &
         ntrcr                 ! number of tracers in use

      character(len=*), parameter :: subname = '(ice_restoring_init)'

      call icepack_query_tracer_sizes(ntrcr_out=ntrcr)
      call icepack_query_parameters(secday_out=secday)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      ! Initialize and allocate restoring and boundary data

      restore_on = .true.
      setboundary_on = .true.

      ! Initialize start and stop dates

      call ice_restoring_convertdate(restore_startdate, 'restore_startdate', restore_cycling, &
         restore_startflag, restore_startyy, restore_startmm, restore_startdd, restore_startss)
      call ice_restoring_convertdate(restore_stopdate, 'restore_stopdate', restore_cycling, &
         restore_stopflag, restore_stopyy, restore_stopmm, restore_stopdd, restore_stopss)

      call ice_restoring_convertdate(setboundary_startdate, 'setboundary_startdate', setboundary_cycling, &
         setboundary_startflag, setboundary_startyy, setboundary_startmm, setboundary_startdd, setboundary_startss)
      call ice_restoring_convertdate(setboundary_stopdate, 'setboundary_stopdate', setboundary_cycling, &
         setboundary_stopflag, setboundary_stopyy, setboundary_stopmm, setboundary_stopdd, setboundary_stopss)

      ! Initialize logic and allocate arrays

      call ice_restoring_setup('restore',  &
           num_restore_flds, restore_flds, &
           restore_data, restore_cycling, &
           do_aice_restore, do_vice_restore, do_vsno_restore, &
           do_hice_restore, do_hsno_restore, &
           do_uvel_restore, do_vvel_restore, do_trcr_restore, &
           do_aicen_restore, do_vicen_restore, do_vsnon_restore, &
           do_trcrn_restore, &
           aice_restore,  vice_restore,  vsno_restore,  &
           hice_restore,  hsno_restore,  &
           uvel_restore,  vvel_restore,  trcr_restore,  &
           aicen_restore, vicen_restore, vsnon_restore, &   
           trcrn_restore, &   
           aice_restore1, aice_restore2, &
           vice_restore1, vice_restore2, &
           vsno_restore1, vsno_restore2, &
           hice_restore1, hice_restore2, &
           hsno_restore1, hsno_restore2, &
           uvel_restore1, uvel_restore2, &
           vvel_restore1, vvel_restore2, &
           trcr_restore1, trcr_restore2, &
           aicen_restore1, aicen_restore2, &
           vicen_restore1, vicen_restore2, &
           vsnon_restore1, vsnon_restore2, &
           trcrn_restore1, trcrn_restore2)

      call ice_restoring_setup('setboundary',  &
           num_setboundary_flds, setboundary_flds, &
           setboundary_data, setboundary_cycling, &
           do_aice_setboundary, do_vice_setboundary, do_vsno_setboundary, &
           do_hice_setboundary, do_hsno_setboundary, &
           do_uvel_setboundary, do_vvel_setboundary, do_trcr_setboundary, &
           do_aicen_setboundary, do_vicen_setboundary, do_vsnon_setboundary, &
           do_trcrn_setboundary, &
           aice_setboundary,  vice_setboundary,  vsno_setboundary,  &
           hice_setboundary,  hsno_setboundary,  &
           uvel_setboundary,  vvel_setboundary,  trcr_setboundary,  &
           aicen_setboundary, vicen_setboundary, vsnon_setboundary, &   
           trcrn_setboundary, &   
           aice_setboundary1, aice_setboundary2, &
           vice_setboundary1, vice_setboundary2, &
           vsno_setboundary1, vsno_setboundary2, &
           hice_setboundary1, hice_setboundary2, &
           hsno_setboundary1, hsno_setboundary2, &
           uvel_setboundary1, uvel_setboundary2, &
           vvel_setboundary1, vvel_setboundary2, &
           trcr_setboundary1, trcr_setboundary2, &
           aicen_setboundary1, aicen_setboundary2, &
           vicen_setboundary1, vicen_setboundary2, &
           vsnon_setboundary1, vsnon_setboundary2, &
           trcrn_setboundary1, trcrn_setboundary2)

      !-----------------------------------------------------------------------
      ! initialize restoring timescale and mask
      !-----------------------------------------------------------------------

      allocate (fval_restore(nx_block,ny_block,max_blocks), &
                mask_restore(nx_block,ny_block,max_blocks), stat=ierr)
      if (ierr/=0) call abort_ice(error_message=subname//' ERROR: Out of memory5', &
         file=__FILE__, line=__LINE__)

      mask_restore(:,:,:) = .false.
      fval_restore(:,:,:) = c0

      ! compute interior frestore from restore_timescale

      if (restore_timescale == c0) then
         frestore = c1
      else
         frestore = min(dt/(restore_timescale*secday),c1)
      endif

      ! compute interior mask_restore and fval_restore from
      ! restore_mask and restore_width inputs

      igmin = restore_width
      igmax = nx_global-restore_width+1
      jgmin = restore_width
      jgmax = ny_global-restore_width+1
      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi
         do j = jlo, jhi
         do i = ilo, ihi

            if (restore_mask == 'all') then
               ! set restoring everywhere
               mask_restore(i,j,iblk) = .true.
               fval_restore(i,j,iblk) = frestore

            elseif (restore_mask == 'none') then
               ! turn off restoring everywhere
               mask_restore(i,j,iblk) = .false.
               fval_restore(i,j,iblk) = c0

            elseif (restore_mask == 'constant' .or. &
                    restore_mask == 'linear') then
               ! set restoring at interior gridcells associated with restore_width
               if (this_block%i_glob(i) > igmin .and. &
                   this_block%i_glob(i) < igmax .and. &
                   this_block%j_glob(j) > jgmin .and. &
                   this_block%j_glob(j) < jgmax) then
                  mask_restore(i,j,iblk) = .false.
                  fval_restore(i,j,iblk) = c0
               else
                  mask_restore(i,j,iblk) = .true.
                  if (restore_mask == 'linear') then
                     minn = min(this_block%i_glob(i)-1, &
                                nx_global-this_block%i_glob(i), &
                                this_block%j_glob(j)-1, &
                                ny_global-this_block%j_glob(j))
                     fval_restore(i,j,iblk) = (c1 - real(minn,dbl_kind) / real(restore_width,kind=dbl_kind)) * frestore
                  else
                     fval_restore(i,j,iblk) = frestore
                  endif
               endif

            else
               call abort_ice(error_message=subname//' ERROR: restore_mask not supported '//trim(restore_mask), &
                  file=__FILE__, line=__LINE__)
            endif
         enddo
         enddo
      enddo

      !-----------------------------------------------------------------------
      ! initialize setboundary timescale and mask
      !-----------------------------------------------------------------------

      allocate (fval_setboundary(nx_block,ny_block,max_blocks), &
                mask_setboundary(nx_block,ny_block,max_blocks), stat=ierr)
      if (ierr/=0) call abort_ice(error_message=subname//' ERROR: Out of memory5', &
         file=__FILE__, line=__LINE__)

      mask_setboundary(:,:,:) = .false.
      fval_setboundary(:,:,:) = c0

      ! set mask true on boundary and set frestore=1

      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi
         if (this_block%iblock == 1) then
            do j = 1,ny_block
            do i = 1,ilo-1
               mask_setboundary(i,j,iblk) = .true.
               fval_setboundary(i,j,iblk) = c1
            enddo
            enddo
         endif
         if (this_block%iblock == nblocks_x) then
            do j = 1,ny_block
            do i = ihi+1,nx_block
               mask_setboundary(i,j,iblk) = .true.
               fval_setboundary(i,j,iblk) = c1
            enddo
            enddo
         endif
         if (this_block%jblock == 1) then
            do j = 1,jlo-1
            do i = 1,nx_block
               mask_setboundary(i,j,iblk) = .true.
               fval_setboundary(i,j,iblk) = c1
            enddo
            enddo
         endif
         if (this_block%jblock == nblocks_y) then
            do j = jhi+1,ny_block
            do i = 1,nx_block
               mask_setboundary(i,j,iblk) = .true.
               fval_setboundary(i,j,iblk) = c1
            enddo
            enddo
         endif
      enddo

      !-----------------------------------------------------------------------
      ! initialize restoring terms
      !-----------------------------------------------------------------------

      allocate (aicendrestore(nx_block,ny_block,ncat,max_blocks), &
                vicendrestore(nx_block,ny_block,ncat,max_blocks), &
                vsnondrestore(nx_block,ny_block,ncat,max_blocks), &
                trcrndrestore(nx_block,ny_block,ntrcr,ncat,max_blocks), &
                uveldrestore(nx_block,ny_block,max_blocks), &
                vveldrestore(nx_block,ny_block,max_blocks), stat=ierr)
      if (ierr/=0) call abort_ice(error_message=subname//' ERROR: Out of memoryhf', &
         file=__FILE__, line=__LINE__)

      aicendrestore = c0
      vicendrestore = c0
      vsnondrestore = c0
      trcrndrestore = c0
      uveldrestore  = c0
      vveldrestore  = c0

   end subroutine ice_restoring_init

!=======================================================================
! Sets restore arrays for outside bcs and internal restoring

   subroutine ice_restoring_getdata

      logical (log_kind), save :: &
         first_callr = .true., &  ! restore first call flag
         first_callb = .true.     ! setboundary first call flag

      character(len=*), parameter :: subname = '(ice_restoring_getdata)'

      call ice_timer_start(timer_restore)

      ! restore setup

      if (restore_ice) then

         if (restore_data == 'initial') then
            if (first_callr) then
               ! set restore fields to initial ice state
               if (do_aice_restore) aice_restore(:,:,:) = aice(:,:,:)
               if (do_vice_restore) vice_restore(:,:,:) = vice(:,:,:)
               if (do_vsno_restore) vsno_restore(:,:,:) = vsno(:,:,:)
               if (do_hice_restore) then
                  where (aice(:,:,:) > c0) hice_restore(:,:,:) = vice(:,:,:)/aice(:,:,:)
               endif
               if (do_hsno_restore) then
                  where (aice(:,:,:) > c0) hsno_restore(:,:,:) = vsno(:,:,:)/aice(:,:,:)
               endif
               if (do_trcr_restore) trcr_restore(:,:,:,:) = trcr(:,:,:,:)
               if (do_uvel_restore) uvel_restore(:,:,:) = uvel(:,:,:)
               if (do_vvel_restore) vvel_restore(:,:,:) = vvel(:,:,:)
               if (do_aicen_restore) aicen_restore(:,:,:,:) = aicen(:,:,:,:)
               if (do_vicen_restore) vicen_restore(:,:,:,:) = vicen(:,:,:,:)
               if (do_vsnon_restore) vsnon_restore(:,:,:,:) = vsnon(:,:,:,:)
               if (do_trcrn_restore) trcrn_restore(:,:,:,:,:) = trcrn(:,:,:,:,:)
            endif

         elseif (restore_data == 'defined') then
            if (first_callr) then
               if (.not.do_aicen_restore .and. .not.do_vicen_restore .and. &
                   .not.do_vsnon_restore .and. .not.do_trcrn_restore) then
                  call abort_ice(error_message=subname//' ERROR: Using restore_data = defined '// &
                     'but must set restore_flds to staten, aicen, vicen, vsnon, and/or trcrn restoring', &
                     file=__FILE__, line=__LINE__)
               endif
               if (do_aice_restore .or. do_vice_restore .or. &
                   do_vsno_restore .or. do_trcr_restore .or. &
                   do_hice_restore .or. do_hsno_restore .or. &
                   do_uvel_restore .or. do_vvel_restore) then
                  call abort_ice(error_message=subname//' ERROR: Using restore_data = defined '// &
                     'but have set restore_flds to aice, vice, vsno, hice, hsno, trcr, uvel, and/or vvel not allowed', &
                     file=__FILE__, line=__LINE__)
               endif
               ! set restore fields to defined ice state
               call ice_restoring_data_define('restore', &
                  do_aicen_restore, do_vicen_restore, do_vsnon_restore, do_trcrn_restore, &
                  aicen_restore, vicen_restore, vsnon_restore, trcrn_restore)
            endif

         elseif (restore_data == 'snapshots') then
            call ice_restoring_data_snapshots('restore', &
                 restore_files(1), restore_cycling)

         elseif (restore_data == 'files') then
            if (first_callr) then
               tindex_restore = 0
               call ice_restoring_data_timeaxis('restore', &
                 num_restore_files, restore_files, &
                 restore_ftimevalu, &
                 restore_ftimesize, &
                 restore_ftimefile, &
                 restore_ftimeindx, &
                 restore_ftimedate)
            endif
            call ice_restoring_data_interpolate('restore', &
               restore_on, restore_cycling, restore_files, &
               tindex_restore, &
               restore_ftimesize, &
               restore_ftimefile, &
               restore_ftimeindx, &
               restore_ftimedate)
   
         else
            call abort_ice(error_message=subname//' ERROR: restore_data not supported '//trim(restore_data), &
               file=__FILE__, line=__LINE__)
         endif

         first_callr = .false.

      endif  ! restore_ice

      ! setboundary setup

      if (setboundary_ice) then

         if (setboundary_data == 'initial') then
            if (first_callb) then
               ! set setboundary fields to initial ice state
               if (do_aice_setboundary) aice_setboundary(:,:,:) = aice(:,:,:)
               if (do_vice_setboundary) vice_setboundary(:,:,:) = vice(:,:,:)
               if (do_vsno_setboundary) vsno_setboundary(:,:,:) = vsno(:,:,:)
               if (do_hice_setboundary) then
                  where (aice(:,:,:) > c0) hice_setboundary(:,:,:) = vice(:,:,:)/aice(:,:,:)
               endif
               if (do_hsno_setboundary) then
                  where (aice(:,:,:) > c0) hsno_setboundary(:,:,:) = vsno(:,:,:)/aice(:,:,:)
               endif
               if (do_trcr_setboundary) trcr_setboundary(:,:,:,:) = trcr(:,:,:,:)
               if (do_uvel_setboundary) uvel_setboundary(:,:,:) = uvel(:,:,:)
               if (do_vvel_setboundary) vvel_setboundary(:,:,:) = vvel(:,:,:)
               if (do_aicen_setboundary) aicen_setboundary(:,:,:,:) = aicen(:,:,:,:)
               if (do_vicen_setboundary) vicen_setboundary(:,:,:,:) = vicen(:,:,:,:)
               if (do_vsnon_setboundary) vsnon_setboundary(:,:,:,:) = vsnon(:,:,:,:)
               if (do_trcrn_setboundary) trcrn_setboundary(:,:,:,:,:) = trcrn(:,:,:,:,:)
            endif

         elseif (setboundary_data == 'defined') then
            if (first_callb) then
               if (.not.do_aicen_setboundary .and. .not.do_vicen_setboundary .and. &
                   .not.do_vsnon_setboundary .and. .not.do_trcrn_setboundary) then
                  call abort_ice(error_message=subname//' ERROR: Using setboundary_data = defined '// &
                     'but must set setboundary_flds to staten, aicen, vicen, vsnon, and/or trcrn restoring', &
                     file=__FILE__, line=__LINE__)
               endif
               if (do_aice_setboundary .or. do_vice_setboundary .or. &
                   do_vsno_setboundary .or. do_trcr_setboundary .or. &
                   do_hice_setboundary .or. do_hsno_setboundary .or. &
                   do_uvel_setboundary .or. do_vvel_setboundary) then
                  call abort_ice(error_message=subname//' ERROR: Using setboundary_data = defined '// &
                     'but have set setboundary_flds to aice, vice, vsno, hice, hsno, trcr, uvel, and/or vvel not allowed', &
                     file=__FILE__, line=__LINE__)
               endif
               ! set setboundary fields to defined ice state
               call ice_restoring_data_define('setboundary', &
                  do_aicen_setboundary, do_vicen_setboundary, do_vsnon_setboundary, do_trcrn_setboundary, &
                  aicen_setboundary, vicen_setboundary, vsnon_setboundary, trcrn_setboundary)
            endif

         elseif (setboundary_data == 'snapshots') then
            call ice_restoring_data_snapshots('setboundary', &
                 setboundary_files(1), setboundary_cycling)

         elseif (setboundary_data == 'files') then
            if (first_callb) then
               tindex_setboundary = 0
               call ice_restoring_data_timeaxis('setboundary', &
                 num_setboundary_files, setboundary_files, &
                 setboundary_ftimevalu, &
                 setboundary_ftimesize, &
                 setboundary_ftimefile, &
                 setboundary_ftimeindx, &
                 setboundary_ftimedate)
            endif
            call ice_restoring_data_interpolate('setboundary', &
               setboundary_on, setboundary_cycling, setboundary_files, &
               tindex_setboundary, &
               setboundary_ftimesize, &
               setboundary_ftimefile, &
               setboundary_ftimeindx, &
               setboundary_ftimedate)

         else
            call abort_ice(error_message=subname//' ERROR: setboundary_data not supported '//trim(setboundary_data), &
               file=__FILE__, line=__LINE__)
         endif

         first_callb = .false.

      endif  ! setboundary_ice

      call ice_timer_stop(timer_restore)

   end subroutine ice_restoring_getdata

!=======================================================================
!  This subroutine is intended for restoring the ice state to desired
!  values in the interior of the grid based on fval_restore weights

   subroutine ice_restoring_interior(setfld)

      character (len=*), intent(in) :: &
         setfld                ! fields to restore

      ! local variables

      integer (int_kind) :: &
         iblk,n,k,           & ! dummy loop indices
         ilo,ihi,jlo,jhi,    & ! beginning and end of physical domain
         nvi, nvj              ! adjust restoring index for velocity (corner) field

      type (block) :: &
         this_block  ! block info for current block

      character (len=char_len) :: &
         psetfld               ! passed field name

      logical (log_kind), save :: &
         fldflag(max_restore_flds)  ! matched 

      logical (log_kind), save :: &
         first_call=.true.               ! initialize fldflag

      character(len=*), parameter :: subname = '(ice_restoring_interior)'

      ! return if restore_ice is off
      if (.not. restore_ice) return

      ! return if no valid restoring data
      if (.not. restore_on) return

      ! return if no fields set by user
      if (num_restore_flds == 0) return

      ! ignore setfld = '' or 'none'
      if (setfld == '' .or. setfld == 'none') return

      call ice_timer_start(timer_restore)

      !-----------------------------------------------------------------------
      ! Manage and document usage
      !-----------------------------------------------------------------------

      if (first_call) then
         first_call = .false.
         do n = 1, max_restore_flds
            if (restore_flds(n) == '' .or. restore_flds(n) == 'none') then
               fldflag(n) = .true.   ! don't check if '' or 'none'
            else
               fldflag(n) = .false.
            endif
         enddo
      endif

      !-----------------------------------------------------------------------
      ! Convert to category-average fields categories
      !-----------------------------------------------------------------------

      call ice_restoring_tocategory('restore', &
         mask_restore, &
         do_aice_restore, do_vice_restore, do_vsno_restore, &
         do_hice_restore, do_hsno_restore, &
         aice_restore,  vice_restore,  vsno_restore,  &
         hice_restore, hsno_restore, &
         aicen_restore, vicen_restore, vsnon_restore)

      !-----------------------------------------------------------------------
      !  Restore interior
      !-----------------------------------------------------------------------

      do n = 1,num_restore_flds

         ! Match restore call flds to those set by user
         psetfld = 'none'
         if (setfld == restore_flds(n)) then
            psetfld = setfld
         ! setfld = state or staten restores anything related to state or staten
         elseif (((setfld == 'state' .or. setfld == 'staten')  .and. &
                  (restore_flds(n) == 'aice'  .or. restore_flds(n) == 'vice'  .or. &
                   restore_flds(n) == 'vsno'  .or. restore_flds(n) == 'trcr'  .or. &
                   restore_flds(n) == 'hice'  .or. restore_flds(n) == 'hsno'  .or. &
                   restore_flds(n) == 'aicen' .or. restore_flds(n) == 'vicen' .or. &
                   restore_flds(n) == 'vsnon' .or. restore_flds(n) == 'trcrn' .or. &
                   restore_flds(n) == 'state' .or. restore_flds(n) == 'staten')) &
                    .or. &
                 ((setfld == 'velocity') .and. &
                 (restore_flds(n) == 'uvel' .or. restore_flds(n) == 'vvel'))) then
            psetfld = restore_flds(n)
         endif

         if (psetfld /= 'none') then

            ! debug restoring logic on first call
            if (debug_restore) then
               if (.not.fldflag(n)) then
                  if (my_task == master_task) &
                                 write(nu_diag,*) subname,' setting restore field '//trim(psetfld)
                  fldflag(n) = .true.
                  do k = 1,num_restore_flds
                     if (.not.fldflag(k)) then
                        if (my_task == master_task) &
                                 write(nu_diag,*) subname,' waiting to set '//trim(restore_flds(k))
                     endif
                  enddo
               endif
            endif

            do iblk = 1, nblocks
               this_block = get_block(blocks_ice(iblk),iblk)
               ilo = this_block%ilo
               ihi = this_block%ihi
               jlo = this_block%jlo
               jhi = this_block%jhi

               nvi = 0
               nvj = 0
               ! reduce interior restoring by 1 gridcell on east and north edge
               if (psetfld == 'velocity' .or. psetfld == 'uvel' .or. psetfld == 'vvel') then
                  if (this_block%iblock == nblocks_x) nvi = -1
                  if (this_block%jblock == nblocks_y) nvj = -1
               endif

               call ice_restoring_restorecells('restore', restore_on, &
                    iblk, ilo, ihi+nvi, jlo, jhi+nvj, setfld=psetfld)

            enddo

         endif
      enddo

      call ice_timer_stop(timer_restore)

   end subroutine ice_restoring_interior

!=======================================================================
!  This subroutine sets the ice state to desired values in halo cells 
!  surrounding the grid.

   subroutine ice_restoring_setboundary(setfld)

      character (len=*), intent(in) :: &
         setfld                ! field to restore

      ! local variables

      integer (int_kind) :: &
         iblk,n,k,           & ! dummy loop indices
         ilo,ihi,jlo,jhi,    & ! beginning and end of physical domain
         nv                    ! adjust indexing for velocity (corner) field

      type (block) :: &
         this_block  ! block info for current block

      character (len=char_len) :: &
         psetfld               ! passed field name

      logical (log_kind), save :: &
         fldflag(max_setboundary_flds)  ! matched 

      logical (log_kind), save :: &
         first_call=.true.               ! initialize fldflag

      character(len=*), parameter :: subname = '(ice_restoring_setboundary)'

      !-----------------------------------------------------------------------
      ! Return conditions to speed up model
      !-----------------------------------------------------------------------

      ! return if setboundary_ice is off
      if (.not. setboundary_ice) return

      ! return if no valid restoring data
      if (.not. setboundary_on) return

      ! return if no fields set by user
      if (num_setboundary_flds == 0) return

      ! ignore cyclic and tripole bcs
      if (trim(ew_boundary_type) == 'cyclic'  .and. &
         (trim(ns_boundary_type) == 'cyclic'  .or.  &
          trim(ns_boundary_type) == 'tripole' .or.  &
          trim(ns_boundary_type) == 'tripoleT')) then
         return
      endif

      ! ignore setfld = '' or 'none'
      if (setfld == '' .or. setfld == 'none') return

      call ice_timer_start(timer_restore)

      !-----------------------------------------------------------------------
      ! Manage and document usage
      !-----------------------------------------------------------------------

      if (first_call) then
         first_call = .false.
         do n = 1,max_setboundary_flds
            if (setboundary_flds(n) == '' .or. setboundary_flds(n) == 'none') then
               fldflag(n) = .true.   ! don't check if '' or 'none'
            else
               fldflag(n) = .false.
            endif
         enddo
      endif

      !-----------------------------------------------------------------------
      ! Convert to category-average fields categories
      !-----------------------------------------------------------------------

      call ice_restoring_tocategory('setboundary', &
         mask_setboundary, &
         do_aice_setboundary, do_vice_setboundary, do_vsno_setboundary, &
         do_hice_setboundary, do_hsno_setboundary, &
         aice_setboundary,  vice_setboundary,  vsno_setboundary,  &
         hice_setboundary, hsno_setboundary, &
         aicen_setboundary, vicen_setboundary, vsnon_setboundary)

      !-----------------------------------------------------------------------
      ! Set outer boundary halo values
      !-----------------------------------------------------------------------

      do n = 1,num_setboundary_flds
         ! Match halo setboundary call flds to those set by user
         psetfld = 'none'
         if (setfld == setboundary_flds(n)) then
            psetfld = setfld
         ! setfld = state or staten sets anything related to state or staten
         elseif (((setfld == 'state' .or. setfld == 'staten')  .and. &
                  (setboundary_flds(n) == 'aice'  .or. setboundary_flds(n) == 'vice'  .or. &
                   setboundary_flds(n) == 'vsno'  .or. setboundary_flds(n) == 'trcr'  .or. &
                   setboundary_flds(n) == 'hice'  .or. setboundary_flds(n) == 'hsno'  .or. &
                   setboundary_flds(n) == 'aicen' .or. setboundary_flds(n) == 'vicen' .or. &
                   setboundary_flds(n) == 'vsnon' .or. setboundary_flds(n) == 'trcrn' .or. &
                   setboundary_flds(n) == 'state' .or. setboundary_flds(n) == 'staten')) &
                    .or. &
                 ((setfld == 'velocity') .and. &
                 (setboundary_flds(n) == 'uvel' .or. setboundary_flds(n) == 'vvel'))) then
            psetfld = setboundary_flds(n)
         endif

         nv = 0
         if (psetfld == 'velocity' .or. psetfld == 'uvel' .or. psetfld == 'vvel') nv = -1

         if (psetfld /= 'none') then

            ! debug restoring logic on first call
            if (debug_restore) then
               if (.not.fldflag(n)) then
                  if (my_task == master_task) &
                                 write(nu_diag,*) subname,' setting boundary field '//trim(psetfld)
                  fldflag(n) = .true.
                  do k = 1,num_setboundary_flds
                     if (.not.fldflag(k)) then
                        if (my_task == master_task) &
                                 write(nu_diag,*) subname,' waiting to set '//trim(setboundary_flds(k))
                     endif
                  enddo
               endif
            endif

            do iblk = 1, nblocks
               this_block = get_block(blocks_ice(iblk),iblk)
               ilo = this_block%ilo
               ihi = this_block%ihi
               jlo = this_block%jlo
               jhi = this_block%jhi

               if (trim(ew_boundary_type) /= 'cyclic') then
                  ! West Edge
                  if (this_block%iblock == 1) then
                     call ice_restoring_restorecells('setboundary', setboundary_on, &
                          iblk, 1, ilo-1, 1, ny_block, setfld=psetfld)
                  endif
                  ! East Edge
                  if (this_block%iblock == nblocks_x) then
                     call ice_restoring_restorecells('setboundary', setboundary_on, &
                          iblk, ihi+1+nv, ihi+nghost, 1, ny_block, setfld=psetfld)
                  endif
               endif

               ! South Edge
               if (trim(ns_boundary_type) /= 'cyclic') then
                  if (this_block%jblock == 1) then
                     call ice_restoring_restorecells('setboundary', setboundary_on, &
                          iblk, 1, nx_block, 1, jlo-1, setfld=psetfld)
                  endif
               endif

               ! North Edge
               if (trim(ns_boundary_type) /= 'cyclic' .and. &
                   trim(ns_boundary_type) /= 'tripole' .and. &
                   trim(ns_boundary_type) /= 'tripoleT') then
                  if (this_block%jblock == nblocks_y) then
                     call ice_restoring_restorecells('setboundary', setboundary_on, &
                          iblk, 1, nx_block, jhi+1+nv, jhi+nghost, setfld=psetfld)
                  endif
               endif

            enddo ! iblk

         endif
      enddo ! n

      call ice_timer_stop(timer_restore)

   end subroutine ice_restoring_setboundary

!=======================================================================
! Private
!=======================================================================
! Converts x_date string into yy, mm, dd, ss integers

   subroutine ice_restoring_convertdate(x_date, x_str, x_cycling, x_flag, x_yy, x_mm, x_dd, x_ss)

      character(len=*), intent(in) :: &
         x_date, &     ! input date character string
         x_str,  &     ! info string
         x_cycling     ! cycling setting

      logical (kind=log_kind), intent(inout) :: &
         x_flag        ! flag whether x_date is set

      integer (kind=int_kind), intent(out) :: &
         x_yy, &       ! x_date year
         x_mm, &       ! x_date month
         x_dd, &       ! x_date day
         x_ss          ! x_date seconds

      ! local variables

      integer (kind=int_kind) :: &
         ios           ! error flag

      character(len=*), parameter :: subname = '(ice_restoring_convertdate)'

      x_flag = .false.
      x_yy = -1  ! set to invalid values
      x_mm = -1
      x_dd = -1
      x_ss = -1

      ! start and stop date must be of form yyyy-mm-dd-sssss
      ! abort if start or stop dates set with annual
      if (x_date /= 'unset') then
         x_flag = .true.
         read(x_date(1:4)  ,'(I4)',iostat=ios) x_yy
         if (ios/=0) call abort_ice(error_message=subname// &
            ' ERROR: '//trim(x_str)//' yy form yyyy-mm-dd-sssss '//trim(x_date), &
            file=__FILE__, line=__LINE__)
         read(x_date(6:7)  ,'(I2)',iostat=ios) x_mm
         if (ios/=0) call abort_ice(error_message=subname// &
            ' ERROR: '//trim(x_str)//' mm form yyyy-mm-dd-sssss '//trim(x_date), &
            file=__FILE__, line=__LINE__)
         read(x_date(9:10) ,'(I2)',iostat=ios) x_dd
         if (ios/=0) call abort_ice(error_message=subname// &
            ' ERROR: '//trim(x_str)//' dd form yyyy-mm-dd-sssss '//trim(x_date), &
            file=__FILE__, line=__LINE__)
         read(x_date(12:16),'(I5)',iostat=ios) x_ss
         if (ios/=0) call abort_ice(error_message=subname// &
            ' ERROR: '//trim(x_str)//' ss form yyyy-mm-dd-sssss '//trim(x_date), &
            file=__FILE__, line=__LINE__)
      endif

      if (debug_restore .and. my_task == master_task) write(nu_diag,'(a,1x,a,1x,a,4i6)') &
               subname,trim(x_str),trim(x_date),x_yy,x_mm,x_dd,x_ss

   end subroutine ice_restoring_convertdate

!=======================================================================
! Sets data arrays for outside bcs and internal restoring and setboundary

   subroutine ice_restoring_setup(x_option, &
           num_x_flds, x_flds, &
           x_data, x_cycling, &
           do_aice_x, do_vice_x, do_vsno_x, &
           do_hice_x, do_hsno_x, &
           do_uvel_x, do_vvel_x, do_trcr_x, &
           do_aicen_x, do_vicen_x, do_vsnon_x, &
           do_trcrn_x, &
           aice_x,  vice_x,  vsno_x,  &
           hice_x,  hsno_x,  &
           uvel_x,  vvel_x,  trcr_x,  &
           aicen_x, vicen_x, vsnon_x, &   
           trcrn_x, &   
           aice_x1, aice_x2, &
           vice_x1, vice_x2, &
           vsno_x1, vsno_x2, &
           hice_x1, hice_x2, &
           hsno_x1, hsno_x2, &
           uvel_x1, uvel_x2, &
           vvel_x1, vvel_x2, &
           trcr_x1, trcr_x2, &
           aicen_x1, aicen_x2, &
           vicen_x1, vicen_x2, &
           vsnon_x1, vsnon_x2, &
           trcrn_x1, trcrn_x2)


      integer (kind=int_kind), intent(in) :: &
         num_x_flds    ! number of active fields in x_flds

      character(len=*), dimension(:), intent(in) :: &
         x_flds        ! data fields

      character(len=*), intent(in) :: &
         x_option, &   ! called for string
         x_data,   &   ! data option
         x_cycling     ! cycling option

      logical (kind=log_kind), intent(inout) :: &
         do_aice_x,  & ! flag for aice_x
         do_vice_x,  & ! flag for vice_x
         do_vsno_x,  & ! flag for vsno_x
         do_hice_x,  & ! flag for hice_x
         do_hsno_x,  & ! flag for hsno_x
         do_uvel_x,  & ! flag for uvel_x
         do_vvel_x,  & ! flag for vvel_x
         do_trcr_x,  & ! flag for trcr_x
         do_aicen_x, & ! flag for aicen_x
         do_vicen_x, & ! flag for vicen_x
         do_vsnon_x, & ! flag for vsnon_x
         do_trcrn_x    ! flag for trcrn_x

      real (kind=dbl_kind), dimension (:,:,:), allocatable, intent(inout) :: &
         aice_x,  & ! concentration of ice
         vice_x,  & ! volume per unit area of ice          (m)
         vsno_x,  & ! volume per unit area of snow         (m)
         hice_x,  & ! ice thickness                        (m)
         hsno_x     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), allocatable, intent(inout) :: &
         uvel_x,  & ! u velocity
         vvel_x     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, intent(inout) :: &
         trcr_x     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, intent(inout) :: &
         aicen_x, & ! concentration of ice per category
         vicen_x, & ! volume per unit area of ice per cat  (m)
         vsnon_x    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, intent(inout) :: &
         trcrn_x    ! tracers per category

      real (kind=dbl_kind), dimension (:,:,:), allocatable, intent(inout) :: &
         aice_x1, aice_x2,   & ! concentration of ice
         vice_x1, vice_x2,   & ! volume per unit area of ice          (m)
         vsno_x1, vsno_x2,   & ! volume per unit area of snow         (m)
         hice_x1, hice_x2,   & ! ice thickness                        (m)
         hsno_x1, hsno_x2      ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), allocatable, intent(inout) :: &
         uvel_x1, uvel_x2,   & ! u velocity
         vvel_x1, vvel_x2      ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, intent(inout) :: &
         trcr_x1, trcr_x2      ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, intent(inout) :: &
         aicen_x1, aicen_x2, & ! concentration of ice per category
         vicen_x1, vicen_x2, & ! volume per unit area of ice per cat  (m)
         vsnon_x1, vsnon_x2    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, intent(inout) :: &
         trcrn_x1, trcrn_x2    ! tracers per category

      ! local

      integer (kind=int_kind) :: &
         n, ierr,            & ! integer scalars
         ntrcr                 ! number of tracers in use

      character(len=*), parameter :: subname = '(ice_restoring_setup)'

      call icepack_query_tracer_sizes(ntrcr_out=ntrcr)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      do n = 1,num_x_flds
         if (x_flds(n) /= ''      .and. &
             x_flds(n) /= 'none'  .and. &
             x_flds(n) /= 'state' .and. &
             x_flds(n) /= 'aice'  .and. &
             x_flds(n) /= 'vice'  .and. &
             x_flds(n) /= 'vsno'  .and. &
             x_flds(n) /= 'hice'  .and. &
             x_flds(n) /= 'hsno'  .and. &
             x_flds(n) /= 'trcr'  .and. &
             x_flds(n) /= 'staten'.and. &
             x_flds(n) /= 'aicen' .and. &
             x_flds(n) /= 'vicen' .and. &
             x_flds(n) /= 'vsnon' .and. &
             x_flds(n) /= 'trcrn' .and. &
             x_flds(n) /= 'uvel'  .and. &
             x_flds(n) /= 'vvel'  .and. &
             x_flds(n) /= 'velocity') then
            call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: x_flds not supported '//trim(x_flds(n)), &
               file=__FILE__, line=__LINE__)
         endif
      enddo

      if (x_cycling /= 'none' .and. x_cycling /= 'annual' .and. &
          x_cycling /= 'extend') then
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: x_cycling not supported '//trim(x_cycling), &
            file=__FILE__, line=__LINE__)
      endif

      !-----------------------------------------------------------------------
      ! initialize scalar
      !-----------------------------------------------------------------------

      do_aice_x = .false.
      do_vice_x = .false.
      do_vsno_x = .false.
      do_hice_x = .false.
      do_hsno_x = .false.
      do_uvel_x = .false.
      do_vvel_x = .false.
      do_trcr_x = .false.
      do_aicen_x = .false.
      do_vicen_x = .false.
      do_vsnon_x = .false.
      do_trcrn_x = .false.

      ! set do x flags
      do n = 1,num_x_flds
         if (x_flds(n) == 'state' .or. x_flds(n) == 'aice') do_aice_x = .true.
         if (x_flds(n) == 'state' .or. x_flds(n) == 'vice') do_vice_x = .true.
         if (x_flds(n) == 'state' .or. x_flds(n) == 'vsno') do_vsno_x = .true.
         if (x_flds(n) == 'state' .or. x_flds(n) == 'trcr') do_trcr_x = .true.

         if (x_flds(n) == 'hice') do_hice_x = .true.
         if (x_flds(n) == 'hsno') do_hsno_x = .true.

         if (x_flds(n) == 'velocity' .or. x_flds(n) == 'uvel') do_uvel_x = .true.
         if (x_flds(n) == 'velocity' .or. x_flds(n) == 'vvel') do_vvel_x = .true.

         if (x_flds(n) == 'staten' .or. x_flds(n) == 'aicen') do_aicen_x = .true.
         if (x_flds(n) == 'staten' .or. x_flds(n) == 'vicen') do_vicen_x = .true.
         if (x_flds(n) == 'staten' .or. x_flds(n) == 'vsnon') do_vsnon_x = .true.
         if (x_flds(n) == 'staten' .or. x_flds(n) == 'trcrn') do_trcrn_x = .true.
      enddo

      if (my_task == master_task) then
         write(nu_diag,*) subname,' x_option   = ',trim(x_option)
         do n = 1,num_x_flds
            write(nu_diag,*) subname,' x_flds     = ',n,trim(x_flds(n))
         enddo
         write(nu_diag,*) subname,' do_aice_x  = ',do_aice_x
         write(nu_diag,*) subname,' do_vice_x  = ',do_vice_x
         write(nu_diag,*) subname,' do_vsno_x  = ',do_vsno_x
         write(nu_diag,*) subname,' do_hice_x  = ',do_hice_x
         write(nu_diag,*) subname,' do_hsno_x  = ',do_hsno_x
         write(nu_diag,*) subname,' do_uvel_x  = ',do_uvel_x
         write(nu_diag,*) subname,' do_vvel_x  = ',do_vvel_x
         write(nu_diag,*) subname,' do_trcr_x  = ',do_trcr_x
         write(nu_diag,*) subname,' do_aicen_x = ',do_aicen_x
         write(nu_diag,*) subname,' do_vicen_x = ',do_vicen_x
         write(nu_diag,*) subname,' do_vsnon_x = ',do_vsnon_x
         write(nu_diag,*) subname,' do_trcrn_x = ',do_trcrn_x
      endif

      if (do_trcr_x) then
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: trcr x not fully supported yet', &
            file=__FILE__, line=__LINE__)
      endif

      if ((do_aice_x  .or. do_vice_x  .or. do_vsno_x  .or. do_trcr_x .or. do_hice_x .or. do_hsno_x) .and. &
          (do_aicen_x .or. do_vicen_x .or. do_vsnon_x .or. do_trcrn_x)) then
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: cannot set n and non-n variables', &
            file=__FILE__, line=__LINE__)
      endif

      if ((do_vice_x .or. do_vsno_x) .and. &
          (do_hice_x .or. do_hsno_x)) then
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: cannot set hice or hsno with vice or vsno', &
            file=__FILE__, line=__LINE__)
      endif

      !-----------------------------------------------------------------------
      ! allocate and initialize x arrays
      ! for aice, vice, vsno, and trcr, also allocate "n" arrays to split data into 
      ! categories before restoring at each timestep
      !-----------------------------------------------------------------------

      if (do_aice_x) then
         allocate (aice_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory aice', &
            file=__FILE__, line=__LINE__)
         aice_x(:,:,:) = c0
         allocate (aicen_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory aicen', &
            file=__FILE__, line=__LINE__)
         aicen_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (aice_x1(nx_block,ny_block,max_blocks), &
                      aice_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 aice', &
               file=__FILE__, line=__LINE__)
            aice_x1(:,:,:) = c0
            aice_x2(:,:,:) = c0
         endif
      endif

      if (do_vice_x) then
         allocate (vice_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vice', &
            file=__FILE__, line=__LINE__)
         vice_x(:,:,:) = c0
         allocate (vicen_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vicen', &
            file=__FILE__, line=__LINE__)
         vicen_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (vice_x1(nx_block,ny_block,max_blocks), &
                      vice_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 vice', &
               file=__FILE__, line=__LINE__)
            vice_x1(:,:,:) = c0
            vice_x2(:,:,:) = c0
         endif
      endif

      if (do_vsno_x) then
         allocate (vsno_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vsno', &
            file=__FILE__, line=__LINE__)
         vsno_x(:,:,:) = c0
         allocate (vsnon_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vsnon', &
            file=__FILE__, line=__LINE__)
         vsnon_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (vsno_x1(nx_block,ny_block,max_blocks), &
                      vsno_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 vsno', &
               file=__FILE__, line=__LINE__)
            vsno_x1(:,:,:) = c0
            vsno_x2(:,:,:) = c0
         endif
      endif

      if (do_hice_x) then
         ! read hice_x but then convert to vicen_x for restoring
         allocate (hice_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory hice', &
            file=__FILE__, line=__LINE__)
         hice_x(:,:,:) = c0
         allocate (vicen_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vicen', &
            file=__FILE__, line=__LINE__)
         vicen_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (hice_x1(nx_block,ny_block,max_blocks), &
                      hice_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 hice', &
               file=__FILE__, line=__LINE__)
            hice_x1(:,:,:) = c0
            hice_x2(:,:,:) = c0
         endif
      endif

      if (do_hsno_x) then
         ! read hsno_x but then convert to vsnon_x for restoring
         allocate (hsno_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory hsno', &
            file=__FILE__, line=__LINE__)
         hsno_x(:,:,:) = c0
         allocate (vsnon_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vsnon', &
            file=__FILE__, line=__LINE__)
         vsnon_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (hsno_x1(nx_block,ny_block,max_blocks), &
                      hsno_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 hsno', &
               file=__FILE__, line=__LINE__)
            hsno_x1(:,:,:) = c0
            hsno_x2(:,:,:) = c0
         endif
      endif

      if (do_trcr_x) then
         allocate (trcr_x(nx_block,ny_block,ntrcr,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory trcr', &
            file=__FILE__, line=__LINE__)
         trcr_x(:,:,:,:) = c0
         allocate (trcrn_x(nx_block,ny_block,ntrcr,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory trcrn', &
            file=__FILE__, line=__LINE__)
         trcrn_x(:,:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (trcr_x1(nx_block,ny_block,ntrcr,max_blocks), &
                      trcr_x2(nx_block,ny_block,ntrcr,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 trcr', &
               file=__FILE__, line=__LINE__)
            trcr_x1(:,:,:,:) = c0
            trcr_x2(:,:,:,:) = c0
         endif
      endif

      if (do_uvel_x) then
         allocate (uvel_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory uvel', &
            file=__FILE__, line=__LINE__)
         uvel_x(:,:,:) = c0
         if (x_data == 'files') then
            allocate (uvel_x1(nx_block,ny_block,max_blocks), &
                      uvel_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 uvel', &
               file=__FILE__, line=__LINE__)
            uvel_x1(:,:,:) = c0
            uvel_x2(:,:,:) = c0
         endif
      endif

      if (do_vvel_x) then
         allocate (vvel_x(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vvel', &
            file=__FILE__, line=__LINE__)
         vvel_x(:,:,:) = c0
         if (x_data == 'files') then
            allocate (vvel_x1(nx_block,ny_block,max_blocks), &
                      vvel_x2(nx_block,ny_block,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 vvel', &
               file=__FILE__, line=__LINE__)
            vvel_x1(:,:,:) = c0
            vvel_x2(:,:,:) = c0
         endif
      endif

      if (do_aicen_x) then
         allocate (aicen_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory aicen', &
            file=__FILE__, line=__LINE__)
         aicen_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (aicen_x1(nx_block,ny_block,ncat,max_blocks), &
                      aicen_x2(nx_block,ny_block,ncat,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 aicen', &
               file=__FILE__, line=__LINE__)
            aicen_x1(:,:,:,:) = c0
            aicen_x2(:,:,:,:) = c0
         endif
      endif

      if (do_vicen_x) then
         allocate (vicen_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vicen', &
            file=__FILE__, line=__LINE__)
         vicen_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (vicen_x1(nx_block,ny_block,ncat,max_blocks), &
                      vicen_x2(nx_block,ny_block,ncat,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 vicen', &
               file=__FILE__, line=__LINE__)
            vicen_x1(:,:,:,:) = c0
            vicen_x2(:,:,:,:) = c0
         endif
      endif

      if (do_vsnon_x) then
         allocate (vsnon_x(nx_block,ny_block,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory vsnon', &
            file=__FILE__, line=__LINE__)
         vsnon_x(:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (vsnon_x1(nx_block,ny_block,ncat,max_blocks), &
                      vsnon_x2(nx_block,ny_block,ncat,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 vsnon', &
               file=__FILE__, line=__LINE__)
            vsnon_x1(:,:,:,:) = c0
            vsnon_x2(:,:,:,:) = c0
         endif
      endif

      if (do_trcrn_x) then
         allocate (trcrn_x(nx_block,ny_block,ntrcr,ncat,max_blocks), stat=ierr)
         if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory trcrn', &
            file=__FILE__, line=__LINE__)
         trcrn_x(:,:,:,:,:) = c0
         if (x_data == 'files') then
            allocate (trcrn_x1(nx_block,ny_block,ntrcr,ncat,max_blocks), &
                      trcrn_x2(nx_block,ny_block,ntrcr,ncat,max_blocks), stat=ierr)
            if (ierr/=0) call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: Out of memory12 trcrn', &
               file=__FILE__, line=__LINE__)
            trcrn_x1(:,:,:,:,:) = c0
            trcrn_x2(:,:,:,:,:) = c0
         endif
      endif

   end subroutine ice_restoring_setup

!=======================================================================
! Sets data arrays from individual restart files
! No time interpolation, one file per timestep

   subroutine ice_restoring_data_snapshots(x_option, &
           x_file, x_cycling)

      character(len=*), intent(in) :: &
         x_option, & ! called for string
         x_file,   & ! file base
         x_cycling   ! cycling option

      ! local

      logical (kind=log_kind) :: &
         do_aice_x,  & ! flag for aice_x
         do_vice_x,  & ! flag for vice_x
         do_vsno_x,  & ! flag for vsno_x
         do_hice_x,  & ! flag for hice_x
         do_hsno_x,  & ! flag for hsno_x
         do_uvel_x,  & ! flag for uvel_x
         do_vvel_x,  & ! flag for vvel_x
         do_trcr_x,  & ! flag for trcr_x
         do_aicen_x, & ! flag for aicen_x
         do_vicen_x, & ! flag for vicen_x
         do_vsnon_x, & ! flag for vsnon_x
         do_trcrn_x    ! flag for trcrn_x

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         aice_x,  & ! concentration of ice
         vice_x,  & ! volume per unit area of ice          (m)
         vsno_x,  & ! volume per unit area of snow         (m)
         hice_x,  & ! ice thickness                        (m)
         hsno_x     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         uvel_x,  & ! u velocity
         vvel_x     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         trcr_x     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         aicen_x, & ! concentration of ice per category
         vicen_x, & ! volume per unit area of ice per cat  (m)
         vsnon_x    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), pointer :: &
         trcrn_x    ! tracers per category

      integer(kind=int_kind) :: &
         m                   ! counters

      character (char_len_long) :: &
         filebase, &         ! base filename
         datafile            ! data file to be read

      logical (kind=log_kind) :: &
         x_ext, &            ! extended file flag
         exists              ! file existance flag

      character(len=*), parameter :: subname = '(ice_restoring_data_snapshots)'

      if (trim(x_option) == 'restore') then
         do_aice_x = do_aice_restore
         do_vice_x = do_vice_restore
         do_vsno_x = do_vsno_restore
         do_hice_x = do_hice_restore
         do_hsno_x = do_hsno_restore
         do_uvel_x = do_uvel_restore
         do_vvel_x = do_vvel_restore
         do_trcr_x = do_trcr_restore
         do_aicen_x = do_aicen_restore
         do_vicen_x = do_vicen_restore
         do_vsnon_x = do_vsnon_restore
         do_trcrn_x = do_trcrn_restore
         aice_x => aice_restore
         vice_x => vice_restore
         vsno_x => vsno_restore
         hice_x => hice_restore
         hsno_x => hsno_restore
         uvel_x => uvel_restore
         vvel_x => vvel_restore
         trcr_x => trcr_restore
         aicen_x => aicen_restore
         vicen_x => vicen_restore
         vsnon_x => vsnon_restore
         trcrn_x => trcrn_restore
         x_ext = restore_ext
      elseif (trim(x_option) == 'setboundary') then
         do_aice_x = do_aice_setboundary
         do_vice_x = do_vice_setboundary
         do_vsno_x = do_vsno_setboundary
         do_hice_x = do_hice_setboundary
         do_hsno_x = do_hsno_setboundary
         do_uvel_x = do_uvel_setboundary
         do_vvel_x = do_vvel_setboundary
         do_trcr_x = do_trcr_setboundary
         do_aicen_x = do_aicen_setboundary
         do_vicen_x = do_vicen_setboundary
         do_vsnon_x = do_vsnon_setboundary
         do_trcrn_x = do_trcrn_setboundary
         aice_x => aice_setboundary
         vice_x => vice_setboundary
         vsno_x => vsno_setboundary
         hice_x => hice_setboundary
         hsno_x => hsno_setboundary
         uvel_x => uvel_setboundary
         vvel_x => vvel_setboundary
         trcr_x => trcr_setboundary
         aicen_x => aicen_setboundary
         vicen_x => vicen_setboundary
         vsnon_x => vsnon_setboundary
         trcrn_x => trcrn_setboundary
         x_ext = .true.
      else
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: x_option not supported ', &
            file=__FILE__, line=__LINE__)
      endif

      if (my_task == master_task) then
         filebase = x_file
         ! look for model date file
         write(datafile,'(a,i4.4,i2.2,i2.2,i5.5,a)') trim(filebase),myear,mmonth,mday,msec,'.nc'
         inquire(file=trim(datafile), exist=exists)

         if (.not.exists .and. x_cycling == 'annual') then
            ! check for a year 1 file first
            write(datafile,'(a,i4.4,i2.2,i2.2,i5.5,a)') trim(filebase),1,mmonth,mday,msec,'.nc'
            inquire(file=trim(datafile), exist=exists)
            ! check for years near the model year
            m = max(myear-100,1)
            do while (.not.exists .and. m <= min(myear+100,9999))
               write(datafile,'(a,i4.4,i2.2,i2.2,i5.5,a)') trim(filebase),m,mmonth,mday,msec,'.nc'
               inquire(file=trim(datafile), exist=exists)
               m = m + 1
            enddo
            ! check for all years 1 to 9999
            m = 1
            do while (.not.exists .and. m <= 9999)
               write(datafile,'(a,i4.4,i2.2,i2.2,i5.5,a)') trim(filebase),m,mmonth,mday,msec,'.nc'
               inquire(file=trim(datafile), exist=exists)
               m = m + 1
            enddo
         endif

         if (.not.exists) then
            call abort_ice(error_message=subname//' ERROR: file does not exist '//trim(datafile), &
               file=__FILE__, line=__LINE__)
         endif
      endif

      call broadcast_scalar(datafile, master_task)

      call ice_restoring_readdata(trim(datafile), 1, &
         do_aice=do_aice_x, do_vice=do_vice_x, do_vsno=do_vsno_x, &
         do_hice=do_hice_x, do_hsno=do_hsno_x, &
         do_uvel=do_uvel_x, do_vvel=do_vvel_x, do_trcr=do_trcr_x, &
         do_aicen=do_aicen_x, do_vicen=do_vicen_x, do_vsnon=do_vsnon_x, &
         do_trcrn=do_trcrn_x, &
         aice=aice_x, vice=vice_x, vsno=vsno_x, &
         hice=hice_x, hsno=hsno_x, &
         uvel=uvel_x, vvel=vvel_x, trcr=trcr_x, &
         aicen=aicen_x, vicen=vicen_x, vsnon=vsnon_x, &
         trcrn=trcrn_x, file_ext=x_ext)

   end subroutine ice_restoring_data_snapshots

!=======================================================================
! Sets time axis for forcing files

   subroutine ice_restoring_data_timeaxis(x_option, &
              num_x_files, x_files_list, &
              x_files_timevalu, &
              x_files_timesize, &
              x_files_timefile, &
              x_files_timeindx, &
              x_files_timedate)

#ifdef USE_NETCDF
      use netcdf
#endif

      character(len=*), intent(in) :: &
         x_option      ! called for string

      integer (kind=int_kind), intent(inout) ::  &
         num_x_files   ! number of elements in x_files

      character(len=*), dimension(:), intent(in) :: &
         x_files_list       ! x data files

      real (kind=dbl_kind), dimension(:), allocatable, intent(inout) :: &
         x_files_timevalu    ! time values on x_files_list

      integer (kind=int_kind), intent(inout) ::  &
         x_files_timesize    ! number of elements in the time axis

      integer (kind=int_kind), dimension(:), allocatable, intent(inout) :: &
         x_files_timefile, & ! file this time value is associated with
         x_files_timeindx    ! index on file this time value is associated with

      character(len=*), dimension(:), allocatable, intent(inout) :: &
         x_files_timedate    ! date values on x_files_list yyyymmddsssss

      ! Local variables
      integer :: m, n, csiz0, csiz1
      integer :: yy1, mm1, dd1, ss1  ! time axis date
      integer :: yy2, mm2, dd2, ss2  ! time axis date
      real (kind=dbl_kind) :: dtime
      integer :: status, ncid
      integer :: time_varid, time_len
      integer :: var_ndims, var_dimid(1)
      character (char_len_long) :: &
         local_timeunit, &  ! time unit of x files
         local_timecal      ! time calendar on x files
      real (kind=dbl_kind),allocatable :: rtemp(:)
      integer (kind=int_kind),allocatable :: itemp(:)
      character (len=char_len_long),allocatable :: ctemp(:)

      character(len=*), parameter :: subname = '(ice_restoring_data_timeaxis)'

#ifdef USE_NETCDF
      if (allocated(x_files_timevalu)) then
         call abort_ice(subname//' '//trim(x_option)//' ERROR: x_files_timevalu is already allocated ', &
            file=__FILE__, line=__LINE__)
      endif

      ! read time axis on master
      if (my_task == master_task) then
         do n = 1,num_x_files
            call ice_open_nc(x_files_list(n), ncid)
            ! get time info
            status = nf90_inq_varid(ncid, "time", time_varid)
            call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot find variable time in '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)
            status = nf90_inquire_variable(ncid, time_varid, ndims=var_ndims)
            call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot inquire variable in '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)
            if (var_ndims /= 1) then
               call abort_ice(subname//' '//trim(x_option)//' ERROR: time axis must be 1 dimensional in '//trim(x_files_list(n)), &
                  file=__FILE__, line=__LINE__)
            endif
            status = nf90_inquire_variable(ncid, time_varid, dimids=var_dimid)
            call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot inquire variable in  '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)
            status = nf90_inquire_dimension(ncid, var_dimid(1), len=time_len)
            call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot inquire dimension in  '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)
            ! get attributes
            local_timeunit = ' '
            status = nf90_get_att(ncid, time_varid, "units", local_timeunit)
            call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot acquire units in  '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)
            local_timecal = ' '
            status = nf90_get_att(ncid, time_varid, "calendar", local_timecal)
            call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot acquire calendar in  '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)

            if (time_len > 0) then
               if (.not. allocated(x_files_timevalu)) then
                  ! first file, get time values
                  csiz0 = 0
                  csiz1 = csiz0 + time_len
                  allocate(x_files_timevalu(csiz1))
                  allocate(x_files_timefile(csiz1))
                  allocate(x_files_timeindx(csiz1))
                  allocate(x_files_timedate(csiz1))
               else
                  ! more files
                  csiz0 = size(x_files_timevalu)
                  csiz1 = csiz0 + time_len
                  ! timevalu
                  allocate(rtemp(csiz0))
                  rtemp(:) = x_files_timevalu(:)
                  deallocate(x_files_timevalu)
                  allocate(x_files_timevalu(csiz1))
                  x_files_timevalu(1:csiz0) = rtemp(1:csiz0)
                  deallocate(rtemp)
                  ! timefile
                  allocate(itemp(csiz0))
                  itemp(:) = x_files_timefile(:)
                  deallocate(x_files_timefile)
                  allocate(x_files_timefile(csiz1))
                  x_files_timefile(1:csiz0) = itemp(1:csiz0)
                  deallocate(itemp)
                  ! timeindx
                  allocate(itemp(csiz0))
                  itemp(:) = x_files_timeindx(:)
                  deallocate(x_files_timeindx)
                  allocate(x_files_timeindx(csiz1))
                  x_files_timeindx(1:csiz0) = itemp(1:csiz0)
                  deallocate(itemp)
                  ! timedate
                  allocate(ctemp(csiz0))
                  ctemp(:) = x_files_timedate(:)
                  deallocate(x_files_timedate)
                  allocate(x_files_timedate(csiz1))
                  x_files_timedate(1:csiz0) = ctemp(1:csiz0)
                  deallocate(ctemp)
               endif

               status = nf90_get_var(ncid, time_varid, x_files_timevalu(csiz0+1:csiz1))
               call ice_check_nc(status, subname//' '//trim(x_option)//' ERROR: Cannot read time axis in  '//trim(x_files_list(n)), &
                              file=__FILE__, line=__LINE__)

               do m = 1,time_len
                  x_files_timefile(csiz0+m) = n
                  x_files_timeindx(csiz0+m) = m
                  call ice_restoring_setdate(x_files_timevalu(csiz0+m),local_timeunit,local_timecal, &
                                             x_files_timedate(csiz0+m))
                  if (csiz0+m > 1) then
                     read(x_files_timedate(csiz0+m-1)(1:4 ),*) yy1
                     read(x_files_timedate(csiz0+m-1)(5:6 ),*) mm1
                     read(x_files_timedate(csiz0+m-1)(7:8 ),*) dd1
                     read(x_files_timedate(csiz0+m-1)(9:13),*) ss1
                     read(x_files_timedate(csiz0+m)  (1:4 ),*) yy2
                     read(x_files_timedate(csiz0+m)  (5:6 ),*) mm2
                     read(x_files_timedate(csiz0+m)  (7:8 ),*) dd2
                     read(x_files_timedate(csiz0+m)  (9:13),*) ss2
                     call calendar_date2time(yy2,mm2,dd2,ss2,dtime,yy1,mm1,dd1,ss1)
                     if (dtime <= 0) then
                        write(nu_diag,*) subname//' '//trim(x_option)//' ERROR: time axis1 ',csiz0+m-1,yy1,mm1,dd1,ss1
                        write(nu_diag,*) subname//' '//trim(x_option)//' ERROR: time axis2 ',csiz0+m  ,yy2,mm2,dd2,ss2
                        call abort_ice(subname//' '//trim(x_option)//' ERROR: time axis must increasing in '//trim(x_files_list(n)), &
                           file=__FILE__, line=__LINE__)
                     endif
                  endif
               enddo

            endif  ! time_len > 0

            call ice_close_nc(ncid)
         enddo  ! x_files_list

         ! write out time axis info
         if (debug_restore) then
            if (csiz1 < 20) then
               do m = 1, csiz1
                  write(nu_diag,'(2a,3i4,1x,a)') subname,' time axis ',m,x_files_timefile(m),x_files_timeindx(m), &
                                                 trim(x_files_timedate(m))
               enddo
            else
               do m = 1, 8
                  write(nu_diag,'(2a,3i4,1x,a)') subname,' time axis ',m,x_files_timefile(m),x_files_timeindx(m), &
                                                 trim(x_files_timedate(m))
               enddo
               do m = csiz1-7, csiz1
                  write(nu_diag,'(2a,3i4,1x,a)') subname,' time axis ',m,x_files_timefile(m),x_files_timeindx(m), &
                                                 trim(x_files_timedate(m))
               enddo
            endif
         endif

      endif  ! master_task

      ! broadcast time axis to other tasks
      call broadcast_scalar(csiz1, master_task)
      x_files_timesize = csiz1
      if (my_task /= master_task) then
         allocate(x_files_timevalu(csiz1))
         allocate(x_files_timefile(csiz1))
         allocate(x_files_timeindx(csiz1))
         allocate(x_files_timedate(csiz1))
      endif
      call broadcast_array(x_files_timevalu, master_task)
      call broadcast_array(x_files_timefile, master_task)
      call broadcast_array(x_files_timeindx, master_task)
      call broadcast_array(x_files_timedate, master_task)

#else
      call abort_ice(subname//' '//trim(x_option)//' ERROR: USE_NETCDF cpp not defined', &
         file=__FILE__, line=__LINE__)
#endif

   end subroutine ice_restoring_data_timeaxis

!=======================================================================
! Read and interpolate forcing data

   subroutine ice_restoring_data_interpolate(x_option, &
              x_on, x_cycling, x_files_list, &
              tindex_x, &
              x_files_timesize, &
              x_files_timefile, &
              x_files_timeindx, &
              x_files_timedate)

      character(len=*), intent(in) :: &
         x_option,         & ! called for string
         x_cycling           ! cycling option

      character(len=*), dimension(:), intent(in) :: &
         x_files_list        ! x data files

      logical (kind=log_kind), intent(inout) :: &
         x_on                ! whether forcing is on

      integer (kind=int_kind), intent(inout) ::  &
         tindex_x,         & ! nearest higher index in time axis
         x_files_timesize    ! number of elements in the time axis

      integer (kind=int_kind), dimension(:), allocatable, intent(inout) :: &
         x_files_timefile, & ! file this time value is associated with
         x_files_timeindx    ! index on file this time value is associated with

      character (len=*), dimension(:), allocatable, intent(inout) :: &
         x_files_timedate    ! date values on x_files_list yyyymmddsssss

      ! local

      integer (kind=int_kind) :: &
         m,                  & ! counters
         yy1, mm1, dd1, ss1, & ! time axis date
         yy2, mm2, dd2, ss2, & ! time axis date
         startyy, startmm, startdd, startss, & ! start date
         stopyy , stopmm , stopdd , stopss , & ! stop date
         ntime, ntimem1,     & ! closest higher and lower time axis entry
         datafileindx          ! data file index to be read

      real (kind=dbl_kind) :: &
         wgt1, wgt2,         & ! time interoplation weights
         atime, atime1, atime2 ! time diff in secs

      character (char_len_long) :: &
         datafile              ! data file to be read

      logical (kind=log_kind) :: &
         foundtime, &          ! found time flag
         startflag, &          ! start date is active
         stopflag, &           ! stop date is active
         x_ext                 ! extended file flag

      logical (kind=log_kind) :: &
         do_aice_x,  & ! flag for aice_x
         do_vice_x,  & ! flag for vice_x
         do_vsno_x,  & ! flag for vsno_x
         do_hice_x,  & ! flag for hice_x
         do_hsno_x,  & ! flag for hsno_x
         do_uvel_x,  & ! flag for uvel_x
         do_vvel_x,  & ! flag for vvel_x
         do_trcr_x,  & ! flag for trcr_x
         do_aicen_x, & ! flag for aicen_x
         do_vicen_x, & ! flag for vicen_x
         do_vsnon_x, & ! flag for vsnon_x
         do_trcrn_x    ! flag for trcrn_x

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         aice_x,  & ! concentration of ice
         vice_x,  & ! volume per unit area of ice          (m)
         vsno_x,  & ! volume per unit area of snow         (m)
         hice_x,  & ! ice thickness                        (m)
         hsno_x     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         uvel_x,  & ! u velocity
         vvel_x     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         trcr_x     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         aicen_x, & ! concentration of ice per category
         vicen_x, & ! volume per unit area of ice per cat  (m)
         vsnon_x    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), pointer :: &
         trcrn_x    ! tracers per category

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         aice_x1, aice_x2,   & ! concentration of ice
         vice_x1, vice_x2,   & ! volume per unit area of ice          (m)
         vsno_x1, vsno_x2,   & ! volume per unit area of snow         (m)
         hice_x1, hice_x2,   & ! ice thickness                        (m)
         hsno_x1, hsno_x2      ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         uvel_x1, uvel_x2,   & ! u velocity
         vvel_x1, vvel_x2      ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         trcr_x1, trcr_x2      ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         aicen_x1, aicen_x2, & ! concentration of ice per category
         vicen_x1, vicen_x2, & ! volume per unit area of ice per cat  (m)
         vsnon_x1, vsnon_x2    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), pointer :: &
         trcrn_x1, trcrn_x2    ! tracers per category

      character(len=*), parameter :: subname = '(ice_restoring_data_interpolate)'

      ! setup local data

      if (trim(x_option) == 'restore') then
         startflag  = restore_startflag
         startyy    = restore_startyy
         startmm    = restore_startmm
         startdd    = restore_startdd
         startss    = restore_startss
         stopflag   = restore_stopflag
         stopyy     = restore_stopyy
         stopmm     = restore_stopmm
         stopdd     = restore_stopdd
         stopss     = restore_stopss
         do_aice_x  = do_aice_restore
         do_vice_x  = do_vice_restore
         do_vsno_x  = do_vsno_restore
         do_hice_x  = do_hice_restore
         do_hsno_x  = do_hsno_restore
         do_uvel_x  = do_uvel_restore
         do_vvel_x  = do_vvel_restore
         do_trcr_x  = do_trcr_restore
         do_aicen_x = do_aicen_restore
         do_vicen_x = do_vicen_restore
         do_vsnon_x = do_vsnon_restore
         do_trcrn_x = do_trcrn_restore
         aice_x => aice_restore
         vice_x => vice_restore
         vsno_x => vsno_restore
         hice_x => hice_restore
         hsno_x => hsno_restore
         uvel_x => uvel_restore
         vvel_x => vvel_restore
         trcr_x => trcr_restore
         aicen_x => aicen_restore
         vicen_x => vicen_restore
         vsnon_x => vsnon_restore
         trcrn_x => trcrn_restore
         aice_x1 => aice_restore1; aice_x2 => aice_restore2
         vice_x1 => vice_restore1; vice_x2 => vice_restore2
         vsno_x1 => vsno_restore1; vsno_x2 => vsno_restore2
         hice_x1 => hice_restore1; hice_x2 => hice_restore2
         hsno_x1 => hsno_restore1; hsno_x2 => hsno_restore2
         uvel_x1 => uvel_restore1; uvel_x2 => uvel_restore2
         vvel_x1 => vvel_restore1; vvel_x2 => vvel_restore2
         trcr_x1 => trcr_restore1; trcr_x2 => trcr_restore2
         aicen_x1 => aicen_restore1; aicen_x2 => aicen_restore2
         vicen_x1 => vicen_restore1; vicen_x2 => vicen_restore2
         vsnon_x1 => vsnon_restore1; vsnon_x2 => vsnon_restore2
         trcrn_x1 => trcrn_restore1; trcrn_x2 => trcrn_restore2
         x_ext = restore_ext
      elseif (trim(x_option) == 'setboundary') then
         startflag  = setboundary_startflag
         startyy    = setboundary_startyy
         startmm    = setboundary_startmm
         startdd    = setboundary_startdd
         startss    = setboundary_startss
         stopflag   = setboundary_stopflag
         stopyy     = setboundary_stopyy
         stopmm     = setboundary_stopmm
         stopdd     = setboundary_stopdd
         stopss     = setboundary_stopss
         do_aice_x  = do_aice_setboundary
         do_vice_x  = do_vice_setboundary
         do_vsno_x  = do_vsno_setboundary
         do_hice_x  = do_hice_setboundary
         do_hsno_x  = do_hsno_setboundary
         do_uvel_x  = do_uvel_setboundary
         do_vvel_x  = do_vvel_setboundary
         do_trcr_x  = do_trcr_setboundary
         do_aicen_x = do_aicen_setboundary
         do_vicen_x = do_vicen_setboundary
         do_vsnon_x = do_vsnon_setboundary
         do_trcrn_x = do_trcrn_setboundary
         aice_x => aice_setboundary
         vice_x => vice_setboundary
         vsno_x => vsno_setboundary
         hice_x => hice_setboundary
         hsno_x => hsno_setboundary
         uvel_x => uvel_setboundary
         vvel_x => vvel_setboundary
         trcr_x => trcr_setboundary
         aicen_x => aicen_setboundary
         vicen_x => vicen_setboundary
         vsnon_x => vsnon_setboundary
         trcrn_x => trcrn_setboundary
         aice_x1 => aice_setboundary1; aice_x2 => aice_setboundary2
         vice_x1 => vice_setboundary1; vice_x2 => vice_setboundary2
         vsno_x1 => vsno_setboundary1; vsno_x2 => vsno_setboundary2
         hice_x1 => hice_setboundary1; hice_x2 => hice_setboundary2
         hsno_x1 => hsno_setboundary1; hsno_x2 => hsno_setboundary2
         uvel_x1 => uvel_setboundary1; uvel_x2 => uvel_setboundary2
         vvel_x1 => vvel_setboundary1; vvel_x2 => vvel_setboundary2
         trcr_x1 => trcr_setboundary1; trcr_x2 => trcr_setboundary2
         aicen_x1 => aicen_setboundary1; aicen_x2 => aicen_setboundary2
         vicen_x1 => vicen_setboundary1; vicen_x2 => vicen_setboundary2
         vsnon_x1 => vsnon_setboundary1; vsnon_x2 => vsnon_setboundary2
         trcrn_x1 => trcrn_setboundary1; trcrn_x2 => trcrn_setboundary2
         x_ext = .true.
      else
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: x_option not supported ', &
            file=__FILE__, line=__LINE__)
      endif

      ! check start and stop dates

      x_on = .true.
      if (startflag) then
         call calendar_date2time(myear,mmonth,mday,msec,atime,startyy,startmm,startdd,startss)
         if (atime < c0) then
            x_on = .false.
            if (debug_restore .and. my_task == master_task) then
               write(nu_diag,'(2a,4i6)') subname,' starttime restore off mdate',myear,mmonth,mday,msec
!               write(nu_diag,'(2a,4i6)') subname,' starttime restore off sdate',startyy,startmm,startdd,startss
!               write(nu_diag,'(2a,g21.10)') subname,' starttime restore off atime',atime
            endif
         endif
      endif
      if (stopflag) then
         call calendar_date2time(myear,mmonth,mday,msec,atime,stopyy,stopmm,stopdd,stopss)
         if (atime > c0) then
            x_on = .false.
            if (debug_restore .and. my_task == master_task) then
               write(nu_diag,'(2a,4i6)') subname,' stoptime restore off mdate',myear,mmonth,mday,msec
!               write(nu_diag,'(2a,4i6)') subname,' stoptime restore off sdate',stopyy,stopmm,stopdd,stopss
!               write(nu_diag,'(2a,g21.10)') subname,' stoptime restore off atime',atime
            endif
         endif
      endif

   if (x_on) then

      ! Know time axis is monotonically increasing, find closest higher time in time axis
      ! Start search with current index
      ! Initial value of tindex_x = 0
      ! Support annual cycling, treat wrap-around special, ignore forcing data year
      ! Support extend cycling, extending lowest and highest time axis data indefinitely

      ntime = tindex_x
      atime = -1.0e36
      m = max(ntime,1)
      foundtime = .false.
      do while (m <= x_files_timesize .and. atime <= 0)
         if (x_cycling == 'annual') then
            yy1 = myear    ! treat the input data as current model year
         else
            read(x_files_timedate(m)(1:4 ),*) yy1
         endif
         read(x_files_timedate(m)(5:6 ),*) mm1
         read(x_files_timedate(m)(7:8 ),*) dd1
         read(x_files_timedate(m)(9:13),*) ss1
         call calendar_date2time(yy1,mm1,dd1,ss1,atime,myear,mmonth,mday,msec)
         if (atime >= c0) then
            if (m > 1) then
               foundtime = .true.
            elseif (m == 1 .and. atime == c0) then
               ! want to set foundtime only if time is within the time axis
               foundtime = .true.
            endif
            ntime = m
            ntimem1 = ntime - 1
         endif
         m = m + 1
      enddo

      ! If a reasonable time was found, ntime is set and foundtime=true
      ! If annual cycling, there should always be valid forcing data so address cycling
      ! Otherwise, if two surrounding times were not found, then abort

      if (x_cycling == 'annual') then  ! there should always be data
         yy1 = myear
         yy2 = myear
         if (m == x_files_timesize+1) then    ! cycle data end of cycle
            ntime = 1
            yy2 = myear + 1
            ntimem1 = x_files_timesize
            yy1 = myear
         elseif (ntime == 1) then      ! cycle data start of cycle
            yy2 = myear
            ntimem1 = x_files_timesize
            yy1 = myear - 1
         endif
      elseif (x_cycling == 'extend') then  ! always extend the data
         if (m == x_files_timesize+1) then    ! extend data end of cycle
            ntime = x_files_timesize
            ntimem1 = ntime
         elseif (ntime == 1) then      ! extend data start of cycle
            ntimem1 = ntime
         endif
      elseif (x_cycling == 'none') then  ! did not find valid data
         if (.not.foundtime) then
            call abort_ice(subname//' ERROR: failed to find valid times in time axis ', &
                           file=__FILE__, line=__LINE__)
         endif
      endif

      ! If the time index upper value has changed, copy or read lower data and read the upper data
      ! If ntime is invalid, code has already aborted
      ! If its the first time through here, then tindex_x hasn't been set yet
      ! and the value is still 0 so it will read lower and upper

      if (ntime /= tindex_x) then
         ! update lower and upper data, ignore lower data if ntimem1 == ntime
         if (ntimem1 /= ntime) then
            if (ntimem1 == tindex_x) then
               ! copy upper data to lower data
               if (do_aice_x) aice_x1(:,:,:) = aice_x2(:,:,:)
               if (do_vice_x) vice_x1(:,:,:) = vice_x2(:,:,:)
               if (do_vsno_x) vsno_x1(:,:,:) = vsno_x2(:,:,:)
               if (do_hice_x) hice_x1(:,:,:) = hice_x2(:,:,:)
               if (do_hsno_x) hsno_x1(:,:,:) = hsno_x2(:,:,:)
               if (do_uvel_x) uvel_x1(:,:,:) = uvel_x2(:,:,:)
               if (do_vvel_x) vvel_x1(:,:,:) = vvel_x2(:,:,:)
               if (do_trcr_x) trcr_x1(:,:,:,:) = trcr_x2(:,:,:,:)
               if (do_aicen_x) aicen_x1(:,:,:,:) = aicen_x2(:,:,:,:)
               if (do_vicen_x) vicen_x1(:,:,:,:) = vicen_x2(:,:,:,:)
               if (do_vsnon_x) vsnon_x1(:,:,:,:) = vsnon_x2(:,:,:,:)
               if (do_trcrn_x) trcrn_x1(:,:,:,:,:) = trcrn_x2(:,:,:,:,:)
               if (debug_restore .and. my_task == master_task) then
                  write(nu_diag,*) subname,' copy upper to lower '
               endif
            else
               ! read lower data
               datafile = x_files_list(x_files_timefile(ntimem1))
               datafileindx = x_files_timeindx(ntimem1)
               if (debug_restore .and. my_task == master_task) then
                  write(nu_diag,*) subname,' read lower '//trim(datafile),datafileindx
               endif
               call ice_restoring_readdata(trim(datafile), datafileindx, &
                  do_aice=do_aice_x, do_vice=do_vice_x, do_vsno=do_vsno_x, &
                  do_hice=do_hice_x, do_hsno=do_hsno_x, &
                  do_uvel=do_uvel_x, do_vvel=do_vvel_x, do_trcr=do_trcr_x, &
                  do_aicen=do_aicen_x, do_vicen=do_vicen_x, do_vsnon=do_vsnon_x, &
                  do_trcrn=do_trcrn_x, &
                  aice=aice_x1, vice=vice_x1, vsno=vsno_x1, &
                  hice=hice_x1, hsno=hsno_x1, &
                  uvel=uvel_x1, vvel=vvel_x1, trcr=trcr_x1, &
                  aicen=aicen_x1, vicen=vicen_x1, vsnon=vsnon_x1, &
                  trcrn=trcrn_x1, file_ext=x_ext)
            endif
         endif

         ! read upper data
         datafile = x_files_list(x_files_timefile(ntime))
         datafileindx = x_files_timeindx(ntime)
         if (debug_restore .and. my_task == master_task) then
            write(nu_diag,*) subname,' read upper '//trim(datafile),datafileindx
         endif
         if (ntime == ntimem1) then   ! extended data, read directly to interpolation
            call ice_restoring_readdata(trim(datafile), datafileindx, &
               do_aice=do_aice_x, do_vice=do_vice_x, do_vsno=do_vsno_x, &
               do_hice=do_hice_x, do_hsno=do_hsno_x, &
               do_uvel=do_uvel_x, do_vvel=do_vvel_x, do_trcr=do_trcr_x, &
               do_aicen=do_aicen_x, do_vicen=do_vicen_x, do_vsnon=do_vsnon_x, &
               do_trcrn=do_trcrn_x, &
               aice=aice_x, vice=vice_x, vsno=vsno_x, &
               hice=hice_x, hsno=hsno_x, &
               uvel=uvel_x, vvel=vvel_x, trcr=trcr_x, &
               aicen=aicen_x, vicen=vicen_x, vsnon=vsnon_x, &
               trcrn=trcrn_x, file_ext=x_ext)
         else
            call ice_restoring_readdata(trim(datafile), datafileindx, &
               do_aice=do_aice_x, do_vice=do_vice_x, do_vsno=do_vsno_x, &
               do_hice=do_hice_x, do_hsno=do_hsno_x, &
               do_uvel=do_uvel_x, do_vvel=do_vvel_x, do_trcr=do_trcr_x, &
               do_aicen=do_aicen_x, do_vicen=do_vicen_x, do_vsnon=do_vsnon_x, &
               do_trcrn=do_trcrn_x, &
               aice=aice_x2, vice=vice_x2, vsno=vsno_x2, &
               hice=hice_x2, hsno=hsno_x2, &
               uvel=uvel_x2, vvel=vvel_x2, trcr=trcr_x2, &
               aicen=aicen_x2, vicen=vicen_x2, vsnon=vsnon_x2, &
               trcrn=trcrn_x2, file_ext=x_ext)
         endif

         ! now finally update tindex_x
         tindex_x = ntime
         if (debug_restore .and. my_task == master_task) then
            write(nu_diag,'(2a,i4,1x,a)') subname,' next higher time updated to ', &
               tindex_x,trim(x_files_timedate(tindex_x))
         endif
      endif

      ! time interpolate
      ! if annual cycling, year of forcing data should be ignored and yy1 and yy2 has already been set
      ! if extended data and at ends of dataset, then data is already read

      if (ntime /= ntimem1) then
         if (x_cycling /= 'annual') then
            ! annual cycling yy1 and yy2 set above
            read(x_files_timedate(ntimem1)(1:4 ),*) yy1
            read(x_files_timedate(ntime  )(1:4 ),*) yy2
         endif
         read(x_files_timedate(ntimem1)(5:6 ),*) mm1
         read(x_files_timedate(ntimem1)(7:8 ),*) dd1
         read(x_files_timedate(ntimem1)(9:13),*) ss1
         call calendar_date2time(myear,mmonth,mday,msec,atime1,yy1,mm1,dd1,ss1)
         read(x_files_timedate(ntime  )(5:6 ),*) mm2
         read(x_files_timedate(ntime  )(7:8 ),*) dd2
         read(x_files_timedate(ntime  )(9:13),*) ss2
         call calendar_date2time(yy2,mm2,dd2,ss2,atime2,myear,mmonth,mday,msec)

         wgt1 = (atime2)/(atime1+atime2)
         wgt2 = c1 - wgt1

         if (atime1 < c0 .or. atime2 < c0 .or. wgt1 < c0 .or. wgt2 < c0) then
            if (my_task == master_task) then
               write(nu_diag,*) subname,' model date = ',myear,mmonth,mday,msec
               write(nu_diag,*) subname,' lower date = ',yy1,mm1,dd1,ss1,atime1
               write(nu_diag,*) subname,' upper date = ',yy2,mm2,dd2,ss2,atime2
               write(nu_diag,*) subname,' weights    = ',wgt1,wgt2
            endif
            call abort_ice(subname//' ERROR: time difference or wgts are negative ', &
                           file=__FILE__, line=__LINE__)
         endif

         if (debug_restore .and. my_task == master_task) then
            write(nu_diag,'(2a,2f10.4)') subname,' interpolate wgt1, wgt2 = ',wgt1,wgt2
         endif

         if (do_aice_x) aice_x = aice_x1 * wgt1 + aice_x2 * wgt2
         if (do_vice_x) vice_x = vice_x1 * wgt1 + vice_x2 * wgt2
         if (do_vsno_x) vsno_x = vsno_x1 * wgt1 + vsno_x2 * wgt2
         if (do_hice_x) hice_x = hice_x1 * wgt1 + hice_x2 * wgt2
         if (do_hsno_x) hsno_x = hsno_x1 * wgt1 + hsno_x2 * wgt2
         if (do_trcr_x) trcr_x = trcr_x1 * wgt1 + trcr_x2 * wgt2
         if (do_uvel_x) uvel_x = uvel_x1 * wgt1 + uvel_x2 * wgt2
         if (do_vvel_x) vvel_x = vvel_x1 * wgt1 + vvel_x2 * wgt2

         if (do_aicen_x) aicen_x = aicen_x1 * wgt1 + aicen_x2 * wgt2
         if (do_vicen_x) vicen_x = vicen_x1 * wgt1 + vicen_x2 * wgt2
         if (do_vsnon_x) vsnon_x = vsnon_x1 * wgt1 + vsnon_x2 * wgt2
         if (do_trcrn_x) trcrn_x = trcrn_x1 * wgt1 + trcrn_x2 * wgt2

      endif

   endif   ! x_on

   end subroutine ice_restoring_data_interpolate

!=======================================================================

   subroutine ice_restoring_setdate(timevalu,timeunit,timecal,timedate)

      real (kind=dbl_kind), intent(in) :: &
         timevalu      ! time value

      character (len=*), intent(inout) :: &
         timeunit, &   ! time unit
         timecal       ! time calendar

      character (len=*), intent(out) :: &
         timedate      ! time date

      ! local

      integer (kind=int_kind) :: &
         i, pos, dmc, ios, &     ! counters
         yy0, mm0, dd0, hh0, mn0, ss0, &   ! base date
         yy1, mm1, dd1, ss1      ! updated date

      integer (kind=int_kind) :: &
         dm(12)                  ! days in each month

      character (len=char_len) :: &
         lunit, &                ! delta time unit
         ldate                   ! delta time date

      logical (kind=log_kind) :: &
         gregorian, &            ! is it a gregorian calendar
         contin                  ! continue loop

      character(len=*), parameter :: subname = '(ice_restoring_setdate)'

      ! parse timeunit and lower case everything

      lunit = ' '
      ldate = ' '
      pos = index(timeunit, " since ")
      lunit = adjustl(timeunit(1:pos-1))
      ldate = adjustl(timeunit(pos+7:len_trim(timeunit)))

      lunit = lower_case(lunit)
      timecal = lower_case(timecal)

      do i = 1,len_trim(ldate)
         if (ldate(i:i) == "-" .or. ldate(i:i) == ":" .or. ldate(i:i) == 'T') then
            ldate(i:i) = " "
         endif
      enddo

      ! Try  y-m-d h:m:s then y-m-d
      read(ldate,*,iostat=ios) yy0,mm0,dd0,hh0,mn0,ss0
      if (ios /= 0) then
         hh0 = 0
         mn0 = 0
         ss0 = 0
         read(ldate,*,iostat=ios) yy0,mm0,dd0
         if (ios /= 0) then
            call abort_ice(subname//' ERROR: failed to parse date string: '//trim(ldate), &
                           file=__FILE__, line=__LINE__)
         endif
      endif
      ss0 = hh0*3600 + mn0*60 + ss0

      ! round date change to nearest second
      select case (trim(lunit))
         case ("seconds", "second", "secs", "sec", "s")
            ss0 = ss0 + nint(timevalu)
         case ("minutes", "minute", "mins", "min")
            ss0 = ss0 + nint(timevalu*60._dbl_kind)
         case ("hours", "hour", "hrs", "hr", "h")
            ss0 = ss0 + nint(timevalu*3600._dbl_kind)
         case ("days", "day", "d")
            ss0 = ss0 + nint(timevalu*86400._dbl_kind)
! Do not allow months or years because of UDUNITS definition
! TBD: Could allow months or years if we know the values are integers
! but that would not follow CF standards.
!         case ("months", "month", "m")
!            mm0 = mm0 + timevalu
!         case ("years", "year", "y")
!            yy0 = yy0 + timevalu
         case default
            call abort_ice(subname//' ERROR: invalue lunit '//trim(lunit)//' use days, hrs, mins, secs', &
                           file=__FILE__, line=__LINE__)
      end select

      ! convert from base date + delta to date

      ! clean up initial date a bit, convert s to d, m to y first
      ss1 = ss0
      dd1 = dd0
      mm1 = mm0
      yy1 = yy0
      do while (ss1 >= 86400)
         ss1 = ss1 - 86400
         dd1 = dd1 + 1
      enddo
      do while (mm1 > 12)
         mm1 = mm1 - 12
         yy1 = yy1 + 1
      enddo

      gregorian = .false.
      ! convert d to m to y
      select case (timecal)
         case ("standard", "gregorian", "proleptic_gregorian")
            gregorian = .true.
            dm(1:12) = 31
            dm(2) = 28
            dm(4) = 30
            dm(6) = 30
            dm(9) = 30
            dm(11) = 30
         case ("noleap", "365_day")
            dm(1:12) = 31
            dm(2) = 28
            dm(4) = 30
            dm(6) = 30
            dm(9) = 30
            dm(11) = 30
         case ("all_leap", "366_day")
            dm(1:12) = 31
            dm(2) = 29
            dm(4) = 30
            dm(6) = 30
            dm(9) = 30
            dm(11) = 30
         case ("360_day")
            dm(1:12) = 30
         case default
            call abort_ice(subname//' ERROR: invalue timecal '//trim(timecal), &
                           file=__FILE__, line=__LINE__)
      end select

      contin = .true.
      do while (dd1 > minval(dm) .and. contin)
         contin = .false.
         dmc = dm(mm1)
         if (gregorian) then
            if (mm1 == 2 .and. (mod(yy1,400) == 0 .or. (mod(yy1,4) == 0 .and. mod(yy1,100) /= 0))) then
               dmc = 29
            endif
         endif
         if (dd1 > dmc) then
            contin = .true.
            dd1 = dd1 - dmc
            mm1 = mm1 + 1
         endif
         if (mm1 > 12) then
            mm1 = mm1 - 12
            yy1 = yy1 + 1
         endif
      enddo

      write(timedate,'(i4.4,2i2.2,i5.5)') yy1,mm1,dd1,ss1

   end subroutine ice_restoring_setdate

!=======================================================================
! define forcing variables for setboundary and interior restoring

   subroutine ice_restoring_data_define(x_option,  &
      do_aicen_x, do_vicen_x, do_vsnon_x, do_trcrn_x, &
      aicen_x, vicen_x, vsnon_x, trcrn_x)

      use ice_arrays_column, only: hin_max
      use ice_flux, only: Tf, Tair, salinz, Tmltz
      use ice_grid, only: tmask,hm
      use icepack_intfc, only: icepack_init_trcr

      character(len=*), intent(in) :: &
         x_option      ! called for string

      logical (kind=log_kind), intent(in) :: &
         do_aicen_x, & ! flag for aicen_x
         do_vicen_x, & ! flag for vicen_x
         do_vsnon_x, & ! flag for vsnon_x
         do_trcrn_x    ! flag for trcrn_x

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, intent(inout) :: &
         aicen_x, & ! concentration of ice per category
         vicen_x, & ! volume per unit area of ice per cat  (m)
         vsnon_x    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable, intent(inout) :: &
         trcrn_x    ! tracers per category

      ! local variables

      integer (kind=int_kind) :: &
         ilo, ihi          , & ! physical domain indices
         jlo, jhi          , & !
         iglob(nx_block)   , & ! global indices
         jglob(ny_block)   , & !
         iblock            , & ! block indices
         jblock            , & !
         ntrcr                 ! number of tracers in use

      integer (kind=int_kind) :: &
         i,j,k,n,nt,iblk   , & ! indices
         nt_Tsfc           , & !
         nt_fbri           , & !
         nt_qice           , & !
         nt_sice           , & !
         nt_qsno               !

      type (block) :: &
         this_block           ! block info for current block

      logical (kind=log_kind) :: &
         tr_brine

      real (kind=dbl_kind) :: &
         Tsfc, hbar, &
         hsno_init       ! initial snow thickness

      real (kind=dbl_kind), dimension(ncat) :: &
         ainit, hinit    ! initial area, thickness

      real (kind=dbl_kind), dimension(nilyr) :: &
         qin             ! ice enthalpy (J/m3)

      real (kind=dbl_kind), dimension(nslyr) :: &
         qsn             ! snow enthalpy (J/m3)

      character(len=*), parameter :: subname = '(ice_restoring_data_define)'

      call icepack_query_tracer_sizes(ntrcr_out=ntrcr)
      call icepack_query_tracer_flags(tr_brine_out=tr_brine)
      call icepack_query_tracer_indices(nt_Tsfc_out=nt_Tsfc, nt_fbri_out=nt_fbri, &
           nt_qice_out=nt_qice, nt_sice_out=nt_sice, nt_qsno_out=nt_qsno)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      !-----------------------------------------------------------------
      ! initial area and thickness in ice-occupied x cells
      ! These are just placeholders, users should modify as needed
      !-----------------------------------------------------------------

      hbar = c2  ! initial ice thickness
      hsno_init = 0.20_dbl_kind ! initial snow thickness (m)
      do n = 1, ncat
         hinit(n) = c0
         ainit(n) = c0
         if (hbar > hin_max(n-1) .and. hbar < hin_max(n)) then
            hinit(n) = hbar
            ainit(n) = 0.95_dbl_kind ! initial ice concentration
         endif
      enddo

      !-----------------------------------------------------------------
      ! Initialize x variables everywhere on grid
      !-----------------------------------------------------------------

      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)
         do n = 1, ncat
         do j = 1, ny_block
         do i = 1, nx_block
            if (do_aicen_x) aicen_x(i,j,n,iblk) = c0
            if (do_vicen_x) vicen_x(i,j,n,iblk) = c0
            if (do_vsnon_x) vsnon_x(i,j,n,iblk) = c0
            if (do_trcrn_x) then
               if (tmask(i,j,iblk)) then
                  trcrn_x(i,j,nt_Tsfc,n,iblk) = Tf(i,j,iblk)  ! surface temperature
               else
                  trcrn_x(i,j,nt_Tsfc,n,iblk) = c0  ! on land gridcells
               endif
               if (ntrcr >= 2) then
                  do nt = 2, ntrcr
                     trcrn_x(i,j,nt,n,iblk) = c0
                  enddo
               endif
               if (tr_brine) trcrn_x(i,j,nt_fbri,n,iblk) = c1
            endif
         enddo
         enddo
         enddo
      enddo

      !-----------------------------------------------------------------
      ! Define cells where ice is placed (or other values are used)
      ! Edges using initial values (zero, above) are commented out
      !-----------------------------------------------------------------

      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi
         iglob = this_block%i_glob
         jglob = this_block%j_glob
         iblock = this_block%iblock
         jblock = this_block%jblock

         ! mask with iglob, jglob or tlon, tlat as needed

         do n = 1, ncat
         do j = 1, ny_block
         do i = 1, nx_block

               ! ice volume, snow volume
               if (do_aicen_x) aicen_x(i,j,n,iblk) = ainit(n)
               if (do_vicen_x) vicen_x(i,j,n,iblk) = hinit(n) * ainit(n) ! m
               if (do_vsnon_x) vsnon_x(i,j,n,iblk) = min(aicen_x(i,j,n,iblk)*hsno_init, &
                                                         p2*vicen_x(i,j,n,iblk))

               call icepack_init_trcr(Tair=Tair(i,j,iblk), Tf=Tf(i,j,iblk), &
                                      Sprofile=salinz(i,j,:,iblk),          &
                                      Tprofile=Tmltz(i,j,:,iblk),           &
                                      Tsfc=Tsfc,                            &
                                      qin=qin(:),        qsn=qsn(:))

               if (do_trcrn_x) then
                  ! surface temperature
                  trcrn_x(i,j,nt_Tsfc,n,iblk) = Tsfc ! deg C
                  ! ice enthalpy, salinity
                  do k = 1, nilyr
                     trcrn_x(i,j,nt_qice+k-1,n,iblk) = qin(k)
                     trcrn_x(i,j,nt_sice+k-1,n,iblk) = salinz(i,j,k,iblk)
                  enddo
                  ! snow enthalpy
                  do k = 1, nslyr
                     trcrn_x(i,j,nt_qsno+k-1,n,iblk) = qsn(k)
                  enddo
               endif

         enddo  ! i
         enddo  ! j
         enddo  ! ncat
      enddo ! blocks

      !-----------------------------------------------------------------
      ! Impose land mask
      !-----------------------------------------------------------------

      do iblk = 1, nblocks
         do n = 1, ncat
         do j = 1, ny_block
         do i = 1, nx_block
            if (do_aicen_x) aicen_x(i,j,n,iblk) = aicen_x(i,j,n,iblk) * hm(i,j,iblk)
            if (do_vicen_x) vicen_x(i,j,n,iblk) = vicen_x(i,j,n,iblk) * hm(i,j,iblk)
            if (do_vsnon_x) vsnon_x(i,j,n,iblk) = vsnon_x(i,j,n,iblk) * hm(i,j,iblk)
            if (do_trcrn_x) then
               do nt = 1, ntrcr
                  trcrn_x(i,j,nt,n,iblk) = trcrn_x(i,j,nt,n,iblk) &
                                                      * hm(i,j,iblk)
               enddo
            endif
         enddo
         enddo
         enddo
      enddo

      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname//' '//trim(x_option), &
         file=__FILE__, line=__LINE__)

   end subroutine ice_restoring_data_define

!=======================================================================

   subroutine ice_restoring_readdata(file, fileindx, &
              do_aice, do_vice, do_vsno, do_hice, do_hsno, do_uvel, do_vvel, do_trcr, &
              do_aicen, do_vicen, do_vsnon, do_trcrn, &
              aice, vice, vsno, hice, hsno, uvel, vvel, trcr, &
              aicen, vicen, vsnon, trcrn, file_ext)

      character (len=*), intent(in) :: &
         file     ! file to read from

      integer (kind=int_kind), intent(in) :: &
         fileindx ! time axis index to read data from

      logical (kind=log_kind), intent(in) :: &
         do_aice, do_vice, do_vsno, &     ! flags associated with fields
         do_hice, do_hsno, &
         do_uvel, do_vvel, do_trcr, &
         do_aicen, do_vicen, do_vsnon, do_trcrn, &
         file_ext                         ! extended file flag

      real (kind=dbl_kind), dimension (:,:,:), intent(out), optional :: &
         aice,  & ! concentration of ice
         vice,  & ! volume per unit area of ice          (m)
         vsno,  & ! volume per unit area of snow         (m)
         hice,  & ! ice thickness                        (m)
         hsno     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), intent(out), optional :: &
         uvel,  & ! u velocity
         vvel     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), intent(out), optional :: &
         trcr     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), intent(out), optional :: &
         aicen, & ! concentration of ice per category
         vicen, & ! volume per unit area of ice per cat  (m)
         vsnon    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), intent(out), optional :: &
         trcrn    ! tracers per category

      ! local

      integer (kind=int_kind) :: &
         k,     & ! counter
         ncid     ! file id

      logical (kind=log_kind) :: &
         diag     ! diagnostics flag

      logical (kind=log_kind) :: skl_bgc, z_tracers, &
         tr_iage, tr_FY, tr_lvl, tr_pond, tr_aero, tr_fsd, &
         tr_snow, tr_brine, tr_iso

      integer (kind=int_kind) :: nt_Tsfc, nt_sice, nt_qice, nt_qsno, &
         nt_iage, nt_FY, nt_alvl, nt_vlvl, nt_apnd, nt_hpnd, nt_ipnd, nt_aero, &
         nt_fsd, nt_isosno, nt_isoice, nt_fbri, nt_smice, nt_smliq, nt_rhos, nt_rsnw

      character (len=8) :: &
         nchar               ! temporary string

      character(len=*), parameter :: subname = '(ice_restoring_readdata)'

      diag = .false.

      if ((present(trcr ) .and. do_trcr ) .or. &
          (present(trcrn) .and. do_trcrn)) then
         call icepack_query_parameters( &
            skl_bgc_out=skl_bgc, z_tracers_out=z_tracers)
         call icepack_query_tracer_flags(tr_iage_out=tr_iage, tr_FY_out=tr_FY, &
            tr_lvl_out=tr_lvl, tr_aero_out=tr_aero, tr_pond_out=tr_pond, &
            tr_brine_out=tr_brine, tr_fsd_out=tr_fsd, &
            tr_snow_out=tr_snow, tr_iso_out=tr_iso)
         call icepack_query_tracer_indices(nt_Tsfc_out=nt_Tsfc, nt_sice_out=nt_sice, &
            nt_qice_out=nt_qice, nt_qsno_out=nt_qsno, nt_iage_out=nt_iage, nt_fy_out=nt_fy, &
            nt_alvl_out=nt_alvl, nt_vlvl_out=nt_vlvl, nt_apnd_out=nt_apnd, nt_hpnd_out=nt_hpnd, &
            nt_ipnd_out=nt_ipnd, nt_fsd_out=nt_fsd, nt_aero_out=nt_aero, &
            nt_smice_out=nt_smice, nt_smliq_out=nt_smliq, nt_rhos_out=nt_rhos, nt_rsnw_out=nt_rsnw, &
            nt_isosno_out=nt_isosno,     nt_isoice_out=nt_isoice,       nt_fbri_out=nt_fbri)
         call icepack_warnings_flush(nu_diag)
         if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
             file=__FILE__, line=__LINE__)
      endif

      if (debug_restore .and. my_task == master_task) then
         write (nu_diag,*) subname,' read ',trim(file),' indx = ',fileindx
      endif

      call ice_open_nc(file, ncid)

      ! aice, vice, vsno, hice, hsno

      if (do_aice .and. present(aice)) then
         call ice_read_nc(ncid, fileindx, 'aice', aice, diag, grid_ext=file_ext)
      endif

      if (do_vice .and. present(vice)) then
         call ice_read_nc(ncid, fileindx, 'vice', vice, diag, grid_ext=file_ext)
      endif

      if (do_vsno .and. present(vsno)) then
         call ice_read_nc(ncid, fileindx, 'vsno', vsno, diag, grid_ext=file_ext)
      endif

      if (do_hice .and. present(hice)) then
         call ice_read_nc(ncid, fileindx, 'hice', hice, diag, grid_ext=file_ext)
      endif

      if (do_hsno .and. present(hsno)) then
         call ice_read_nc(ncid, fileindx, 'hsno', hsno, diag, grid_ext=file_ext)
      endif

      ! trcr

      if (do_trcr .and. present(trcr)) then
         call ice_read_nc(ncid, fileindx, 'Tsfc', trcr(:,:,nt_Tsfc,:), &
                             diag, grid_ext=file_ext)
         do k = 1, nilyr
            write(nchar,'(i3.3)') k
            call ice_read_nc(ncid, fileindx, 'sice'//trim(nchar), trcr(:,:,nt_sice+k-1,:), &
                             diag, grid_ext=file_ext)
         enddo
         do k = 1, nilyr
            write(nchar,'(i3.3)') k
            call ice_read_nc(ncid, fileindx, 'qice'//trim(nchar), trcr(:,:,nt_qice+k-1,:), &
                             diag, grid_ext=file_ext)
         enddo
         do k = 1, nslyr
            write(nchar,'(i3.3)') k
            call ice_read_nc(ncid, fileindx, 'qsno'//trim(nchar), trcr(:,:,nt_qsno+k-1,:), &
                             diag, grid_ext=file_ext)
         enddo
         if (tr_iage) then
            call ice_read_nc(ncid, fileindx, 'iage', trcr(:,:,nt_iage,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_FY) then
            call ice_read_nc(ncid, fileindx, 'FY', trcr(:,:,nt_FY,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_lvl) then
            call ice_read_nc(ncid, fileindx, 'alvl', trcr(:,:,nt_alvl,:), &
                             diag, grid_ext=file_ext)
            call ice_read_nc(ncid, fileindx, 'vlvl', trcr(:,:,nt_vlvl,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_pond) then
            call ice_read_nc(ncid, fileindx, 'apnd',  trcr(:,:,nt_apnd,:), &
                             diag, grid_ext=file_ext)
            call ice_read_nc(ncid, fileindx, 'hpnd',  trcr(:,:,nt_hpnd,:), &
                             diag, grid_ext=file_ext)
            call ice_read_nc(ncid, fileindx, 'ipnd',  trcr(:,:,nt_ipnd,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_snow) then
            do k = 1, nslyr
               write(nchar,'(i3.3)') k
               call ice_read_nc(ncid, fileindx, 'smice'//trim(nchar), trcr(:,:,nt_smice+k-1,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'smliq'//trim(nchar), trcr(:,:,nt_smliq+k-1,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'rhos'//trim(nchar), trcr(:,:,nt_rhos+k-1,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'rsnw'//trim(nchar), trcr(:,:,nt_rsnw+k-1,:), &
                             diag, grid_ext=file_ext)
            enddo
         endif
         if (tr_fsd) then
            do k = 1, nfsd
               write(nchar,'(i3.3)') k
               call ice_read_nc(ncid, fileindx, 'fsd'//trim(nchar), trcr(:,:,nt_fsd+k-1,:), &
                             diag, grid_ext=file_ext)
            enddo
         endif
         if (tr_iso) then
             do k = 1, n_iso
                write(nchar,'(i3.3)') k
                call ice_read_nc(ncid, fileindx, 'isosno'//trim(nchar), trcr(:,:,nt_isosno+k-1,:), &
                             diag, grid_ext=file_ext)
                call ice_read_nc(ncid, fileindx, 'isoice'//trim(nchar), trcr(:,:,nt_isoice+k-1,:), &
                             diag, grid_ext=file_ext)
             enddo
         endif
         if (tr_aero) then
            do k = 1, n_aero
               write(nchar,'(i3.3)') k
               call ice_read_nc(ncid, fileindx, 'aerosnossl'//trim(nchar), trcr(:,:,nt_aero  +(k-1)*4,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'aerosnoint'//trim(nchar), trcr(:,:,nt_aero+1+(k-1)*4,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'aeroicessl'//trim(nchar), trcr(:,:,nt_aero+2+(k-1)*4,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'aeroiceint'//trim(nchar), trcr(:,:,nt_aero+3+(k-1)*4,:), &
                             diag, grid_ext=file_ext)
            enddo
         endif
         if (tr_brine) then
            call ice_read_nc(ncid, fileindx, 'fbrn', trcr(:,:,nt_fbri,:), &
                             diag, grid_ext=file_ext)
         endif
         if (skl_bgc .or. z_tracers) then
            call abort_ice(error_message=subname//' ERROR: bgc not supported yet ', &
               file=__FILE__, line=__LINE__)
         endif

      endif  ! trcr

      ! velocity

      if (do_uvel .and. present(uvel)) then
         call ice_read_nc(ncid, fileindx, 'uvel', uvel, diag, grid_ext=file_ext)
      endif

      if (do_vvel .and. present(vvel)) then
         call ice_read_nc(ncid, fileindx, 'vvel', vvel, diag, grid_ext=file_ext)
      endif

      ! aicen, vicen, vsnon

      if (do_aicen .and. present(aicen)) then
         call ice_read_nc(ncid, fileindx, 'aicen', aicen, diag, grid_ext=file_ext)
      endif

      if (do_vicen .and. present(vicen)) then
         call ice_read_nc(ncid, fileindx, 'vicen', vicen, diag, grid_ext=file_ext)
      endif

      if (do_vsnon .and. present(vsnon)) then
         call ice_read_nc(ncid, fileindx, 'vsnon', vsnon, diag, grid_ext=file_ext)
      endif

      ! trcrn

      if (do_trcrn .and. present(trcrn)) then
         call ice_read_nc(ncid, fileindx, 'Tsfcn', trcrn(:,:,nt_Tsfc,:,:), &
                             diag, grid_ext=file_ext)
         do k = 1, nilyr
            write(nchar,'(i3.3)') k
            call ice_read_nc(ncid, fileindx, 'sice'//trim(nchar), trcrn(:,:,nt_sice+k-1,:,:), &
                             diag, grid_ext=file_ext)
         enddo
         do k = 1, nilyr
            write(nchar,'(i3.3)') k
            call ice_read_nc(ncid, fileindx, 'qice'//trim(nchar), trcrn(:,:,nt_qice+k-1,:,:), &
                             diag, grid_ext=file_ext)
         enddo
         do k = 1, nslyr
            write(nchar,'(i3.3)') k
            call ice_read_nc(ncid, fileindx, 'qsno'//trim(nchar), trcrn(:,:,nt_qsno+k-1,:,:), &
                             diag, grid_ext=file_ext)
         enddo
         if (tr_iage) then
            call ice_read_nc(ncid, fileindx, 'iage', trcrn(:,:,nt_iage,:,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_FY) then
            call ice_read_nc(ncid, fileindx, 'FY', trcrn(:,:,nt_FY,:,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_lvl) then
            call ice_read_nc(ncid, fileindx, 'alvl', trcrn(:,:,nt_alvl,:,:), &
                             diag, grid_ext=file_ext)
            call ice_read_nc(ncid, fileindx, 'vlvl', trcrn(:,:,nt_vlvl,:,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_pond) then
            call ice_read_nc(ncid, fileindx, 'apnd',  trcrn(:,:,nt_apnd,:,:), &
                             diag, grid_ext=file_ext)
            call ice_read_nc(ncid, fileindx, 'hpnd',  trcrn(:,:,nt_hpnd,:,:), &
                             diag, grid_ext=file_ext)
            call ice_read_nc(ncid, fileindx, 'ipnd',  trcrn(:,:,nt_ipnd,:,:), &
                             diag, grid_ext=file_ext)
         endif
         if (tr_snow) then
            do k = 1, nslyr
               write(nchar,'(i3.3)') k
               call ice_read_nc(ncid, fileindx, 'smice'//trim(nchar), trcrn(:,:,nt_smice+k-1,:,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'smliq'//trim(nchar), trcrn(:,:,nt_smliq+k-1,:,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'rhos'//trim(nchar), trcrn(:,:,nt_rhos+k-1,:,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'rsnw'//trim(nchar), trcrn(:,:,nt_rsnw+k-1,:,:), &
                             diag, grid_ext=file_ext)
            enddo
         endif
         if (tr_fsd) then
            do k = 1, nfsd
               write(nchar,'(i3.3)') k
               call ice_read_nc(ncid, fileindx, 'fsd'//trim(nchar), trcrn(:,:,nt_fsd+k-1,:,:), &
                             diag, grid_ext=file_ext)
            enddo
         endif
         if (tr_iso) then
             do k = 1, n_iso
                write(nchar,'(i3.3)') k
                call ice_read_nc(ncid, fileindx, 'isosno'//trim(nchar), trcrn(:,:,nt_isosno+k-1,:,:), &
                             diag, grid_ext=file_ext)
                call ice_read_nc(ncid, fileindx, 'isoice'//trim(nchar), trcrn(:,:,nt_isoice+k-1,:,:), &
                             diag, grid_ext=file_ext)
             enddo
         endif
         if (tr_aero) then
            do k = 1, n_aero
               write(nchar,'(i3.3)') k
               call ice_read_nc(ncid, fileindx, 'aerosnossl'//trim(nchar), trcrn(:,:,nt_aero  +(k-1)*4,:,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'aerosnoint'//trim(nchar), trcrn(:,:,nt_aero+1+(k-1)*4,:,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'aeroicessl'//trim(nchar), trcrn(:,:,nt_aero+2+(k-1)*4,:,:), &
                             diag, grid_ext=file_ext)
               call ice_read_nc(ncid, fileindx, 'aeroiceint'//trim(nchar), trcrn(:,:,nt_aero+3+(k-1)*4,:,:), &
                             diag, grid_ext=file_ext)
            enddo
         endif
         if (tr_brine) then
            call ice_read_nc(ncid, fileindx, 'fbrn', trcrn(:,:,nt_fbri,:,:), &
                             diag, grid_ext=file_ext)
         endif
         if (skl_bgc .or. z_tracers) then
            call abort_ice(error_message=subname//' ERROR: bgc not supported yet ', &
               file=__FILE__, line=__LINE__)
         endif

      endif  ! trcrn

      call ice_close_nc(ncid)

   end subroutine ice_restoring_readdata

!=======================================================================
! Sets data arrays for outside bcs and internal restoring and setboundary

   subroutine ice_restoring_tocategory(x_option, mask_x, &
           do_aice_x, do_vice_x, do_vsno_x, do_hice_x, do_hsno_x, &
           aice_x,  vice_x,  vsno_x,  hice_x, hsno_x, &
           aicen_x, vicen_x, vsnon_x)

      character(len=*), intent(in) :: &
         x_option      ! called for string

      logical (kind=log_kind), dimension (:,:,:), intent(in) :: &
         mask_x        ! mask where restoring is applied

      logical (kind=log_kind), intent(in) :: &
         do_aice_x,  & ! flag for aice_x
         do_vice_x,  & ! flag for vice_x
         do_vsno_x,  & ! flag for vsno_x
         do_hice_x,  & ! flag for hice_x
         do_hsno_x     ! flag for hsno_x

      real (kind=dbl_kind), dimension (:,:,:), allocatable, intent(inout) :: &
         aice_x,     & ! concentration of ice
         vice_x,     & ! volume per unit area of ice          (m)
         vsno_x,     & ! volume per unit area of snow         (m)
         hice_x,     & ! thickness of ice                     (m)
         hsno_x        ! thickness of snow                    (m)

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable, intent(inout) :: &
         aicen_x,    & ! concentration of ice per category
         vicen_x,    & ! volume per unit area of ice per cat  (m)
         vsnon_x       ! volume per unit area of snow per cat (m)

      ! local

      integer (kind=int_kind) :: &
         n, iblk, i, j         ! integer scalars

      real (kind=dbl_kind), dimension(nx_block,ny_block) :: &
         aice_m,             & ! model aice
         vice_m,             & ! model vice
         vsno_m                ! model vsno

      character(len=*), parameter :: subname = '(ice_restoring_tocategory)'

      if (debug_restore .and. my_task == master_task) then
         write (nu_diag,'(a,5l3)') subname//' '//trim(x_option),do_aice_x,do_vice_x,do_vsno_x,do_hice_x,do_hsno_x
      endif

      if (do_aice_x) then
         aicen_x(:,:,:,:) = c0
         do iblk = 1, nblocks
            aice_m(:,:) = c0
            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               aice_m(i,j) = aice_m(i,j) + aicen(i,j,n,iblk)
            enddo
            enddo
            enddo

            ! aicen_x is guaranteed to be less than 1 because aicen/aice_m <= 1 and aice_x <= 1
            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               if (mask_x(i,j,iblk)) then
                  if (aice_m(i,j) > c0) then
                     aicen_x(i,j,n,iblk) = aicen(i,j,n,iblk)*aice_x(i,j,iblk)/aice_m(i,j)
                  else
                     if (n == 1) aicen_x(i,j,n,iblk) = aice_x(i,j,iblk)
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif

      if (do_vice_x) then
         vicen_x(:,:,:,:) = c0
         do iblk = 1, nblocks
            vice_m(:,:) = c0
            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               vice_m(i,j) = vice_m(i,j) + vicen(i,j,n,iblk)
            enddo
            enddo
            enddo

            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               if (mask_x(i,j,iblk)) then
                  if (vice_m(i,j) > c0) then
                     vicen_x(i,j,n,iblk) = vicen(i,j,n,iblk)*vice_x(i,j,iblk)/vice_m(i,j)
                  else
                     if (n == 1) vicen_x(i,j,n,iblk) = vice_x(i,j,iblk)
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif

      if (do_vsno_x) then
         vsnon_x(:,:,:,:) = c0
         do iblk = 1, nblocks
            vsno_m(:,:) = c0
            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               vsno_m(i,j) = vsno_m(i,j) + vsnon(i,j,n,iblk)
            enddo
            enddo
            enddo

            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               if (mask_x(i,j,iblk)) then
                  if (vsno_m(i,j) > c0) then
                     vsnon_x(i,j,n,iblk) = vsnon(i,j,n,iblk)*vsno_x(i,j,iblk)/vsno_m(i,j)
                  else
                     if (n == 1) vsnon_x(i,j,n,iblk) = vsno_x(i,j,iblk)
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif

      if (do_hice_x) then
         vicen_x(:,:,:,:) = c0
         do iblk = 1, nblocks
            aice_m(:,:) = c0
            vice_m(:,:) = c0
            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               aice_m(i,j) = aice_m(i,j) + aicen(i,j,n,iblk)
               vice_m(i,j) = vice_m(i,j) + vicen(i,j,n,iblk)
            enddo
            enddo
            enddo

            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               if (mask_x(i,j,iblk)) then
                  if (vice_m(i,j) > c0) then
                     vicen_x(i,j,n,iblk) = vicen(i,j,n,iblk)*hice_x(i,j,iblk)*aice_m(i,j)/vice_m(i,j)
                  else
                     if (aice_m(i,j) > c0) then
                        if (n == 1) vicen_x(i,j,n,iblk) = hice_x(i,j,iblk)*aice_m(i,j)
                     else
                        if (n == 1) vicen_x(i,j,n,iblk) = hice_x(i,j,iblk)*c1  ! c1 to encourage ice growth?
                     endif
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif

      if (do_hsno_x) then
         vsnon_x(:,:,:,:) = c0
         do iblk = 1, nblocks
            aice_m(:,:) = c0
            vsno_m(:,:) = c0
            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               aice_m(i,j) = aice_m(i,j) + aicen(i,j,n,iblk)
               vsno_m(i,j) = vsno_m(i,j) + vsnon(i,j,n,iblk)
            enddo
            enddo
            enddo

            do n = 1, ncat
            do i = 1,nx_block
            do j = 1,ny_block
               if (mask_x(i,j,iblk)) then
                  if (vsno_m(i,j) > c0) then
                     vsnon_x(i,j,n,iblk) = vsnon(i,j,n,iblk)*hsno_x(i,j,iblk)*aice_m(i,j)/vsno_m(i,j)
                  else
                     if (aice_m(i,j) > c0) then
                        if (n == 1) vsnon_x(i,j,n,iblk) = hsno_x(i,j,iblk)*aice_m(i,j)
                     else
                        if (n == 1) vsnon_x(i,j,n,iblk) = hsno_x(i,j,iblk)*c1  ! c1 to encourage ice growth?
                     endif
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif

   end subroutine ice_restoring_tocategory

!=======================================================================

   subroutine ice_restoring_restorecells(x_option,x_on,iblk,i1,i2,j1,j2,setfld)

      character(len=*), intent(in) :: &
         x_option            ! called for string

      logical (kind=log_kind), intent(in) :: &
         x_on                ! whether forcing is on

      integer(kind=int_kind), intent(in) :: &
         iblk,      & ! block id
         i1, i2,    & ! i start and end indices
         j1, j2       ! j start and end indices

      character(len=*), intent(in) :: &
         setfld       ! fields to set, has already been checked as valid so do it

      ! local variable

      integer(kind=int_kind) :: &
         i, j, n, nt, ntrcr ! local indices

      real(kind=dbl_kind) :: &
         vr1        ! restoring weight for the restoring field

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         aice_x,  & ! concentration of ice
         vice_x,  & ! volume per unit area of ice          (m)
         vsno_x,  & ! volume per unit area of snow         (m)
         hice_x,  & ! ice thickness                        (m)
         hsno_x     ! snow thickness                       (m)

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         uvel_x,  & ! u velocity
         vvel_x     ! v velocity

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         trcr_x     ! tracers

      real (kind=dbl_kind), dimension (:,:,:,:), pointer :: &
         aicen_x, & ! concentration of ice per category
         vicen_x, & ! volume per unit area of ice per cat  (m)
         vsnon_x    ! volume per unit area of snow per cat (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), pointer :: &
         trcrn_x    ! tracers per category

      logical (kind=log_kind), dimension (:,:,:), pointer :: &
         mask_x         ! mask where restoring is applied

      real (kind=dbl_kind), dimension (:,:,:), pointer :: &
         fval_x         ! restore forcing weight based on restoring_time (0.-1.)

      character(len=*), parameter :: subname = '(ice_restoring_restorecells)'

      ! return if nothing to do
      if (setfld == 'none') return

      ! return if no valid restoring data
      if (.not.x_on) return

      if (trim(x_option) == 'restore') then
         aice_x => aice_restore
         vice_x => vice_restore
         vsno_x => vsno_restore
         hice_x => hice_restore
         hsno_x => hsno_restore
         uvel_x => uvel_restore
         vvel_x => vvel_restore
         trcr_x => trcr_restore
         aicen_x => aicen_restore
         vicen_x => vicen_restore
         vsnon_x => vsnon_restore
         trcrn_x => trcrn_restore
         mask_x => mask_restore
         fval_x => fval_restore
      elseif (trim(x_option) == 'setboundary') then
         aice_x => aice_setboundary
         vice_x => vice_setboundary
         vsno_x => vsno_setboundary
         hice_x => hice_setboundary
         hsno_x => hsno_setboundary
         uvel_x => uvel_setboundary
         vvel_x => vvel_setboundary
         trcr_x => trcr_setboundary
         aicen_x => aicen_setboundary
         vicen_x => vicen_setboundary
         vsnon_x => vsnon_setboundary
         trcrn_x => trcrn_setboundary
         mask_x => mask_setboundary
         fval_x => fval_setboundary
      else
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: x_option not supported ', &
            file=__FILE__, line=__LINE__)
      endif

      call icepack_query_tracer_sizes(ntrcr_out=ntrcr)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      if (setfld == 'trcr') then
         call abort_ice(error_message=subname//' '//trim(x_option)//' ERROR: state/trcr not supported yet', &
             file=__FILE__, line=__LINE__)
      endif

      if (setfld == 'velocity' .or. setfld == 'uvel') then
         do j = j1,j2
         do i = i1,i2
            if (mask_x(i,j,iblk)) then
               vr1 = fval_x(i,j,iblk)
               uveldrestore(i,j,iblk) = vr1 * (uvel_x(i,j,iblk) - uvel(i,j,iblk))
               uvel(i,j,iblk) = uvel(i,j,iblk) + uveldrestore(i,j,iblk)
            endif
         enddo
         enddo
      endif

      if (setfld == 'velocity' .or. setfld == 'vvel') then
         do j = j1,j2
         do i = i1,i2
            if (mask_x(i,j,iblk)) then
               vr1 = fval_x(i,j,iblk)
               vveldrestore(i,j,iblk) = vr1 * (vvel_x(i,j,iblk) - vvel(i,j,iblk))
               vvel(i,j,iblk) = vvel(i,j,iblk) + vveldrestore(i,j,iblk)
            endif
         enddo
         enddo
      endif

      if (setfld == 'staten' .or. setfld == 'aicen' .or. &
          setfld == 'state'  .or. setfld == 'aice' ) then
         do n = 1, ncat
         do j = j1,j2
         do i = i1,i2
            if (mask_x(i,j,iblk)) then
               vr1 = fval_x(i,j,iblk)
               aicendrestore(i,j,n,iblk) = vr1 * (aicen_x(i,j,n,iblk) - aicen(i,j,n,iblk))
               aicen(i,j,n,iblk) = aicen(i,j,n,iblk) + aicendrestore(i,j,n,iblk)
            endif
         enddo
         enddo
         enddo
      endif

      if (setfld == 'staten' .or. setfld == 'vicen' .or. &
          setfld == 'state'  .or. setfld == 'vice'  .or. &
          setfld == 'hice') then
         do n = 1, ncat
         do j = j1,j2
         do i = i1,i2
            if (mask_x(i,j,iblk)) then
               vr1 = fval_x(i,j,iblk)
               vicendrestore(i,j,n,iblk) = vr1 * (vicen_x(i,j,n,iblk) - vicen(i,j,n,iblk))
               vicen(i,j,n,iblk) = vicen(i,j,n,iblk) + vicendrestore(i,j,n,iblk)
            endif
         enddo
         enddo
         enddo
      endif

      if (setfld == 'staten' .or. setfld == 'vsnon' .or. &
          setfld == 'state'  .or. setfld == 'vsno'  .or. &
          setfld == 'hsno') then
         do n = 1, ncat
         do j = j1,j2
         do i = i1,i2
            if (mask_x(i,j,iblk)) then
               vr1 = fval_x(i,j,iblk)
               vsnondrestore(i,j,n,iblk) = vr1 * (vsnon_x(i,j,n,iblk) - vsnon(i,j,n,iblk))
               vsnon(i,j,n,iblk) = vsnon(i,j,n,iblk) + vsnondrestore(i,j,n,iblk)
            endif
         enddo
         enddo
         enddo
      endif

      if (setfld == 'staten' .or. setfld == 'trcrn' .or. &
          setfld == 'state'  .or. setfld == 'trcr' ) then
         do n = 1, ncat
         do nt = 1, ntrcr
         do j = j1,j2
         do i = i1,i2
            if (mask_x(i,j,iblk)) then
               vr1 = fval_x(i,j,iblk)
               trcrndrestore(i,j,nt,n,iblk) = vr1 * (trcrn_x(i,j,nt,n,iblk) - trcrn(i,j,nt,n,iblk))
               trcrn(i,j,nt,n,iblk) = trcrn(i,j,nt,n,iblk) + trcrndrestore(i,j,nt,n,iblk)
            endif
         enddo
         enddo
         enddo
         enddo
      endif

   end subroutine ice_restoring_restorecells
!=======================================================================

   end module ice_restoring

!=======================================================================
