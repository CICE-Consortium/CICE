!=======================================================================

! Calendar routines for managing time
!
! Authors: Elizabeth C. Hunke, LANL
!          Tony Craig, NCAR
!          Craig MacLachlan, UK Met Office
!
! 2006 ECH: Removed 'w' option for history; added 'h' and histfreq_n.
!           Converted to free form source (F90).
! 2010 CM : Fixed support for Gregorian calendar: subroutines
!           sec2time, time2sec and set_calendar added.
! 2020 TC : Significant refactor to move away from time as prognostic
!           Note that the reference date is arbitrarily set to
!           0000-01-01-00000 and dates cannot be less than that.
!           The implementation is also limited by some integer
!           math to myear_max which is a parameter in this module.

      module ice_calendar

      use ice_kinds_mod
      use ice_communicate, only: my_task, master_task
      use ice_constants, only: c0, c1, c100, c30, c360, c365, c3600, &
          c4, c400
      use ice_domain_size, only: max_nstrm
      use ice_fileunits, only: nu_diag
      use ice_exit, only: abort_ice
      use icepack_intfc, only: icepack_warnings_flush, icepack_warnings_aborted
      use icepack_intfc, only: icepack_query_parameters

      implicit none
      private

      ! INTERFACES

      public :: init_calendar     ! initialize calendar
      public :: calc_timesteps    ! initialize number of timesteps (after namelist and restart are read)
      public :: advance_timestep  ! advance model 1 timestep and update calendar
      public :: calendar ! update model internal calendar/time information
      public :: set_date_from_timesecs ! set model date from time in seconds
                                       ! (relative to init date)
                                       ! needed for binary restarts

      ! semi-private, only used directly by unit tester
      public :: compute_elapsed_days ! compute elapsed days since 0000-01-01
      public :: compute_days_between ! compute elapsed days between two dates
      public :: update_date          ! input date and delta date, compute new date
      public :: calendar_date2time   ! convert date to time relative to init date
      public :: calendar_time2date   ! convert time to date relative to init date
      public :: calendar_sec2hms     ! convert seconds to hour, minute, seconds
      public :: compute_calendar_data ! compute info about calendar for a given year
      public :: lower_case           ! lower case copy of a frequency unit string

      ! private functions
      private :: set_calendar          ! sets model calendar type (noleap, etc)
      private :: compute_relative_elapsed ! compute relative elapsed years, months, days, hours, seconds
      private :: freq_now              ! whether output at a frequency is due now

      ! PUBLIC

      character(len=*), public, parameter :: &
         ice_calendar_proleptic_gregorian = 'proleptic_gregorian' , & ! calendar name
         ice_calendar_gregorian = 'Gregorian', &  ! actually proleptic gregorian here, legacy name
         ice_calendar_noleap    = 'NO_LEAP', &    ! 365 day per year calendar
         ice_calendar_360day    = '360day'        ! 360 day calendar with 30 days per month

      integer (kind=int_kind), public, parameter :: &
         months_per_year    = 12, &     ! months per year
         hours_per_day      = 24, &     ! hours per day
         minutes_per_hour   = 60, &     ! minutes per hour
         seconds_per_minute = 60        ! seconds per minute

      integer (kind=int_kind), public :: &
         seconds_per_day       , & ! seconds per day
         seconds_per_hour      , & ! seconds per hour
         days_per_year         , & ! number of days in one year
         daymo(months_per_year), & ! number of days in each month
         daycal(months_per_year+1) ! accumulated days in year to end of prior month

      integer (kind=int_kind), public :: &
         ! step counters
         istep    , & ! local step counter for current run in time loop
         istep0   , & ! counter, number of steps at start of run
         istep1   , & ! counter, number of steps at current timestep
         ! basic model time variables
         myear    , & ! year number
         mmonth   , & ! month number, 1 to months_per_year
         mday     , & ! day of the month
         msec     , & ! elapsed seconds into date
         ! initial time
         year_init, & ! initial year
         month_init,& ! initial month
         day_init, & ! initial day of month
         sec_init , & ! initial seconds
         ! other stuff
         hh_init  , & ! initial hour derived from sec_init
         mm_init  , & ! initial minute derived from sec_init
         ss_init  , & ! initial second derived from sec_init
         idate    , & ! date (yyyymmdd)
         idate0   , & ! initial date (yyyymmdd), associated with year_init, month_init, day_init
         dayyr    , & ! number of days in the current year
         npt      , & ! total number of time steps (dt)
         runlen_n , & ! run length in runlen_unit
         ndtd = 1 , & ! number of dynamics subcycles: dt_dyn=dt/ndtd
         stop_now     , & ! if 1, end program execution
         write_restart, & ! if 1, write restart now
         diagfreq_n   , & ! diagnostic output frequency (10 = once per 10 diagfreq_unit)
         nstreams     , & ! number of history output streams
         dumpfreq_n(max_nstrm), & ! restart output frequency (10 = once per 10 d,m,y)
         histfreq_n(max_nstrm)    ! history output frequency

      logical (kind=log_kind), public :: &
         new_year       , & ! new year = .true.
         new_month      , & ! new month = .true.
         new_day        , & ! new day = .true.
         new_hour           ! new hour = .true.

      real (kind=dbl_kind), public :: &
         dt             , & ! thermodynamics timestep (s)
         dt_dyn         , & ! dynamics/transport/ridging timestep (s)
         timesecs       , & ! total elapsed time (s)
         yday           , & ! day of the year
         nextsw_cday        ! julian day of next shortwave calculation

      logical (kind=log_kind), public :: &
         use_leap_years , & ! use leap year functionality if true
         write_ic       , & ! write initial condition now
         write_histrest , & ! write history restarts if needed
         dump_last      , & ! write restart file on last time step
         force_restart_now, & ! force a restart now
         write_diag     , & ! write diagnostics now
         write_diag_netcdf , & ! write netcdf diagnostics now
         write_history(max_nstrm) ! write history now

      character (len=1), public :: &
         diagfreq_unit = '1'  , & ! diagnostic output frequency unit, 'y','m','d','h','s','1'
         diagnc_unit = 'x'        ! netcdf diagnostics frequency unit, 'y','m','d','h','s','1', 'x' off

      integer (kind=int_kind), public :: &
         diagnc_n = 1             ! netcdf diagnostics frequency (10 = once per 10 diagnc_unit)

      character (len=2), public :: &
         runlen_unit = '1',        & ! run length unit, 'y', 'm', 'd', 'h', 's', '1'
         histfreq_unit(max_nstrm), & ! history output unit, 'y','m','d','h','s','n','1','x'
                                     ! ('g' is set internally for the grid file)
         dumpfreq_unit(max_nstrm)    ! restart unit, 'y','m','d','h','s','n','1','x', optionally followed by 1

      character (len=char_len), public :: &
         dumpfreq_base(max_nstrm), & ! restart frequency basetime ('zero', 'init')
         histfreq_base(max_nstrm), & ! history frequency basetime ('zero', 'init')
         calendar_type               ! define calendar type

      ! This is needed for the calendar unit tester
      data dumpfreq_base / max_nstrm*'init' /
      data histfreq_base / max_nstrm*'zero' /

      ! PRIVATE

      integer (kind=int_kind) :: &
         hour         ! hour of the day

      logical (kind=log_kind) :: &
         timesteps_calculated = .false. ! npt has been set from runlen_n and runlen_unit

      integer (kind=int_kind), parameter :: &
         myear_max = 200000           ! maximum year, limited by integer overflow in elapsed_hours

      ! 360-day year data
      integer (kind=int_kind) :: &
         daymo360(months_per_year)    ! number of days in each month
      data daymo360 /   30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30/

      ! 365-day year data
      integer (kind=int_kind) :: &
         daymo365(months_per_year)    ! number of days in each month
      data daymo365 /   31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31/

      ! 366-day year data (leap year)
      integer (kind=int_kind) :: &
         daymo366(months_per_year)    ! number of days in each month
      data daymo366 /   31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31/


!=======================================================================

      contains

!=======================================================================
! Initialize calendar variables

      subroutine init_calendar

      real    (kind=dbl_kind) :: secday           ! seconds per day

      character(len=*),parameter :: subname='(init_calendar)'

      call icepack_query_parameters(secday_out=secday)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      seconds_per_day = nint(secday)
      if ((abs(real(seconds_per_day,kind=dbl_kind)/secday)-1.0_dbl_kind) > 1.0e-7) then
         write(nu_diag,*) trim(subname),' ERROR secday should basically be an integer',secday
         call abort_ice(subname//'ERROR: improper secday')
      endif
      seconds_per_hour = nint(secday/real(hours_per_day,kind=dbl_kind))
      if (abs(seconds_per_hour*hours_per_day - seconds_per_day) > 0) then
         write(nu_diag,*) trim(subname),' ERROR seconds per day and hours per day inconsistent'
         call abort_ice(subname//'ERROR: improper seconds_per_hour')
      endif

      istep = 0         ! local timestep number
      myear=year_init   ! year
      mmonth=month_init ! month
      mday=day_init     ! day of the month
      msec=sec_init     ! seconds into date
      call calendar_sec2hms(sec_init,hh_init,mm_init,ss_init)  ! initialize hh,mm,ss _init
      hour=0            ! computed in calendar, but needs some reasonable initial value
      istep1 = istep0   ! number of steps at current timestep
                        ! real (dumped) or imagined (use to set calendar)
      idate0 = (myear)*10000 + mmonth*100 + mday ! date (yyyymmdd)
      stop_now = 0      ! end program execution if stop_now=1
      dt_dyn = dt/real(ndtd,kind=dbl_kind) ! dynamics et al timestep
      force_restart_now = .false.

      ! initialize nstreams to zero (will be initialized from namelist in 'init_hist')
      ! this avoids using it uninitialzed in 'calendar' below
      nstreams = 0

#if defined (CESMCOUPLED) || defined (GEOSCOUPLED)
      ! calendar_type set by coupling
#else
      calendar_type = ''
      if (use_leap_years) then
         if (days_per_year == 365) then
            calendar_type = trim(ice_calendar_proleptic_gregorian)
         else
            call abort_ice(subname//'ERROR: use_leap_years is true, must set days_per_year to 365')
         endif
      else
         if (days_per_year == 365) then
            calendar_type = trim(ice_calendar_noleap)
         elseif (days_per_year == 360) then
            calendar_type = trim(ice_calendar_360day)
         else
            call abort_ice(subname//'ERROR: days_per_year only 365 or 360 supported')
         endif
      endif
#endif

      ! prevent coupling setting invalid calendars
      if (trim(calendar_type) /= ice_calendar_gregorian .and. &
          trim(calendar_type) /= ice_calendar_proleptic_gregorian .and. &
          trim(calendar_type) /= ice_calendar_noleap .and. &
          trim(calendar_type) /= ice_calendar_360day) then
         call abort_ice(subname//'Error: '//trim(calendar_type)//' not supported')
      endif

      call set_calendar(myear)
      call calendar()

      end subroutine init_calendar

!=======================================================================
! Initialize timestep counter
! This converts runlen_n and runlen_unit to a number of timesteps stored in npt
! It is safe to call this more than once, but it should be called only after
! the initial model run date is known (from namelist or restart) and before
! the first timestep

      subroutine calc_timesteps

      real    (kind=dbl_kind) :: secday           ! seconds per day
      real    (kind=dbl_kind) :: dtimesecs        ! time in seconds of run
      integer (kind=int_kind) :: yeare,monthe,daye,sece  ! time at end of run
      character(len=*),parameter :: subname='(calc_timesteps)'

      call icepack_query_parameters(secday_out=secday)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      yeare = myear
      monthe = mmonth
      daye = mday
      sece = msec
      if (runlen_unit == 'y') then
         call update_date(yeare,monthe,daye,sece,dyear=runlen_n)
         call calendar_date2time(yeare,monthe,daye,sece,dtimesecs,myear,mmonth,mday,msec)
      elseif (runlen_unit == 'm') then
         call update_date(yeare,monthe,daye,sece,dmon=runlen_n)
         call calendar_date2time(yeare,monthe,daye,sece,dtimesecs,myear,mmonth,mday,msec)
      elseif (runlen_unit == 'd') then
         dtimesecs = real(runlen_n,kind=dbl_kind)*secday
         call update_date(yeare,monthe,daye,sece,dday=runlen_n)
      elseif (runlen_unit == 'h') then
         dtimesecs = real(runlen_n,kind=dbl_kind)*secday/real(hours_per_day,kind=dbl_kind)
         call update_date(yeare,monthe,daye,sece,dsec=nint(dtimesecs))
      elseif (runlen_unit == 's') then
         call update_date(yeare,monthe,daye,sece,dsec=runlen_n)
         dtimesecs = real(runlen_n,kind=dbl_kind)
      elseif (runlen_unit == '1') then
         dtimesecs = dt*real(runlen_n,kind=dbl_kind)
         call update_date(yeare,monthe,daye,sece,dsec=nint(dtimesecs))
      else
         write(nu_diag,*) trim(subname),' ERROR invalid runlen_unit = ',trim(runlen_unit)
         call abort_ice(subname//'ERROR: invalid runlen_unit')
      endif

      npt = nint(dtimesecs/dt)
      timesteps_calculated = .true.

      if (my_task == master_task) then
         write(nu_diag,*) ' '
         write(nu_diag,'(1x,2a,i9,a,f13.2)') subname,' run length ',runlen_n,' '//trim(runlen_unit)//' with dt= ',dt
         write(nu_diag,'(1x,2a,i9,a,f13.2)') subname,'         is ',npt ,' timesteps with dt= ',dt
         write(nu_diag,'(1x,2a,i6.4,a,i2.2,a,i2.2,a,i5.5)') subname,' start time is',myear,'-',mmonth,'-',mday,':',msec
         write(nu_diag,'(1x,2a,i6.4,a,i2.2,a,i2.2,a,i5.5)') subname,'   end time is',yeare,'-',monthe,'-',daye,':',sece
         write(nu_diag,*) ' '
      endif

      ! check that npt is very close to an integer
      if ((abs(real(npt,kind=dbl_kind)*dt/dtimesecs)-1.0_dbl_kind) > 1.0e-7) then
         write(nu_diag,*) trim(subname),' ERROR dt and npt not consistent',npt,dt
         call abort_ice(subname//'ERROR: improper npt')
      endif

      end subroutine calc_timesteps

!=======================================================================
! Determine the date at the end of the time step

      subroutine advance_timestep()

      ! local variables

      integer(kind=int_kind) :: &
         idt       ! integer dt
      character(len=*),parameter :: subname='(advance_timestep)'

      ! some drivers use npt = runlen_n and ignore runlen_unit (as they don't call
      ! calc_timesteps).  Guard against misconfiguration where a user thinks they are
      ! using runlen_unit but the driver is ignoring it.
      if (trim(runlen_unit) /= '1' .and. .not. timesteps_calculated) then
         write(nu_diag,*) trim(subname),' ERROR runlen_unit = ',trim(runlen_unit)
         write(nu_diag,*) trim(subname),' ERROR runlen_unit must be 1 unless the driver calls calc_timesteps'
         call abort_ice(subname//'ERROR: runlen_unit must be 1 without calc_timesteps')
      endif

      istep = istep + 1
      istep1 = istep1 + 1
      idt = nint(dt)
      ! dt is historically a real but it should be an integer
      ! make sure dt is very close to an integer
      if ((abs(real(idt,kind=dbl_kind)/dt)-1.0_dbl_kind) > 1.0e-7) then
         write(nu_diag,*) trim(subname),' ERROR dt error, needs to be integer number of seconds, dt=',dt
         call abort_ice(subname//'ERROR: improper dt')
      endif
      msec = msec + idt
      call calendar()

      end subroutine advance_timestep

!=======================================================================
! Update the calendar and time manager info

      subroutine calendar()

! This sets a bunch of internal calendar stuff including history and
! restart frequencies.  These frequencies are relative to the start
! of time which is arbitrarily set to year=0, month=1, day=1, sec=0
! or to the model init time (year_init, month_init, day_init) depending
! on histfreq_base or dumpfreq_base settings.
! Using 'zero' means that the frequencies are repeatable between runs
! regardless of the initial model date.
! One thing to watch for is the size of elapsed hours.  This will
! become a large integer and will overflow if the year is ever
! greater than about 200,000 years.  A check has been added just
! to make sure this doesn't happen.
! The largest integer*4 is about 2^31 = 2*2^10^3 =~ 2*1000^3 = 2.e9
! 2.e9 (hours) / (365*24 hours/year) =~ 228,000 years
! The elapsed hours will overflow integers at some point after that.


!      real (kind=dbl_kind), intent(in), optional :: &
!         ttime                          ! time variable

      ! local variables

      integer (kind=int_kind) :: &
         ns                         , & ! loop index
         yearp,monthp,dayp,hourp    , & ! previous year, month, day, hour
         elapsed_years              , & ! relative elapsed years
         elapsed_months             , & ! relative elapsed months
         elapsed_days               , & ! relative elapsed days
         elapsed_hours                  ! relative elapsed hours
      integer (kind=int8_kind) :: &
         elapsed_seconds                ! relative elapsed seconds
      logical (kind=log_kind) :: &
         dump_now                       ! restart stream due now
      character(len=*),parameter :: subname='(calendar)'

      yearp=myear
      monthp=mmonth
      dayp=mday
      hourp=hour
      new_year=.false.
      new_month=.false.
      new_day=.false.
      new_hour=.false.
      write_history(:)=.false.
      write_restart=0
      write_diag=.false.
      write_diag_netcdf=.false.

      call update_date(myear,mmonth,mday,msec)
      call set_calendar(myear)

      if (myear > myear_max) then
         write(nu_diag,*) trim(subname),' ERROR year too large, ',myear,myear_max
         call abort_ice(subname//'ERROR: model year too large')
      endif

      idate = (myear)*10000 + mmonth*100 + mday ! date (yyyymmdd)
      yday = daycal(mmonth) + mday            ! day of the year
      hour = int(msec/seconds_per_hour)

      call calendar_date2time(myear,mmonth,mday,msec,timesecs)

      !--- compute other stuff

#if defined (CESMCOUPLED) || defined (GEOSCOUPLED)
      ! skip setting stop_now and dump_last write_restart
#else
      if (istep >= npt+1)  stop_now = 1
      if (istep == npt .and. dump_last) write_restart = 1 ! last timestep
#endif
      if (myear  /= yearp)  new_year = .true.
      if (mmonth /= monthp) new_month = .true.
      if (mday   /= dayp)   new_day = .true.
      if (hour   /= hourp)  new_hour = .true.

      ! History writing flags

      do ns = 1, nstreams

         call compute_relative_elapsed(histfreq_base(ns), elapsed_years, elapsed_months, elapsed_days, elapsed_hours, &
                                       elapsed_seconds)

         select case (histfreq_unit(ns))
         case ("n")
            if (new_day  .and. histfreq_n(ns)/=0) then
               if (mday == histfreq_n(ns)) &
                   write_history(ns) = .true.
            endif
         case ("g")
            ! grid file
            write_history(ns)=.true.
         case default
            if (freq_now(histfreq_unit(ns), histfreq_n(ns), istep1, &
                elapsed_years, elapsed_months, elapsed_days, elapsed_hours, elapsed_seconds)) &
               write_history(ns) = .true.
         end select

      enddo

      ! Restart writing flag, set dumpfreq_unit to 'x" if stream is written once

      do ns = 1, max_nstrm

         call compute_relative_elapsed(dumpfreq_base(ns), elapsed_years, elapsed_months, elapsed_days, elapsed_hours, &
                                       elapsed_seconds)

         if (dumpfreq_unit(ns)(1:1) == 'n') then
            dump_now = new_day .and. mday == dumpfreq_n(ns)
         else
            dump_now = freq_now(dumpfreq_unit(ns)(1:1), dumpfreq_n(ns), istep1, &
                                elapsed_years, elapsed_months, elapsed_days, elapsed_hours, elapsed_seconds)
         endif
         if (dump_now) then
            write_restart = 1
            if (dumpfreq_unit(ns)(2:2) == '1') dumpfreq_unit(ns) = 'x'
         endif
      enddo

      if (force_restart_now) write_restart = 1

      ! Diagnostics writing flags, always aligned with the calendar

      call compute_relative_elapsed('zero', elapsed_years, elapsed_months, elapsed_days, elapsed_hours, &
                                    elapsed_seconds)
      write_diag = freq_now(diagfreq_unit, diagfreq_n, istep, &
                            elapsed_years, elapsed_months, elapsed_days, elapsed_hours, elapsed_seconds)
      write_diag_netcdf = freq_now(diagnc_unit, diagnc_n, istep, &
                            elapsed_years, elapsed_months, elapsed_days, elapsed_hours, elapsed_seconds)

      if (my_task == master_task .and. write_diag &
                                 .and. stop_now /= 1) then
        write(nu_diag,*) ' '
        write(nu_diag,'(a7,i10,4x,a6,i10,4x,a4,i10)') &
             'istep1:', istep1, 'idate:', idate, 'sec:', msec
      endif

      end subroutine calendar

!=======================================================================
! Whether output with frequency unit and count is due at this timestep,
! given the relative elapsed time since the frequency base.
! unit is 'y','m','d','h','s','1' (timesteps), anything else ('x') is never.
! Units are lower case, converted when the namelist is read.

      logical function freq_now(unit, n, step, ey, em, ed, eh, es)

      character(len=*), intent(in) :: &
         unit                      ! frequency unit

      integer(kind=int_kind), intent(in) :: &
         n                     , & ! frequency count, 0 is never
         step                  , & ! timestep count for unit '1'
         ey, em, ed, eh            ! relative elapsed year, month, day, hour

      integer(kind=int8_kind), intent(in) :: &
         es                        ! relative elapsed seconds

      freq_now = .false.
      if (n == 0) return

      select case (unit)
      case ("y")
         if (new_year  .and. mod(ey, n)==0) freq_now = .true.
      case ("m")
         if (new_month .and. mod(em, n)==0) freq_now = .true.
      case ("d")
         if (new_day   .and. mod(ed, n)==0) freq_now = .true.
      case ("h")
         if (new_hour  .and. mod(eh, n)==0) freq_now = .true.
      case ("s")
         ! true when a multiple of n seconds falls in this timestep
         if (istep > 0 .and. mod(es, int(n,int8_kind)) < nint(dt,int8_kind)) freq_now = .true.
      case ("1")
         if (mod(step, n)==0) freq_now = .true.
      end select

      end function freq_now

!=======================================================================
! Set the model calendar data for year

      subroutine set_calendar(year)

      integer (kind=int_kind), intent(in) :: year   ! current year

      ! Internal variable
      character(len=*),parameter :: subname='(set_calendar)'

      call compute_calendar_data(year,daymo,daycal,dayyr)

      end subroutine set_calendar

!=======================================================================
! Add and reconcile date
! delta time arguments are optional

      subroutine update_date(ayear,amon,aday,asec,dyear,dmon,dday,dsec)

      integer (kind=int_kind), intent(inout) :: ayear, amon, aday, asec  ! year, month, day, sec
      integer (kind=int_kind), intent(in), optional :: dyear, dmon, dday, dsec  ! delta year, month, day, sec

      ! local variables
      integer (kind=int_kind) :: tdaymo (months_per_year)   ! days per month
      integer (kind=int_kind) :: tdaycal(months_per_year+1) ! day count per month
      integer (kind=int_kind) :: tdayyr                     ! days in year
      real    (kind=dbl_kind) :: secday ! seconds per day
      integer (kind=int_kind) :: isecday  ! seconds per day
      integer (kind=int_kind) :: delta
      character(len=*),parameter :: subname='(update_date)'

      call icepack_query_parameters(secday_out=secday)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)
      isecday = nint(secday)

      ! order matters.  think about adding 1 month and 10 days to the 25th of a month
      ! what is the right order?
      ! will add all deltas then reconcile years then months then days then seconds

      if (present(dyear)) ayear = ayear + dyear
      if (present(dmon)) amon = amon + dmon
      if (present(dday)) aday = aday + dday
      if (present(dsec)) asec = asec + dsec

      ! adjust negative data first
      ! reconcile months - years
      do while (amon <= 0)
         delta = int((abs(amon))/months_per_year) + 1
         ayear = ayear - delta
         amon = amon + delta*months_per_year
      enddo
      call compute_calendar_data(ayear,tdaymo,tdaycal,tdayyr)

      ! reconcile days - months - years
      do while (aday <= 0)
         amon = amon - 1
         do while (amon <= 0)
            delta = int((abs(amon))/months_per_year) + 1
            ayear = ayear - delta
            amon = amon + delta*months_per_year
            call compute_calendar_data(ayear,tdaymo,tdaycal,tdayyr)
         enddo
         aday = aday + tdaymo(amon)
      enddo

      ! reconcile seconds - days - months - years
      if (asec < 0) then
         delta = int(abs(asec)/isecday) + 1
         aday = aday - delta
         asec = asec + delta*isecday
      endif
      do while (aday <= 0)
         amon = amon - 1
         do while (amon <= 0)
            delta = int((abs(amon))/months_per_year) + 1
            ayear = ayear - delta
            amon = amon + delta*months_per_year
            call compute_calendar_data(ayear,tdaymo,tdaycal,tdayyr)
         enddo
         aday = aday + tdaymo(amon)
      enddo

      ! check for negative data
      if (ayear < 0 .or. amon <= 0 .or. aday <= 0 .or. asec < 0) then
         write(nu_diag,*) trim(subname),' ERROR in dateA, ',ayear,amon,aday,asec
         call abort_ice(subname//'ERROR: in date')
      endif

      ! reconcile months - years
      do while (amon > months_per_year)
         delta = int((amon-1)/months_per_year)
         ayear = ayear + delta
         amon = amon - delta*months_per_year
      enddo
      call compute_calendar_data(ayear,tdaymo,tdaycal,tdayyr)

      ! reconcile days - months - years
      do while (aday > tdaymo(amon))
         aday = aday - tdaymo(amon)
         amon = amon + 1
         do while (amon > months_per_year)
            delta = int((amon-1)/months_per_year)
            ayear = ayear + delta
            amon = amon - delta*months_per_year
            call compute_calendar_data(ayear,tdaymo,tdaycal,tdayyr)
         enddo
      enddo

      ! reconcile seconds - days - months - years
      if (asec >= isecday) then
         delta = int(asec/isecday)
         aday = aday + delta
         asec = asec - delta*isecday
      endif
      do while (aday > tdaymo(amon))
         aday = aday - tdaymo(amon)
         amon = amon + 1
         do while (amon > months_per_year)
            delta = int((amon-1)/months_per_year)
            ayear = ayear + delta
            amon = amon - delta*months_per_year
            call compute_calendar_data(ayear,tdaymo,tdaycal,tdayyr)
         enddo
      enddo

      ! check for negative data, just in case
      if (ayear < 0 .or. amon <= 0 .or. aday <= 0 .or. asec < 0) then
         write(nu_diag,*) trim(subname),' ERROR in dateB, ',ayear,amon,aday,asec
         call abort_ice(subname//'ERROR: in date')
      endif

      end subroutine update_date

!=======================================================================

! Set internal calendar date from timesecs input
! Needed for binary restarts where only timesecs is on the restart file

      subroutine set_date_from_timesecs(ttimesecs)

      real (kind=dbl_kind), intent(in) :: ttimesecs   ! seconds since init date

      ! Internal variable
      character(len=*),parameter :: subname='(set_date_from_timesecs)'

      timesecs = ttimesecs
      call calendar_time2date(ttimesecs,myear,mmonth,mday,msec,year_init,month_init,day_init,sec_init)

      end subroutine set_date_from_timesecs

!=======================================================================
! Compute elapsed days from year0,month0,day0 to year1,month1,day1
! Same day results in 0 elapsed days

      integer function compute_days_between(year0,month0,day0,year1,month1,day1)

      integer (kind=int_kind), intent(in) :: year0   ! start year
      integer (kind=int_kind), intent(in) :: month0  ! start month
      integer (kind=int_kind), intent(in) :: day0    ! start day
      integer (kind=int_kind), intent(in) :: year1   ! end year
      integer (kind=int_kind), intent(in) :: month1  ! end month
      integer (kind=int_kind), intent(in) :: day1    ! end day

      ! Internal variable
      integer (kind=int_kind) :: nday0, nday1
      character(len=*),parameter :: subname='(compute_days_between)'

      nday0 = compute_elapsed_days(year0,month0,day0)
      nday1 = compute_elapsed_days(year1,month1,day1)

      compute_days_between = nday1 - nday0

      end function compute_days_between

!=======================================================================
! compute calendar data based on year

      subroutine compute_calendar_data(ayear,adaymo,adaycal,adayyr)

      integer (kind=int_kind), intent(in)  :: ayear   ! year
      integer (kind=int_kind), intent(out) :: adaymo(:)  ! days per month
      integer (kind=int_kind), intent(out) :: adaycal(:) ! day count per month
      integer (kind=int_kind), intent(out) :: adayyr  ! days per year

      ! Internal variable
      logical (kind=log_kind) :: isleap   ! Leap year logical
      integer (kind=int_kind) :: n
      character(len=*),parameter :: subname='(compute_calendar_data)'

      if (ayear < 0) then
         write(nu_diag,*) trim(subname),' ERROR in ayear = ',ayear
         call abort_ice(subname//'ERROR: in ayear')
      endif

      if (size(adaymo)  /= months_per_year .or. &
          size(adaycal) /= months_per_year+1 ) then
         call abort_ice(subname//'ERROR: in argument sizes')
      endif

      if (trim(calendar_type) == ice_calendar_gregorian .or. &
          trim(calendar_type) == ice_calendar_proleptic_gregorian ) then

         isleap = .false. ! not a leap year
         if (mod(ayear,  4) == 0) isleap = .true.
         if (mod(ayear,100) == 0) isleap = .false.
         if (mod(ayear,400) == 0) isleap = .true.

         if (isleap) then
            adaymo = daymo366
         else
            adaymo = daymo365
         endif

      elseif (trim(calendar_type) == trim(ice_calendar_360day)) then
         adaymo = daymo360
      else
         adaymo = daymo365
      endif

      adaycal(1) = 0
      do n = 1, months_per_year
         adaycal(n+1) = adaycal(n) + adaymo(n)
      enddo
      adayyr=adaycal(months_per_year+1)

      end subroutine compute_calendar_data

!=======================================================================
! Compute elapsed days from 0000-01-01 to year1,month1,day1
! 0000-01-01 is 0 elapsed days

      integer function compute_elapsed_days(ayear,amonth,aday)

      integer (kind=int_kind), intent(in) :: ayear   ! year
      integer (kind=int_kind), intent(in) :: amonth  ! month
      integer (kind=int_kind), intent(in) :: aday    ! day

      ! Internal variable
      integer (kind=int_kind) :: ced_nday, n
      integer (kind=int_kind) :: lyear,lmonth,lday,lsec
      integer (kind=int_kind) :: tdaymo (months_per_year)   ! days per month
      integer (kind=int_kind) :: tdaycal(months_per_year+1) ! day count per month
      integer (kind=int_kind) :: tdayyr                     ! days in year
      character(len=*),parameter :: subname='(compute_elapsed_days)'

      ! use 0000-01-01 as base, year 0 is a leap year
      ! this must be implemented consistent with set_calendar

      lyear = ayear
      lmonth = amonth
      lday = aday
      lsec = 0

      if (lyear < 0 .or. lmonth <= 0 .or. lday <= 0) then
         write(nu_diag,*) trim(subname),' ERROR for year,month,day = ',lyear,lmonth,lday
         call abort_ice(subname//'ERROR: illegal date')
      elseif (lmonth > months_per_year) then
         call update_date(lyear,lmonth,lday,lsec)
      endif

      ! compute days from year 0000-01-01 to year-01-01
      ! don't loop thru years for performance reasons
      if (trim(calendar_type) == ice_calendar_gregorian .or. &
          trim(calendar_type) == ice_calendar_proleptic_gregorian) then
         if (lyear == 0) then
            ced_nday = 0
         else
            ced_nday = lyear * 365 + 1 + (lyear-1)/4 - (lyear-1)/100 + (lyear-1)/400
         endif
      else
         ced_nday = lyear * daycal(months_per_year+1)
      endif

      ! now compute days in this year
      call compute_calendar_data(lyear,tdaymo,tdaycal,tdayyr)

      do n = 1, lmonth-1
         ced_nday = ced_nday + tdaymo(n)
      enddo

      if (lday <= tdaymo(lmonth)) then
         ced_nday = ced_nday + lday - 1
      else
         write(nu_diag,*) trim(subname),' ERROR for year,month,day = ',ayear,amonth,aday
         call abort_ice(subname//'ERROR: illegal day in month')
      endif

      compute_elapsed_days = ced_nday

      end function compute_elapsed_days

!=======================================================================
! Compute time in seconds from input calendar date
! relative to year_init, month_init, day_init, sec_init unless _ref values passed in
! For santity, must pass all four ref values or none

      subroutine calendar_date2time(ayear,amon,aday,asec,atimesecs,year_ref,mon_ref,day_ref,sec_ref)

      integer(kind=int_kind), intent(in)  :: &
        ayear,amon,aday,asec                              ! year, month, day, sec of ttimesecs
      real   (kind=dbl_kind), intent(out) :: atimesecs   ! seconds since init date
      integer(kind=int_kind), intent(in), optional  :: &
        year_ref,mon_ref,day_ref,sec_ref                  ! year, month, day, sec reference time

      ! Internal variable
      real    (kind=dbl_kind) :: secday
      integer (kind=int_kind) :: elapsed_days ! since beginning this run
      integer (kind=int_kind) :: lyear_ref,lmon_ref,lday_ref,lsec_ref  ! local reference year, month, day, sec
      integer (kind=int_kind) :: cnt
      character(len=*),parameter :: subname='(calendar_date2time)'

      ! set reference date and check that 0 or 4 optional arguments are passed
      cnt = 0
      if (present(year_ref)) then
         lyear_ref = year_ref
         cnt = cnt + 1
      else
         lyear_ref = year_init
      endif
      if (present(mon_ref)) then
         lmon_ref = mon_ref
         cnt = cnt + 1
      else
         lmon_ref = month_init
      endif
      if (present(day_ref)) then
         lday_ref = day_ref
         cnt = cnt + 1
      else
         lday_ref = day_init
      endif
      if (present(sec_ref)) then
         lsec_ref = sec_ref
         cnt = cnt + 1
      else
         lsec_ref = sec_init
      endif
      if (cnt /= 0 .and. cnt /= 4) then
         write(nu_diag,*) trim(subname),' ERROR in ref args, must pass 0 or 4 '
         call abort_ice(subname//'ERROR: in ref args, must pass 0 or 4')
      endif

      call icepack_query_parameters(secday_out=secday)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      elapsed_days = compute_days_between(lyear_ref,lmon_ref,lday_ref,ayear,amon,aday)
      atimesecs = real(elapsed_days,kind=dbl_kind)*secday + &
                  real(asec,kind=dbl_kind) - real(lsec_ref,kind=dbl_kind)

      end subroutine calendar_date2time

!=======================================================================
! Compute calendar date from input time in seconds
! relative to year_init, month_init, day_init, sec_init or ref data if passed.
! For sanity, require all four or no ref values.
! Implemented to minimize accumulating errors and avoid overflows
! and perform well.

      subroutine calendar_time2date(atimesecs,ayear,amon,aday,asec,year_ref,mon_ref,day_ref,sec_ref)

      real   (kind=dbl_kind), intent(in)  :: atimesecs            ! seconds since init date
      integer(kind=int_kind), intent(out) :: &
        ayear,amon,aday,asec              ! year, month, day, sec of timesecs
      integer(kind=int_kind), intent(in), optional  :: &
        year_ref,mon_ref,day_ref,sec_ref  ! year, month, day, sec reference time

      ! Internal variable
      integer (kind=int_kind) :: ndays
      integer (kind=int_kind) :: tyear, tmon, tday, tsec     ! temporaries
      integer (kind=int_kind) :: tdaymo (months_per_year)   ! days per month
      integer (kind=int_kind) :: tdaycal(months_per_year+1) ! day count per month
      integer (kind=int_kind) :: tdayyr                     ! days in year
      real (kind=dbl_kind) :: secday, rdays, ltimesecs
      integer (kind=int_kind) :: lyear_ref,lmon_ref,lday_ref,lsec_ref  ! local reference year, month, day, sec
      integer (kind=int_kind) :: cnt
      character(len=*),parameter :: subname='(calendar_time2date)'

      call icepack_query_parameters(secday_out=secday)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      ! we could allow negative atimesecs, but this shouldn't be needed
      if (atimesecs < 0._dbl_kind) then
         write(nu_diag,*) trim(subname),' ERROR in atimesecs ',atimesecs
         call abort_ice(subname//'ERROR: in atimesecs')
      endif

      ! set reference date and check that 0 or 4 optional arguments are passed
      cnt = 0
      if (present(year_ref)) then
         lyear_ref = year_ref
         cnt = cnt + 1
      else
         lyear_ref = year_init
      endif
      if (present(mon_ref)) then
         lmon_ref = mon_ref
         cnt = cnt + 1
      else
         lmon_ref = month_init
      endif
      if (present(day_ref)) then
         lday_ref = day_ref
         cnt = cnt + 1
      else
         lday_ref = day_init
      endif
      if (present(sec_ref)) then
         lsec_ref = sec_ref
         cnt = cnt + 1
      else
         lsec_ref = sec_init
      endif
      if (cnt /= 0 .and. cnt /= 4) then
         write(nu_diag,*) trim(subname),' ERROR in ref args, must pass 0 or 4 '
         call abort_ice(subname//'ERROR: in ref args, must pass 0 or 4')
      endif

! -------------------------------------------------------------------
! tcraig, this is risky because atimesecs is real and could be very large
!      ayear = lyear_ref
!      amon = lmon_ref
!      aday = lday_ref
!      asec = lsec_ref
!
!      call update_date(ayear,amon,aday,asec,dsec=nint(atimesecs))
!      return
! -------------------------------------------------------------------

      ! initial guess
      tyear = lyear_ref
      tmon = 1
      tday = 1
      tsec = 0

      ! add initial seconds to timesecs and treat lsec_ref as zero
      ltimesecs = atimesecs + real(lsec_ref,kind=dbl_kind)

      ! first estimate of tyear
      call compute_calendar_data(tyear,tdaymo,tdaycal,tdayyr)
      rdays = ltimesecs/secday
      tyear = tyear + int(rdays)/tdayyr

      ! reduce estimate of tyear if ndays > rdays
      ndays = compute_days_between(lyear_ref,lmon_ref,lday_ref,tyear,tmon,tday)
      if (ndays > int(rdays)) then
         tyear = tyear - (ndays - int(rdays))/tdayyr - 1
         ndays = compute_days_between(lyear_ref,lmon_ref,lday_ref,tyear,tmon,tday)
      endif
      call compute_calendar_data(tyear,tdaymo,tdaycal,tdayyr)

      ! compute residual days, switch to integers, compute date
      rdays = ltimesecs/secday
      tday = int(rdays) - ndays + 1

      do while (tday > tdaymo(tmon))
         tday = tday - tdaymo(tmon)
         tmon = tmon + 1
         do while (tmon > months_per_year)
            tmon = tmon - months_per_year
            tyear = tyear + 1
            call compute_calendar_data(tyear,tdaymo,tdaycal,tdayyr)
         enddo
      enddo

      ndays = compute_days_between(lyear_ref,lmon_ref,lday_ref,tyear,tmon,tday)
      tsec = int(ltimesecs - real(ndays,kind=dbl_kind)*secday)
      if (tsec > secday) then
         write(nu_diag,*) trim(subname),' ERROR in seconds, ',tyear,tmon,tday,tsec
         call abort_ice(subname//'ERROR: in seconds')
      endif

      ayear = tyear
      amon = tmon
      aday = tday
      asec = tsec

      end subroutine calendar_time2date

!=======================================================================
! Compute hours, minutes, seconds from seconds

      subroutine calendar_sec2hms(seconds, hh, mm, ss)

      integer(kind=int_kind), intent(in)  :: &
         seconds                      ! calendar seconds in day
      integer(kind=int_kind), intent(out) :: &
         hh, mm, ss                   ! output hours, minutes, seconds

      character(len=*),parameter :: subname='(calendar_sec2hms)'

      if (seconds >= seconds_per_day) then
         write(nu_diag,*) trim(subname),' ERROR seconds >= seconds_per_day, ',seconds,seconds_per_day
         call abort_ice(subname//'ERROR: in seconds')
      endif
      hh = seconds/(seconds_per_hour)
      mm = (seconds - hh*seconds_per_hour)/seconds_per_minute
      ss = (seconds - hh*seconds_per_hour - mm*seconds_per_minute)

      end subroutine calendar_sec2hms

!=======================================================================
! Compute relative elapsed years, months, days, hours from base time

      subroutine compute_relative_elapsed(base, ey, em, ed, eh, es)

      character(len=*), intent(in) :: base
      integer(kind=int_kind), intent(out) :: &
        ey, em, ed, eh            ! relative elapsed year, month, day, hour
      integer(kind=int8_kind), intent(out) :: &
        es                        ! relative elapsed seconds

      character(len=*),parameter :: subname='(compute_relative_elapsed)'

      if (base == 'zero') then
         ey = myear
         em = ey * months_per_year + mmonth - 1
         ed = compute_days_between(0,1,1,myear,mmonth,mday)
         eh = ed * hours_per_day + hour
         es = int(ed,int8_kind) * int(seconds_per_day,int8_kind) + int(msec,int8_kind)
      elseif (base == 'init') then
         ey = myear - year_init
         em = ey * months_per_year + (mmonth - month_init)
         ed = compute_days_between(year_init,month_init,day_init,myear,mmonth,mday)
         eh = ed * hours_per_day + hour
         es = int(ed,int8_kind) * int(seconds_per_day,int8_kind) + int(msec - sec_init,int8_kind)
      else
         write(nu_diag,*) trim(subname),' ERROR base not recognized, ',trim(base)
         call abort_ice(subname//'ERROR: base value invalid')
      endif

!      if (my_task == master_task) then
!         write(nu_diag,*) subname,' ey',ey
!         write(nu_diag,*) subname,' em',em
!         write(nu_diag,*) subname,' ed',ed
!         write(nu_diag,*) subname,' eh',eh
!      endif

       end subroutine compute_relative_elapsed

!=======================================================================
! Lower case copy of a string, used for the frequency unit namelist
! settings and history field flags, which accept upper and lower case

      elemental function lower_case(str)

      character(len=*), intent(in) :: str
      character(len=len(str)) :: lower_case

      integer(kind=int_kind) :: n, ic

      lower_case = str
      do n = 1, len(str)
         ic = iachar(str(n:n))
         if (ic >= iachar('A') .and. ic <= iachar('Z')) &
            lower_case(n:n) = achar(ic + iachar('a') - iachar('A'))
      enddo

      end function lower_case

!=======================================================================

      end module ice_calendar

!=======================================================================
