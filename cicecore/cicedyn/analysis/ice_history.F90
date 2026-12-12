!=======================================================================
! Driver for core history output
!
! The following variables are currently hard-wired as snapshots
!   (instantaneous rather than time-averages):
!   divu, shear, vort, sig1, sig2, sigP, trsig, mlt_onset,
!   frz_onset, hisnap, aisnap
!
! Options for histfreq_unit: '1','s','h','d','m','y','n','x', where n means
!   day histfreq_n of each month and x means that the output stream will
!   not be used (recommended for efficiency).  'g' is not a namelist
!   option, it is set internally for the grid file when grid_outfile is true.
! histfreq_n can be any nonnegative integer, where 0 means that the
!   corresponding histfreq_unit frequency will not be used.
! The flags (f_<field>) can be set to '1','s','h','d','m','y','n' or 'x', where
!   x means the field will not be written.  To output the same field at
!   more than one frequency, for instance monthy and daily, set
!   f_<field> = 'md'.  histfreq_unit and the flags accept upper or lower case.
!
! authors Tony Craig and Bruce Briegleb, NCAR
!         Elizabeth C. Hunke and William H. Lipscomb, LANL
!         C. M. Bitz, UW
!
! 2004 WHL: Block structure added
! 2006 ECH: Accepted some CESM code into mainstream CICE
!           Added ice_present, aicen, vicen; removed aice1...10, vice1...1.
!           Added histfreq_n and histfreq='h' options, removed histfreq='w'
!           Converted to free source form (F90)
!           Added option for binary output instead of netCDF
! 2009 D Bailey and ECH: Generalized for multiple frequency output
! 2010 Alison McLaren and ECH: Added 3D capability

      module ice_history

      use ice_kinds_mod
      use ice_communicate, only: my_task, master_task
      use ice_constants, only: c0, c1, c2, c100, c360, c180, &
          p001, p25, p5, mps_to_cmpdy, kg_to_g, spval_dbl
      use ice_fileunits, only: nu_nml, nml_filename, nu_diag, &
          get_fileunit, release_fileunit, flush_fileunit
      use ice_exit, only: abort_ice
      use icepack_intfc, only: icepack_warnings_flush, icepack_warnings_aborted
      use icepack_intfc, only: icepack_snow_temperature, icepack_ice_temperature
      use icepack_intfc, only: icepack_query_parameters, &
          icepack_query_tracer_flags, icepack_query_tracer_indices

      implicit none
      private
      public :: init_hist, accum_hist

!=======================================================================

      contains

!=======================================================================

! Initialize history files
!
! authors Tony Craig, NCAR
!         Elizabeth C. Hunke, LANL
!         C.M. Bitz, UW
!         Bruce P. Briegleb, NCAR
!         William H. Lipscomb, LANL

      subroutine init_hist (dt)

      use ice_calendar, only: lower_case
      use ice_blocks, only: nx_block, ny_block
      use ice_broadcast, only: broadcast_scalar, broadcast_array
      use ice_calendar, only: yday, days_per_year, histfreq_unit, &
          histfreq_n, nstreams
      use ice_domain_size, only: max_blocks, max_nstrm, nilyr, nslyr, nblyr, ncat, nfsd
      use ice_dyn_shared, only: kdyn
      use ice_flux, only: mlt_onset, frz_onset, albcnt, snwcnt
      use ice_grid, only: grid_ice, grid_outfile,      &
          grid_atm_thrm, grid_atm_dynu, grid_atm_dynv, &
          grid_ocn_thrm, grid_ocn_dynu, grid_ocn_dynv
      use ice_history_shared ! everything
      use ice_history_mechred, only: init_hist_mechred_2D, init_hist_mechred_3Dc
      use ice_history_pond, only: init_hist_pond_2D, init_hist_pond_3Dc
      use ice_history_snow, only: init_hist_snow_2D, init_hist_snow_3Dc
      use ice_history_bgc, only:init_hist_bgc_2D, init_hist_bgc_3Dc, &
          init_hist_bgc_3Db, init_hist_bgc_3Da
      use ice_history_drag, only: init_hist_drag_2D
      use ice_history_fsd, only: init_hist_fsd_2D, init_hist_fsd_3Df, &
          init_hist_fsd_4Df, f_afsd, f_afsdn
      use ice_restart_shared, only: restart
      use ice_fileunits, only: goto_nml

      real (kind=dbl_kind), intent(in) :: &
         dt      ! time step

      ! local variables

      real (kind=dbl_kind) :: rhofresh, Tffresh, secday, rad_to_deg
      logical (kind=log_kind) :: formdrag
      logical (kind=log_kind) :: tr_iage, tr_FY, tr_lvl, tr_pond, tr_aero, tr_brine
      logical (kind=log_kind) :: tr_fsd, tr_snow
      logical (kind=log_kind) :: skl_bgc, solve_zbgc, z_tracers
      integer (kind=int_kind) :: n, ns, ns1, ns2
      integer (kind=int_kind), dimension(max_nstrm) :: &
         ntmp
      integer (kind=int_kind) :: nml_error ! namelist i/o error flag
      character (len=25) ::               &
         str2D_gat, str2d_gau, str2d_gav, &  ! dimensions for t, u, v atm grid (ga)
         str2D_got, str2d_gou, str2d_gov     ! dimensions for t, u, v ocn grid (go)
      character (len=25) ::               &
         cstr_gat, cstr_gau, cstr_gav,    &  ! mask area name for t, u, v atm grid (ga)
         cstr_got, cstr_gou, cstr_gov        ! mask area name for t, u, v ocn grid (go)
      character (len=25) ::               &
         gridstr2D, gridstr                  ! temporary string names
      character(len=char_len)      :: description
      character(len=char_len_long) :: tmpstr2 ! for namelist check
      character(len=char_len)      :: nml_name ! text namelist name

      character(len=*), parameter :: subname = '(init_hist)'

      !-----------------------------------------------------------------
      ! set atm/ocn forcing grids
      !-----------------------------------------------------------------

      !--- ATM ---

      if     (grid_atm_thrm == 'T') then
         str2D_gat = tstr2D
         cstr_gat  = tcstr
      elseif (grid_atm_thrm == 'U') then
         str2D_gat = ustr2D
         cstr_gat  = ucstr
      elseif (grid_atm_thrm == 'N') then
         str2D_gat = nstr2D
         cstr_gat  = ncstr
      elseif (grid_atm_thrm == 'E') then
         str2D_gat = estr2D
         cstr_gat  = ecstr
      endif

      if     (grid_atm_dynu == 'T') then
         str2D_gau = tstr2D
         cstr_gau  = tcstr
      elseif (grid_atm_dynu == 'U') then
         str2D_gau = ustr2D
         cstr_gau  = ucstr
      elseif (grid_atm_dynu == 'N') then
         str2D_gau = nstr2D
         cstr_gau  = ncstr
      elseif (grid_atm_dynu == 'E') then
         str2D_gau = estr2D
         cstr_gau  = ecstr
      endif

      if     (grid_atm_dynv == 'T') then
         str2D_gav = tstr2D
         cstr_gav  = tcstr
      elseif (grid_atm_dynv == 'U') then
         str2D_gav = ustr2D
         cstr_gav  = ucstr
      elseif (grid_atm_dynv == 'N') then
         str2D_gav = nstr2D
         cstr_gav  = ncstr
      elseif (grid_atm_dynv == 'E') then
         str2D_gav = estr2D
         cstr_gav  = ecstr
      endif

      !--- OCN ---

      if     (grid_ocn_thrm == 'T') then
         str2D_got = tstr2D
         cstr_got  = tcstr
      elseif (grid_ocn_thrm == 'U') then
         str2D_got = ustr2D
         cstr_got  = ucstr
      elseif (grid_ocn_thrm == 'N') then
         str2D_got = nstr2D
         cstr_got  = ncstr
      elseif (grid_ocn_thrm == 'E') then
         str2D_got = estr2D
         cstr_got  = ecstr
      endif

      if     (grid_ocn_dynu == 'T') then
         str2D_gou = tstr2D
         cstr_gou  = tcstr
      elseif (grid_ocn_dynu == 'U') then
         str2D_gou = ustr2D
         cstr_gou  = ucstr
      elseif (grid_ocn_dynu == 'N') then
         str2D_gou = nstr2D
         cstr_gou  = ncstr
      elseif (grid_ocn_dynu == 'E') then
         str2D_gou = estr2D
         cstr_gou  = ecstr
      endif

      if     (grid_ocn_dynv == 'T') then
         str2D_gov = tstr2D
         cstr_gov  = tcstr
      elseif (grid_ocn_dynv == 'U') then
         str2D_gov = ustr2D
         cstr_gov  = ucstr
      elseif (grid_ocn_dynv == 'N') then
         str2D_gov = nstr2D
         cstr_gov  = ncstr
      elseif (grid_ocn_dynv == 'E') then
         str2D_gov = estr2D
         cstr_gov  = ecstr
      endif


      !-----------------------------------------------------------------
      ! set history dimensions
      !-----------------------------------------------------------------

      ncat_hist = ncat    ! number of thickness categories written <= ncat
      nfsd_hist = nfsd    ! number of floe size categories written <= nfsd
      nzilyr = nilyr      ! vertical dimension (allows alternative grids)
      nzslyr = nslyr      ! snow
      nzblyr = nblyr+2    ! bio grid
      nzalyr = nblyr+4    ! aerosols (2 snow & nblyr+2 bio)

      !-----------------------------------------------------------------
      ! read namelist
      !-----------------------------------------------------------------

      call icepack_query_parameters(rhofresh_out=rhofresh, Tffresh_out=Tffresh, &
         secday_out=secday, rad_to_deg_out=rad_to_deg)
      call icepack_query_parameters(formdrag_out=formdrag, skl_bgc_out=skl_bgc, &
         solve_zbgc_out=solve_zbgc, z_tracers_out=z_tracers)
      call icepack_query_tracer_flags(tr_iage_out=tr_iage, tr_FY_out=tr_FY,     &
         tr_lvl_out=tr_lvl, tr_pond_out=tr_pond, tr_aero_out=tr_aero,           &
         tr_brine_out=tr_brine, tr_fsd_out=tr_fsd, tr_snow_out=tr_snow)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname,     &
         file=__FILE__, line=__LINE__)

      if (my_task == master_task) then
         nml_name = 'icefields_nml'
         write(nu_diag,*) subname,' Reading ', trim(nml_name)

         ! open file
         call get_fileunit(nu_nml)
         open (nu_nml, file=trim(nml_filename), status='old',iostat=nml_error)
         if (nml_error /= 0) then
            call abort_ice(subname//' ERROR: '//trim(nml_name)//' open file '// &
               trim(nml_filename), file=__FILE__, line=__LINE__)
         endif

         ! seek to this namelist
         call goto_nml(nu_nml,trim(nml_name),nml_error)
         if (nml_error /= 0) then
            call abort_ice(subname//' ERROR: searching for '// trim(nml_name), &
               file=__FILE__, line=__LINE__)
         endif

         ! read namelist
         nml_error =  1
         do while (nml_error > 0)
            read(nu_nml, nml=icefields_nml,iostat=nml_error)
            ! check if error
            if (nml_error /= 0) then
               ! backspace and re-read erroneous line
               backspace(nu_nml)
               read(nu_nml,fmt='(A)') tmpstr2
               call abort_ice(subname//' ERROR: ' // trim(nml_name) // ' reading ' // &
                    trim(tmpstr2), file=__FILE__, line=__LINE__)
            endif
         end do

         close(nu_nml)
         call release_fileunit(nu_nml)

         ! history frequency flags are not case sensitive
         f_CMIP       = lower_case(f_CMIP)
         f_hi         = lower_case(f_hi)
         f_hs         = lower_case(f_hs)
         f_snowfrac   = lower_case(f_snowfrac)
         f_snowfracn  = lower_case(f_snowfracn)
         f_Tsfc       = lower_case(f_Tsfc)
         f_aice       = lower_case(f_aice)
         f_aice_init  = lower_case(f_aice_init)
         f_uvel       = lower_case(f_uvel)
         f_vvel       = lower_case(f_vvel)
         f_icespd     = lower_case(f_icespd)
         f_icedir     = lower_case(f_icedir)
         f_uatm       = lower_case(f_uatm)
         f_vatm       = lower_case(f_vatm)
         f_atmspd     = lower_case(f_atmspd)
         f_atmdir     = lower_case(f_atmdir)
         f_fswup      = lower_case(f_fswup)
         f_fswdn      = lower_case(f_fswdn)
         f_flwdn      = lower_case(f_flwdn)
         f_snow       = lower_case(f_snow)
         f_snow_ai    = lower_case(f_snow_ai)
         f_rain       = lower_case(f_rain)
         f_rain_ai    = lower_case(f_rain_ai)
         f_sst        = lower_case(f_sst)
         f_sss        = lower_case(f_sss)
         f_uocn       = lower_case(f_uocn)
         f_vocn       = lower_case(f_vocn)
         f_ocnspd     = lower_case(f_ocnspd)
         f_ocndir     = lower_case(f_ocndir)
         f_sice       = lower_case(f_sice)
         f_frzmlt     = lower_case(f_frzmlt)
         f_fswfac     = lower_case(f_fswfac)
         f_fswint_ai  = lower_case(f_fswint_ai)
         f_fswabs     = lower_case(f_fswabs)
         f_fswabs_ai  = lower_case(f_fswabs_ai)
         f_albsni     = lower_case(f_albsni)
         f_alvdr      = lower_case(f_alvdr)
         f_alidr      = lower_case(f_alidr)
         f_alvdf      = lower_case(f_alvdf)
         f_alidf      = lower_case(f_alidf)
         f_alvdr_ai   = lower_case(f_alvdr_ai)
         f_alidr_ai   = lower_case(f_alidr_ai)
         f_alvdf_ai   = lower_case(f_alvdf_ai)
         f_alidf_ai   = lower_case(f_alidf_ai)
         f_albice     = lower_case(f_albice)
         f_albsno     = lower_case(f_albsno)
         f_albpnd     = lower_case(f_albpnd)
         f_coszen     = lower_case(f_coszen)
         f_flat       = lower_case(f_flat)
         f_flat_ai    = lower_case(f_flat_ai)
         f_fsens      = lower_case(f_fsens)
         f_fsens_ai   = lower_case(f_fsens_ai)
         f_flwup      = lower_case(f_flwup)
         f_flwup_ai   = lower_case(f_flwup_ai)
         f_evap       = lower_case(f_evap)
         f_evap_ai    = lower_case(f_evap_ai)
         f_Tair       = lower_case(f_Tair)
         f_Tref       = lower_case(f_Tref)
         f_Qref       = lower_case(f_Qref)
         f_congel     = lower_case(f_congel)
         f_frazil     = lower_case(f_frazil)
         f_snoice     = lower_case(f_snoice)
         f_dsnow      = lower_case(f_dsnow)
         f_meltt      = lower_case(f_meltt)
         f_melts      = lower_case(f_melts)
         f_meltb      = lower_case(f_meltb)
         f_meltl      = lower_case(f_meltl)
         f_fresh      = lower_case(f_fresh)
         f_fresh_ai   = lower_case(f_fresh_ai)
         f_fsalt      = lower_case(f_fsalt)
         f_fsalt_ai   = lower_case(f_fsalt_ai)
         f_fbot       = lower_case(f_fbot)
         f_fhocn      = lower_case(f_fhocn)
         f_fhocn_ai   = lower_case(f_fhocn_ai)
         f_fswthru    = lower_case(f_fswthru)
         f_fswthru_ai = lower_case(f_fswthru_ai)
         f_strairx    = lower_case(f_strairx)
         f_strairy    = lower_case(f_strairy)
         f_strtltx    = lower_case(f_strtltx)
         f_strtlty    = lower_case(f_strtlty)
         f_strcorx    = lower_case(f_strcorx)
         f_strcory    = lower_case(f_strcory)
         f_strocnx    = lower_case(f_strocnx)
         f_strocny    = lower_case(f_strocny)
         f_strintx    = lower_case(f_strintx)
         f_strinty    = lower_case(f_strinty)
         f_taubx      = lower_case(f_taubx)
         f_tauby      = lower_case(f_tauby)
         f_strength   = lower_case(f_strength)
         f_vort       = lower_case(f_vort)
         f_divu       = lower_case(f_divu)
         f_shear      = lower_case(f_shear)
         f_sig1       = lower_case(f_sig1)
         f_sig2       = lower_case(f_sig2)
         f_sigP       = lower_case(f_sigP)
         f_dvidtt     = lower_case(f_dvidtt)
         f_dvidtd     = lower_case(f_dvidtd)
         f_daidtt     = lower_case(f_daidtt)
         f_daidtd     = lower_case(f_daidtd)
         f_dagedtt    = lower_case(f_dagedtt)
         f_dagedtd    = lower_case(f_dagedtd)
         f_mlt_onset  = lower_case(f_mlt_onset)
         f_frz_onset  = lower_case(f_frz_onset)
         f_iage       = lower_case(f_iage)
         f_FY         = lower_case(f_FY)
         f_hisnap     = lower_case(f_hisnap)
         f_aisnap     = lower_case(f_aisnap)
         f_sithick    = lower_case(f_sithick)
         f_sisnthick  = lower_case(f_sisnthick)
         f_siage      = lower_case(f_siage)
         f_siconc     = lower_case(f_siconc)
         f_sisnconc   = lower_case(f_sisnconc)
         f_sisnmass   = lower_case(f_sisnmass)
         f_sitemptop  = lower_case(f_sitemptop)
         f_sitempsnic = lower_case(f_sitempsnic)
         f_sitempbot  = lower_case(f_sitempbot)
         f_sivol      = lower_case(f_sivol)
         f_sispeed    = lower_case(f_sispeed)
         f_sidir      = lower_case(f_sidir)
         f_siu        = lower_case(f_siu)
         f_siv        = lower_case(f_siv)
         f_sidmasstranx = lower_case(f_sidmasstranx)
         f_sidmasstrany = lower_case(f_sidmasstrany)
         f_sistrxdtop = lower_case(f_sistrxdtop)
         f_sistrydtop = lower_case(f_sistrydtop)
         f_sistrxubot = lower_case(f_sistrxubot)
         f_sistryubot = lower_case(f_sistryubot)
         f_sicompstren  = lower_case(f_sicompstren)
         f_sisali     = lower_case(f_sisali)
         f_sihc       = lower_case(f_sihc)
         f_sisnhc     = lower_case(f_sisnhc)
         f_sidconcth  = lower_case(f_sidconcth)
         f_sidconcdyn = lower_case(f_sidconcdyn)
         f_sidmassth  = lower_case(f_sidmassth)
         f_sidmassdyn = lower_case(f_sidmassdyn)
         f_sidmassgrowthwat = lower_case(f_sidmassgrowthwat)
         f_sidmassgrowthbot = lower_case(f_sidmassgrowthbot)
         f_simass     = lower_case(f_simass)
         f_sisaltmass = lower_case(f_sisaltmass)
         f_sidmassgrowthsi= lower_case(f_sidmassgrowthsi)
         f_sidmassevapsubl= lower_case(f_sidmassevapsubl)
         f_sisndmasssubl  = lower_case(f_sisndmasssubl)
         f_sidmassmelttop = lower_case(f_sidmassmelttop)
         f_sidmassmeltbot = lower_case(f_sidmassmeltbot)
         f_sidmassmeltlat = lower_case(f_sidmassmeltlat)
         f_sisndmasssnf   = lower_case(f_sisndmasssnf)
         f_sisndmassmelt  = lower_case(f_sisndmassmelt)
         f_sisndmassdyn   = lower_case(f_sisndmassdyn)
         f_sisndmasssi= lower_case(f_sisndmasssi)
         f_siflswdtop = lower_case(f_siflswdtop)
         f_siflswutop = lower_case(f_siflswutop)
         f_siflswdbot = lower_case(f_siflswdbot)
         f_sifllwdtop = lower_case(f_sifllwdtop)
         f_sifllwutop = lower_case(f_sifllwutop)
         f_siflsenstop= lower_case(f_siflsenstop)
         f_siflsensbot= lower_case(f_siflsensbot)
         f_sifllattop = lower_case(f_sifllattop)
         f_siflcondtop= lower_case(f_siflcondtop)
         f_siflcondbot= lower_case(f_siflcondbot)
         f_sipr       = lower_case(f_sipr)
         f_sifb       = lower_case(f_sifb)
         f_siflsaltbot= lower_case(f_siflsaltbot)
         f_siflfwbot  = lower_case(f_siflfwbot)
         f_siflfwdrain= lower_case(f_siflfwdrain)
         f_siforcetiltx   = lower_case(f_siforcetiltx)
         f_siforcetilty   = lower_case(f_siforcetilty)
         f_siforcecoriolx = lower_case(f_siforcecoriolx)
         f_siforcecorioly = lower_case(f_siforcecorioly)
         f_siforceintstrx = lower_case(f_siforceintstrx)
         f_siforceintstry = lower_case(f_siforceintstry)
         f_siitdconc  = lower_case(f_siitdconc)
         f_siitdsnconc= lower_case(f_siitdsnconc)
         f_siitdthick = lower_case(f_siitdthick)
         f_siitdsnthick   = lower_case(f_siitdsnthick)
         f_sidragbot  = lower_case(f_sidragbot)
         f_sidragtop  = lower_case(f_sidragtop)
         f_sistressave= lower_case(f_sistressave)
         f_sistressmax= lower_case(f_sistressmax)
         f_sidivvel   = lower_case(f_sidivvel)
         f_sishearvel = lower_case(f_sishearvel)
         f_sitimefrac = lower_case(f_sitimefrac)
         f_aicen      = lower_case(f_aicen)
         f_vicen      = lower_case(f_vicen)
         f_vsnon      = lower_case(f_vsnon)
         f_trsig      = lower_case(f_trsig)
         f_icepresent = lower_case(f_icepresent)
         f_fsurf_ai   = lower_case(f_fsurf_ai)
         f_fcondtop_ai= lower_case(f_fcondtop_ai)
         f_fmeltt_ai  = lower_case(f_fmeltt_ai)
         f_fsurfn_ai  = lower_case(f_fsurfn_ai)
         f_fcondtopn_ai  = lower_case(f_fcondtopn_ai)
         f_fmelttn_ai = lower_case(f_fmelttn_ai)
         f_flatn_ai   = lower_case(f_flatn_ai)
         f_fsensn_ai  = lower_case(f_fsensn_ai)
         f_keffn_top  = lower_case(f_keffn_top)
         f_Tinz       = lower_case(f_Tinz)
         f_Sinz       = lower_case(f_Sinz)
         f_Tsnz       = lower_case(f_Tsnz)
         f_a11        = lower_case(f_a11)
         f_a12        = lower_case(f_a12)
         f_e11        = lower_case(f_e11)
         f_e12        = lower_case(f_e12)
         f_e22        = lower_case(f_e22)
         f_s11        = lower_case(f_s11)
         f_s12        = lower_case(f_s12)
         f_s22        = lower_case(f_s22)
         f_yieldstress11 = lower_case(f_yieldstress11)
         f_yieldstress12 = lower_case(f_yieldstress12)
         f_yieldstress22 = lower_case(f_yieldstress22)
      endif

      ! histfreq_unit options ('1','s','h','d','m','y','n'), or 'x' for unused streams
      nstreams = 0
      do ns = 1, max_nstrm
         if (histfreq_unit(ns) == '1' .or. histfreq_unit(ns) == 'h' .or. &
             histfreq_unit(ns) == 'd' .or. histfreq_unit(ns) == 'm' .or. &
             histfreq_unit(ns) == 'y' .or. histfreq_unit(ns) == 'n' .or. &
             histfreq_unit(ns) == 's') then
                nstreams = nstreams + 1
                if (ns >= 2) then
                   if (histfreq_unit(ns-1) == 'x') then
                      call abort_ice(subname//' ERROR: histfreq_unit all non x must be at start of array', &
                           file=__FILE__, line=__LINE__)
                   endif
                endif
         else if (histfreq_unit(ns) /= 'x') then
             write(nu_diag, * ) subname,' ns,histfreq_unit = ',ns,histfreq_unit(ns)
             call abort_ice(subname//' ERROR: histfreq_unit contains illegal element', &
                  file=__FILE__, line=__LINE__)
         endif
      enddo
      if (nstreams == 0 .and. my_task == master_task) write (nu_diag,*) subname,' WARNING: No history output'
      do ns1 = 1, nstreams
         do ns2 = 1, nstreams
            if (histfreq_unit(ns1) == histfreq_unit(ns2) .and. ns1/=ns2                 &
               .and. my_task == master_task) then
               call abort_ice(subname//' ERROR: histfreq_unit elements must be unique', &
                    file=__FILE__, line=__LINE__)
            endif
         enddo
      enddo

      ! Turn on one-time grid output file
      if (grid_outfile) then
         nstreams = nstreams + 1
         histfreq_unit(nstreams) = 'g'
         hist_avg(nstreams) = .false.
         if (my_task == master_task) write (nu_diag,*) subname,' Writing one-time grid file'
      endif

      if (.not. tr_iage) then
         f_iage    = 'x'
         f_dagedtt = 'x'
         f_dagedtd = 'x'
      endif
      if (.not. tr_FY)   f_FY   = 'x'
      if (kdyn /= 2) then
           f_a11       = 'x'
           f_a12       = 'x'
           f_e11       = 'x'
           f_e12       = 'x'
           f_e22       = 'x'
           f_s11       = 'x'
           f_s12       = 'x'
           f_s22       = 'x'
           f_yieldstress11 = 'x'
           f_yieldstress12 = 'x'
           f_yieldstress22 = 'x'
      endif

      ! these must be output at the same frequency because of
      ! cos(zenith angle) averaging
      if (f_albice(1:1) /= 'x' .and. f_albsni(1:1) /= 'x') f_albice = f_albsni
      if (f_albsno(1:1) /= 'x') f_albsno = f_albice
      if (f_albpnd(1:1) /= 'x') f_albpnd = f_albice
      if (f_coszen(1:1) /= 'x' .and. f_albice(1:1) /= 'x') f_coszen = f_albice
      if (f_coszen(1:1) /= 'x' .and. f_albsni(1:1) /= 'x') f_coszen = f_albsni

      ! to prevent array-out-of-bounds when aggregating
      if (f_fmeltt_ai(1:1) /= 'x') f_fmelttn_ai = f_fmeltt_ai

      if (grid_ice == 'CD' .or. grid_ice == 'C') then
         f_uvelE    = f_uvel
         f_vvelE    = f_vvel
         f_icespdE  = f_icespd
         f_icedirE  = f_icedir
         f_uvelN    = f_uvel
         f_vvelN    = f_vvel
         f_icespdN  = f_icespd
         f_icedirN  = f_icedir
         f_strairxN = f_strairx
         f_strairyN = f_strairy
         f_strairxE = f_strairx
         f_strairyE = f_strairy
         f_strocnxN = f_strocnx
         f_strocnyN = f_strocny
         f_strocnxE = f_strocnx
         f_strocnyE = f_strocny
         f_strcorxN = f_strcorx
         f_strcoryN = f_strcory
         f_strcorxE = f_strcorx
         f_strcoryE = f_strcory
         f_strintxN = f_strintx
         f_strintyN = f_strinty
         f_strintxE = f_strintx
         f_strintyE = f_strinty
         f_strtltxN = f_strtltx
         f_strtltyN = f_strtlty
         f_strtltxE = f_strtltx
         f_strtltyE = f_strtlty
         f_taubxN   = f_taubx
         f_taubyN   = f_tauby
         f_taubxE   = f_taubx
         f_taubyE   = f_tauby
      endif

      call broadcast_scalar (f_tlon   , master_task)
      call broadcast_scalar (f_tlat   , master_task)
      call broadcast_scalar (f_ulon   , master_task)
      call broadcast_scalar (f_ulat   , master_task)
      call broadcast_scalar (f_nlon   , master_task)
      call broadcast_scalar (f_nlat   , master_task)
      call broadcast_scalar (f_elon   , master_task)
      call broadcast_scalar (f_elat   , master_task)
      call broadcast_scalar (f_tmask  , master_task)
      call broadcast_scalar (f_umask  , master_task)
      call broadcast_scalar (f_nmask  , master_task)
      call broadcast_scalar (f_emask  , master_task)
      call broadcast_scalar (f_blkmask, master_task)
      call broadcast_scalar (f_tarea  , master_task)
      call broadcast_scalar (f_uarea  , master_task)
      call broadcast_scalar (f_narea  , master_task)
      call broadcast_scalar (f_earea  , master_task)
      call broadcast_scalar (f_dxt    , master_task)
      call broadcast_scalar (f_dyt    , master_task)
      call broadcast_scalar (f_dxu    , master_task)
      call broadcast_scalar (f_dyu    , master_task)
      call broadcast_scalar (f_dxn    , master_task)
      call broadcast_scalar (f_dyn    , master_task)
      call broadcast_scalar (f_dxe    , master_task)
      call broadcast_scalar (f_dye    , master_task)
      call broadcast_scalar (f_HTN    , master_task)
      call broadcast_scalar (f_HTE    , master_task)
      call broadcast_scalar (f_ANGLE  , master_task)
      call broadcast_scalar (f_ANGLET , master_task)
      call broadcast_scalar (f_bounds , master_task)
      call broadcast_scalar (f_NCAT   , master_task)
      call broadcast_scalar (f_VGRDi  , master_task)
      call broadcast_scalar (f_VGRDs  , master_task)
      call broadcast_scalar (f_VGRDb  , master_task)
      call broadcast_scalar (f_VGRDa  , master_task)
      call broadcast_scalar (f_NFSD   , master_task)

!     call broadcast_scalar (f_example, master_task)
      call broadcast_scalar (f_CMIP   , master_task)
      call broadcast_scalar (f_hi     , master_task)
      call broadcast_scalar (f_hs     , master_task)
      call broadcast_scalar (f_snowfrac,master_task)
      call broadcast_scalar (f_snowfracn,master_task)
      call broadcast_scalar (f_Tsfc   , master_task)
      call broadcast_scalar (f_aice   , master_task)
      call broadcast_scalar (f_aice_init,master_task)
      call broadcast_scalar (f_uvel   , master_task)
      call broadcast_scalar (f_vvel   , master_task)
      call broadcast_scalar (f_icespd , master_task)
      call broadcast_scalar (f_icedir , master_task)
      call broadcast_scalar (f_uvelE  , master_task)
      call broadcast_scalar (f_vvelE  , master_task)
      call broadcast_scalar (f_icespdE, master_task)
      call broadcast_scalar (f_icedirE, master_task)
      call broadcast_scalar (f_uvelN  , master_task)
      call broadcast_scalar (f_vvelN  , master_task)
      call broadcast_scalar (f_icespdN, master_task)
      call broadcast_scalar (f_icedirN, master_task)
      call broadcast_scalar (f_uatm   , master_task)
      call broadcast_scalar (f_vatm   , master_task)
      call broadcast_scalar (f_atmspd , master_task)
      call broadcast_scalar (f_atmdir , master_task)
      call broadcast_scalar (f_sice   , master_task)
      call broadcast_scalar (f_fswup  , master_task)
      call broadcast_scalar (f_fswdn  , master_task)
      call broadcast_scalar (f_flwdn  , master_task)
      call broadcast_scalar (f_snow   , master_task)
      call broadcast_scalar (f_snow_ai, master_task)
      call broadcast_scalar (f_rain   , master_task)
      call broadcast_scalar (f_rain_ai, master_task)
      call broadcast_scalar (f_sst    , master_task)
      call broadcast_scalar (f_sss    , master_task)
      call broadcast_scalar (f_uocn   , master_task)
      call broadcast_scalar (f_vocn   , master_task)
      call broadcast_scalar (f_ocnspd , master_task)
      call broadcast_scalar (f_ocndir , master_task)
      call broadcast_scalar (f_frzmlt , master_task)
      call broadcast_scalar (f_fswfac , master_task)
      call broadcast_scalar (f_fswint_ai,master_task)
      call broadcast_scalar (f_fswabs , master_task)
      call broadcast_scalar (f_fswabs_ai,master_task)
      call broadcast_scalar (f_albsni , master_task)
      call broadcast_scalar (f_alvdr  , master_task)
      call broadcast_scalar (f_alidr  , master_task)
      call broadcast_scalar (f_alvdf  , master_task)
      call broadcast_scalar (f_alidf  , master_task)
      call broadcast_scalar (f_alvdr_ai,master_task)
      call broadcast_scalar (f_alidr_ai,master_task)
      call broadcast_scalar (f_alvdf_ai,master_task)
      call broadcast_scalar (f_alidf_ai,master_task)
      call broadcast_scalar (f_albice , master_task)
      call broadcast_scalar (f_albsno , master_task)
      call broadcast_scalar (f_albpnd , master_task)
      call broadcast_scalar (f_coszen , master_task)
      call broadcast_scalar (f_flat   , master_task)
      call broadcast_scalar (f_flat_ai, master_task)
      call broadcast_scalar (f_fsens  , master_task)
      call broadcast_scalar (f_fsens_ai,master_task)
      call broadcast_scalar (f_flwup  , master_task)
      call broadcast_scalar (f_flwup_ai,master_task)
      call broadcast_scalar (f_evap   , master_task)
      call broadcast_scalar (f_evap_ai, master_task)
      call broadcast_scalar (f_Tair   , master_task)
      call broadcast_scalar (f_Tref   , master_task)
      call broadcast_scalar (f_Qref   , master_task)
      call broadcast_scalar (f_congel , master_task)
      call broadcast_scalar (f_frazil , master_task)
      call broadcast_scalar (f_snoice , master_task)
      call broadcast_scalar (f_dsnow  , master_task)
      call broadcast_scalar (f_meltt  , master_task)
      call broadcast_scalar (f_melts  , master_task)
      call broadcast_scalar (f_meltb  , master_task)
      call broadcast_scalar (f_meltl  , master_task)
      call broadcast_scalar (f_fresh  , master_task)
      call broadcast_scalar (f_fresh_ai,master_task)
      call broadcast_scalar (f_fsalt  , master_task)
      call broadcast_scalar (f_fsalt_ai,master_task)
      call broadcast_scalar (f_fbot   , master_task)
      call broadcast_scalar (f_fhocn  , master_task)
      call broadcast_scalar (f_fhocn_ai,master_task)
      call broadcast_scalar (f_fswthru, master_task)
      call broadcast_scalar (f_fswthru_ai,master_task)
      call broadcast_scalar (f_strairx, master_task)
      call broadcast_scalar (f_strairy, master_task)
      call broadcast_scalar (f_strtltx, master_task)
      call broadcast_scalar (f_strtlty, master_task)
      call broadcast_scalar (f_strcorx, master_task)
      call broadcast_scalar (f_strcory, master_task)
      call broadcast_scalar (f_strocnx, master_task)
      call broadcast_scalar (f_strocny, master_task)
      call broadcast_scalar (f_strintx, master_task)
      call broadcast_scalar (f_strinty, master_task)
      call broadcast_scalar (f_taubx  , master_task)
      call broadcast_scalar (f_tauby  , master_task)
      call broadcast_scalar (f_strairxN,master_task)
      call broadcast_scalar (f_strairyN,master_task)
      call broadcast_scalar (f_strtltxN,master_task)
      call broadcast_scalar (f_strtltyN,master_task)
      call broadcast_scalar (f_strcorxN,master_task)
      call broadcast_scalar (f_strcoryN,master_task)
      call broadcast_scalar (f_strocnxN,master_task)
      call broadcast_scalar (f_strocnyN,master_task)
      call broadcast_scalar (f_strintxN,master_task)
      call broadcast_scalar (f_strintyN,master_task)
      call broadcast_scalar (f_taubxN , master_task)
      call broadcast_scalar (f_taubyN , master_task)
      call broadcast_scalar (f_strairxE,master_task)
      call broadcast_scalar (f_strairyE,master_task)
      call broadcast_scalar (f_strtltxE,master_task)
      call broadcast_scalar (f_strtltyE,master_task)
      call broadcast_scalar (f_strcorxE,master_task)
      call broadcast_scalar (f_strcoryE,master_task)
      call broadcast_scalar (f_strocnxE,master_task)
      call broadcast_scalar (f_strocnyE,master_task)
      call broadcast_scalar (f_strintxE,master_task)
      call broadcast_scalar (f_strintyE,master_task)
      call broadcast_scalar (f_taubxE , master_task)
      call broadcast_scalar (f_taubyE , master_task)
      call broadcast_scalar (f_strength,master_task)
      call broadcast_scalar (f_divu   , master_task)
      call broadcast_scalar (f_shear  , master_task)
      call broadcast_scalar (f_vort   , master_task)
      call broadcast_scalar (f_sig1   , master_task)
      call broadcast_scalar (f_sig2   , master_task)
      call broadcast_scalar (f_sigP   , master_task)
      call broadcast_scalar (f_dvidtt , master_task)
      call broadcast_scalar (f_dvidtd , master_task)
      call broadcast_scalar (f_daidtt , master_task)
      call broadcast_scalar (f_daidtd , master_task)
      call broadcast_scalar (f_dagedtt, master_task)
      call broadcast_scalar (f_dagedtd, master_task)
      call broadcast_scalar (f_mlt_onset,master_task)
      call broadcast_scalar (f_frz_onset,master_task)
      call broadcast_scalar (f_aisnap , master_task)
      call broadcast_scalar (f_hisnap , master_task)
      call broadcast_scalar (f_sitimefrac,master_task)
      call broadcast_scalar (f_sithick, master_task)
      call broadcast_scalar (f_siage  , master_task)
      call broadcast_scalar (f_siconc , master_task)
      call broadcast_scalar (f_sisnconc,master_task)
      call broadcast_scalar (f_sisnmass,master_task)
      call broadcast_scalar (f_sivol  , master_task)
      call broadcast_scalar (f_simass , master_task)
      call broadcast_scalar (f_sisaltmass,master_task)
      call broadcast_scalar (f_sisnthick,master_task)
      call broadcast_scalar (f_sitemptop,master_task)
      call broadcast_scalar (f_sitempsnic,master_task)
      call broadcast_scalar (f_sitempbot,master_task)
      call broadcast_scalar (f_siu    , master_task)
      call broadcast_scalar (f_siv    , master_task)
      call broadcast_scalar (f_sidmasstranx, master_task)
      call broadcast_scalar (f_sidmasstrany, master_task)
      call broadcast_scalar (f_sistrxdtop, master_task)
      call broadcast_scalar (f_sistrydtop, master_task)
      call broadcast_scalar (f_sistrxubot, master_task)
      call broadcast_scalar (f_sistryubot, master_task)
      call broadcast_scalar (f_sicompstren, master_task)
      call broadcast_scalar (f_sispeed, master_task)
!     call broadcast_scalar (f_sidir  , master_task)
      call broadcast_scalar (f_sisali , master_task)
      call broadcast_scalar (f_sihc   , master_task)
      call broadcast_scalar (f_sisnhc , master_task)
      call broadcast_scalar (f_sidconcth, master_task)
      call broadcast_scalar (f_sidconcdyn, master_task)
      call broadcast_scalar (f_sidmassth, master_task)
      call broadcast_scalar (f_sidmassdyn, master_task)
      call broadcast_scalar (f_sidmassgrowthwat, master_task)
      call broadcast_scalar (f_sidmassgrowthbot, master_task)
      call broadcast_scalar (f_sidmassgrowthsi, master_task)
      call broadcast_scalar (f_sidmassevapsubl, master_task)
      call broadcast_scalar (f_sisndmasssubl, master_task)
      call broadcast_scalar (f_sidmassmelttop, master_task)
      call broadcast_scalar (f_sidmassmeltbot, master_task)
      call broadcast_scalar (f_sidmassmeltlat, master_task)
      call broadcast_scalar (f_sisndmasssnf, master_task)
      call broadcast_scalar (f_sisndmassmelt, master_task)
      call broadcast_scalar (f_sisndmassdyn, master_task)
      call broadcast_scalar (f_sisndmasssi, master_task)
      call broadcast_scalar (f_siflswdtop, master_task)
      call broadcast_scalar (f_siflswutop, master_task)
      call broadcast_scalar (f_siflswdbot, master_task)
      call broadcast_scalar (f_sifllwdtop, master_task)
      call broadcast_scalar (f_sifllwutop, master_task)
      call broadcast_scalar (f_siflsenstop, master_task)
      call broadcast_scalar (f_siflsensbot, master_task)
      call broadcast_scalar (f_sifllattop, master_task)
      call broadcast_scalar (f_siflcondtop, master_task)
      call broadcast_scalar (f_siflcondbot, master_task)
      call broadcast_scalar (f_sipr   , master_task)
      call broadcast_scalar (f_sifb   , master_task)
      call broadcast_scalar (f_siflsaltbot, master_task)
      call broadcast_scalar (f_siflfwbot, master_task)
      call broadcast_scalar (f_siflfwdrain, master_task)
      call broadcast_scalar (f_siforcetiltx, master_task)
      call broadcast_scalar (f_siforcetilty, master_task)
      call broadcast_scalar (f_siforcecoriolx, master_task)
      call broadcast_scalar (f_siforcecorioly, master_task)
      call broadcast_scalar (f_siforceintstrx, master_task)
      call broadcast_scalar (f_siforceintstry, master_task)
      call broadcast_scalar (f_siitdconc, master_task)
      call broadcast_scalar (f_siitdsnconc, master_task)
      call broadcast_scalar (f_siitdthick, master_task)
      call broadcast_scalar (f_siitdsnthick, master_task)
      call broadcast_scalar (f_sidragtop, master_task)
      call broadcast_scalar (f_sidragbot, master_task)
      call broadcast_scalar (f_sistressave, master_task)
      call broadcast_scalar (f_sistressmax, master_task)
      call broadcast_scalar (f_sidivvel, master_task)
      call broadcast_scalar (f_sishearvel, master_task)

      call broadcast_scalar (f_aicen  , master_task)
      call broadcast_scalar (f_vicen  , master_task)
      call broadcast_scalar (f_vsnon  , master_task)
      call broadcast_scalar (f_trsig  , master_task)
      call broadcast_scalar (f_icepresent, master_task)
      call broadcast_scalar (f_fsurf_ai, master_task)
      call broadcast_scalar (f_fcondtop_ai, master_task)
      call broadcast_scalar (f_fmeltt_ai, master_task)
      call broadcast_scalar (f_fsurfn_ai, master_task)
      call broadcast_scalar (f_fcondtopn_ai, master_task)
      call broadcast_scalar (f_fmelttn_ai, master_task)
      call broadcast_scalar (f_flatn_ai, master_task)
      call broadcast_scalar (f_fsensn_ai, master_task)

!      call broadcast_scalar (f_field3dz, master_task)
      call broadcast_scalar (f_keffn_top, master_task)
      call broadcast_scalar (f_Tinz   , master_task)
      call broadcast_scalar (f_Sinz   , master_task)
      call broadcast_scalar (f_Tsnz   , master_task)

      call broadcast_scalar (f_iage   , master_task)
      call broadcast_scalar (f_FY     , master_task)

      call broadcast_scalar (f_a11    , master_task)
      call broadcast_scalar (f_a12    , master_task)
      call broadcast_scalar (f_e11    , master_task)
      call broadcast_scalar (f_e12    , master_task)
      call broadcast_scalar (f_e22    , master_task)
      call broadcast_scalar (f_s11    , master_task)
      call broadcast_scalar (f_s12    , master_task)
      call broadcast_scalar (f_s22    , master_task)
      call broadcast_scalar (f_yieldstress11, master_task)
      call broadcast_scalar (f_yieldstress12, master_task)
      call broadcast_scalar (f_yieldstress22, master_task)

      if (f_CMIP(1:1) /= 'x') then
         if (my_task == master_task) write(nu_diag,*) subname, &
            'WARNING: f_CMIP has been deprecated. Please use the set_nml.cmip namelist option'
      endif

      ! 2D variables
      do ns1 = 1, nstreams
      if (histfreq_unit(ns1) /= 'x') then

!!!!! begin example
!         call define_hist_field(n_example,"example","m",tstr2D, tcstr, &
!            "example: mean ice thickness",                           &
!            "ice volume per unit grid cell area", c1, c0,            &
!            ns1, f_example)
!!!!! end example

         call define_hist_field(n_hi,"hi","m",tstr2D, tcstr,                 &
            "grid cell mean ice thickness",                                  &
            "ice volume per unit grid cell area", c1, c0,                    &
            ns1, f_hi)

         call define_hist_field(n_hs,"hs","m",tstr2D, tcstr,                 &
             "grid cell mean snow thickness",                                &
             "snow volume per unit grid cell area", c1, c0,                  &
             ns1, f_hs)

         call define_hist_field(n_snowfrac,"snowfrac","1",tstr2D, tcstr,     &
             "snow fraction of sea ice",                                     &
             "none", c1, c0,                                                 &
             ns1, f_snowfrac)

         call define_hist_field(n_Tsfc,"Tsfc","C",tstr2D, tcstr,             &
             "snow/ice surface temperature",                                 &
             "averaged with Tf if no ice is present", c1, c0,                &
             ns1, f_Tsfc)

         call define_hist_field(n_aice,"aice","1",tstr2D, tcstr,             &
             "ice area  (aggregate)",                                        &
             "none", c1, c0,                                                 &
             ns1, f_aice)

         call define_hist_field(n_aice_init,"aice_init","1",tstr2D, tcstr,   &
             "ice area  (aggregate) initial",                                &
             "none", c1, c0,                                                 &
             ns1, f_aice_init)

         call define_hist_field(n_uvelE,"uvelE","m/s",estr2D, ecstr,         &
             "ice velocity (x)",                                             &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_uvelE)

          call define_hist_field(n_vvelE,"vvelE","m/s",estr2D, ecstr,        &
             "ice velocity (y)",                                             &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_vvelE)

         call define_hist_field(n_icespdE,"icespdE","m/s",estr2D, ecstr,     &
             "sea ice speed",                                                &
             "vector magnitude on E grid", c1, c0,                           &
             ns1, f_icespdE)

         call define_hist_field(n_icedirE,"icedirE","deg",estr2D, ecstr,     &
             "sea ice direction",                                            &
             "vector direction - coming from on E grid", c1, c0,             &
             ns1, f_icedirE)

         call define_hist_field(n_uvelN,"uvelN","m/s",nstr2D, ncstr,         &
             "ice velocity (x)",                                             &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_uvelN)

         call define_hist_field(n_vvelN,"vvelN","m/s",nstr2D, ncstr,         &
             "ice velocity (y)",                                             &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_vvelN)

         call define_hist_field(n_icespdN,"icespdN","m/s",nstr2D, ncstr,     &
             "sea ice speed",                                                &
             "vector magnitude on N grid", c1, c0,                           &
             ns1, f_icespdN)

         call define_hist_field(n_icedirN,"icedirN","deg",nstr2D, ncstr,     &
             "sea ice direction",                                            &
             "vector direction - coming from on N grid", c1, c0,             &
             ns1, f_icedirN)

         call define_hist_field(n_uvel,"uvel","m/s",ustr2D, ucstr,           &
             "ice velocity (x)",                                             &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_uvel)

         call define_hist_field(n_vvel,"vvel","m/s",ustr2D, ucstr,           &
             "ice velocity (y)",                                             &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_vvel)

         call define_hist_field(n_icespd,"icespd","m/s",ustr2D, ucstr,       &
             "sea ice speed",                                                &
             "vector magnitude", c1, c0,                                     &
             ns1, f_icespd)

         call define_hist_field(n_icedir,"icedir","deg",ustr2D, ucstr,       &
             "sea ice direction",                                            &
             "vector direction - coming from", c1, c0,                       &
             ns1, f_icedir)

         call define_hist_field(n_uatm,"uatm","m/s",str2D_gau, cstr_gau,     &
             "atm velocity (x)",                                             &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_uatm)

         call define_hist_field(n_vatm,"vatm","m/s",str2D_gav, cstr_gav,     &
             "atm velocity (y)",                                             &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_vatm)

         call define_hist_field(n_atmspd,"atmspd","m/s",str2D_gau, cstr_gau, &
             "atmosphere wind speed",                                        &
             "vector magnitude", c1, c0,                                     &
             ns1, f_atmspd)

         call define_hist_field(n_atmdir,"atmdir","deg",str2D_gau, cstr_gau, &
             "atmosphere wind direction",                                    &
             "vector direction - coming from", c1, c0,                       &
             ns1, f_atmdir)

         call define_hist_field(n_sice,"sice","ppt",tstr2D, tcstr,           &
             "bulk ice salinity",                                            &
             "none", c1, c0,                                                 &
             ns1, f_sice)

         call define_hist_field(n_fswup,"fswup","W/m^2",tstr2D, tcstr,       &
             "upward solar flux",                                            &
             "positive upward", c1, c0,                                      &
             ns1, f_fswup)

         call define_hist_field(n_fswdn,"fswdn","W/m^2",tstr2D, tcstr,       &
             "down solar flux",                                              &
             "positive downward", c1, c0,                                    &
             ns1, f_fswdn)

         call define_hist_field(n_flwdn,"flwdn","W/m^2",tstr2D, tcstr,       &
             "down longwave flux",                                           &
             "positive downward", c1, c0,                                    &
             ns1, f_flwdn)

         call define_hist_field(n_snow,"snow","cm/day",tstr2D, tcstr,        &
             "snowfall rate (cpl)",                                          &
             "none", mps_to_cmpdy/rhofresh, c0,                              &
             ns1, f_snow)

         call define_hist_field(n_snow_ai,"snow_ai","cm/day",tstr2D, tcstr,  &
             "snowfall rate",                                                &
             "weighted by ice area", mps_to_cmpdy/rhofresh, c0,              &
             ns1, f_snow_ai)

         call define_hist_field(n_rain,"rain","cm/day",tstr2D, tcstr,        &
             "rainfall rate (cpl)",                                          &
             "none", mps_to_cmpdy/rhofresh, c0,                              &
             ns1, f_rain)

         call define_hist_field(n_rain_ai,"rain_ai","cm/day",tstr2D, tcstr,  &
             "rainfall rate",                                                &
             "weighted by ice area", mps_to_cmpdy/rhofresh, c0,              &
             ns1, f_rain_ai)

         call define_hist_field(n_sst,"sst","C",tstr2D, tcstr,               &
             "sea surface temperature",                                      &
             "none", c1, c0,                                                 &
             ns1, f_sst)

         call define_hist_field(n_sss,"sss","ppt",tstr2D, tcstr,             &
             "sea surface salinity",                                         &
             "none", c1, c0,                                                 &
             ns1, f_sss)

         call define_hist_field(n_uocn,"uocn","m/s",str2D_gou, cstr_gou,     &
             "ocean current (x)",                                            &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_uocn)

         call define_hist_field(n_vocn,"vocn","m/s",str2D_gov, cstr_gov,     &
             "ocean current (y)",                                            &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_vocn)

         call define_hist_field(n_ocnspd,"ocnspd","m/s",str2D_gou, cstr_gou, &
             "ocean current speed",                                          &
             "vector magnitude", c1, c0,                                     &
             ns1, f_ocnspd)

         call define_hist_field(n_ocndir,"ocndir","deg",str2D_gou, cstr_gou, &
             "ocean current direction",                                      &
             "vector direction - going to", c1, c0,                          &
             ns1, f_ocndir)

         call define_hist_field(n_frzmlt,"frzmlt","W/m^2",tstr2D, tcstr,     &
             "freeze/melt potential",                                        &
             "if >0, new ice forms; if <0, ice melts", c1, c0,               &
             ns1, f_frzmlt)

         call define_hist_field(n_fswfac,"scale_factor","1",tstr2D, tcstr,   &
             "shortwave scaling factor",                                     &
             "ratio of netsw new:old", c1, c0,                               &
             ns1, f_fswfac)

         call define_hist_field(n_fswint_ai,"fswint_ai","W/m^2",tstr2D, tcstr, &
             "shortwave absorbed in ice interior",                             &
             "does not include surface", c1, c0,                               &
             ns1, f_fswint_ai)

         call define_hist_field(n_fswabs,"fswabs","W/m^2",tstr2D, tcstr,     &
             "snow/ice/ocn absorbed solar flux (cpl)",                       &
             "positive downward", c1, c0,                                    &
             ns1, f_fswabs)

         call define_hist_field(n_fswabs_ai,"fswabs_ai","W/m^2",tstr2D, tcstr, &
             "snow/ice/ocn absorbed solar flux",                               &
             "weighted by ice area", c1, c0,                                   &
             ns1, f_fswabs_ai)

         call define_hist_field(n_albsni,"albsni","%",tstr2D, tcstr,         &
             "snow/ice broad band albedo",                                   &
             "averaged for coszen>0, weighted by aice", c100, c0,            &
             ns1, f_albsni)

         call define_hist_field(n_alvdr,"alvdr","%",tstr2D, tcstr,           &
             "visible direct albedo",                                        &
             "scaled (divided) by aice", c100, c0,                           &
             ns1, f_alvdr)

         call define_hist_field(n_alidr,"alidr","%",tstr2D, tcstr,           &
             "near IR direct albedo",                                        &
             "scaled (divided) by aice", c100, c0,                           &
             ns1, f_alidr)

         call define_hist_field(n_alvdf,"alvdf","%",tstr2D, tcstr,           &
             "visible diffuse albedo",                                       &
             "scaled (divided) by aice", c100, c0,                           &
             ns1, f_alvdf)

         call define_hist_field(n_alidf,"alidf","%",tstr2D, tcstr,           &
             "near IR diffuse albedo",                                       &
             "scaled (divided) by aice", c100, c0,                           &
             ns1, f_alidf)

         call define_hist_field(n_alvdr_ai,"alvdr_ai","%",tstr2D, tcstr,     &
             "visible direct albedo",                                        &
             " ", c100, c0,                                                  &
             ns1, f_alvdr_ai)

         call define_hist_field(n_alidr_ai,"alidr_ai","%",tstr2D, tcstr,     &
             "near IR direct albedo",                                        &
             " ", c100, c0,                                                  &
             ns1, f_alidr_ai)

         call define_hist_field(n_alvdf_ai,"alvdf_ai","%",tstr2D, tcstr,     &
             "visible diffuse albedo",                                       &
             " ", c100, c0,                                                  &
             ns1, f_alvdf_ai)

         call define_hist_field(n_alidf_ai,"alidf_ai","%",tstr2D, tcstr,     &
             "near IR diffuse albedo",                                       &
             " ", c100, c0,                                                  &
             ns1, f_alidf_ai)

         call define_hist_field(n_albice,"albice","%",tstr2D, tcstr,         &
             "bare ice albedo",                                              &
             "averaged for coszen>0, weighted by aice", c100, c0,            &
             ns1, f_albice)

         call define_hist_field(n_albsno,"albsno","%",tstr2D, tcstr,         &
             "snow albedo",                                                  &
             "averaged for coszen>0, weighted by aice", c100, c0,            &
             ns1, f_albsno)

         call define_hist_field(n_albpnd,"albpnd","%",tstr2D, tcstr,         &
             "melt pond albedo",                                             &
             "averaged for coszen>0, weighted by aice", c100, c0,            &
             ns1, f_albpnd)

         call define_hist_field(n_coszen,"coszen","radian",tstr2D, tcstr,    &
             "cosine of the zenith angle",                                   &
             "negative below horizon", c1, c0,                               &
             ns1, f_coszen)

         call define_hist_field(n_flat,"flat","W/m^2",tstr2D, tcstr,         &
             "latent heat flux (cpl)",                                       &
             "positive downward", c1, c0,                                    &
             ns1, f_flat)

         call define_hist_field(n_flat_ai,"flat_ai","W/m^2",tstr2D, tcstr,   &
             "latent heat flux",                                             &
             "weighted by ice area", c1, c0,                                 &
             ns1, f_flat_ai)

         call define_hist_field(n_fsens,"fsens","W/m^2",tstr2D, tcstr,       &
             "sensible heat flux (cpl)",                                     &
             "positive downward", c1, c0,                                    &
             ns1, f_fsens)

         call define_hist_field(n_fsens_ai,"fsens_ai","W/m^2",tstr2D, tcstr, &
             "sensible heat flux",                                           &
             "weighted by ice area", c1, c0,                                 &
             ns1, f_fsens_ai)

         call define_hist_field(n_flwup,"flwup","W/m^2",tstr2D, tcstr,       &
             "upward longwave flux (cpl)",                                   &
             "positive downward", c1, c0,                                    &
             ns1, f_flwup)

         call define_hist_field(n_flwup_ai,"flwup_ai","W/m^2",tstr2D, tcstr, &
             "upward longwave flux",                                         &
             "weighted by ice area", c1, c0,                                 &
             ns1, f_flwup_ai)

         call define_hist_field(n_evap,"evap","cm/day",tstr2D, tcstr,        &
             "evaporative water flux (cpl)",                                 &
             "none", mps_to_cmpdy/rhofresh, c0,                              &
             ns1, f_evap)

         call define_hist_field(n_evap_ai,"evap_ai","cm/day",tstr2D, tcstr,  &
             "evaporative water flux",                                       &
             "weighted by ice area", mps_to_cmpdy/rhofresh, c0,              &
             ns1, f_evap_ai)

         call define_hist_field(n_Tair,"Tair","C",tstr2D, tcstr,             &
             "air temperature",                                              &
             "none", c1, -Tffresh,                                           &
             ns1, f_Tair)

         call define_hist_field(n_Tref,"Tref","C",tstr2D, tcstr,             &
             "2m reference temperature",                                     &
             "none", c1, -Tffresh,                                           &
             ns1, f_Tref)

         call define_hist_field(n_Qref,"Qref","g/kg",tstr2D, tcstr,          &
             "2m reference specific humidity",                               &
             "none", kg_to_g, c0,                                            &
             ns1, f_Qref)

         call define_hist_field(n_congel,"congel","cm/day",tstr2D, tcstr,    &
             "congelation ice growth",                                       &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_congel)

         call define_hist_field(n_frazil,"frazil","cm/day",tstr2D, tcstr,    &
             "frazil ice growth",                                            &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_frazil)

         call define_hist_field(n_snoice,"snoice","cm/day",tstr2D, tcstr,    &
             "snow-ice formation",                                           &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_snoice)

         call define_hist_field(n_dsnow,"dsnow","cm/day",tstr2D, tcstr,      &
             "snow formation",                                               &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_dsnow)

         call define_hist_field(n_meltt,"meltt","cm/day",tstr2D, tcstr,      &
             "top ice melt",                                                 &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_meltt)

         call define_hist_field(n_melts,"melts","cm/day",tstr2D, tcstr,      &
             "top snow melt",                                                &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_melts)

         call define_hist_field(n_meltb,"meltb","cm/day",tstr2D, tcstr,      &
             "basal ice melt",                                               &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_meltb)

         call define_hist_field(n_meltl,"meltl","cm/day",tstr2D, tcstr,      &
             "lateral ice melt",                                             &
             "none", mps_to_cmpdy/dt, c0,                                    &
             ns1, f_meltl)

         call define_hist_field(n_fresh,"fresh","cm/day",tstr2D, tcstr,      &
             "freshwtr flx ice to ocn (cpl)",                                &
             "if positive, ocean gains fresh water",                         &
             mps_to_cmpdy/rhofresh, c0,                                      &
             ns1, f_fresh)

         call define_hist_field(n_fresh_ai,"fresh_ai","cm/day",tstr2D, tcstr, &
             "freshwtr flx ice to ocn",                                       &
             "weighted by ice area", mps_to_cmpdy/rhofresh, c0,               &
             ns1, f_fresh_ai)

         call define_hist_field(n_fsalt,"fsalt","kg/m^2/s",tstr2D, tcstr,    &
             "salt flux ice to ocn (cpl)",                                   &
             "if positive, ocean gains salt", c1, c0,                        &
             ns1, f_fsalt)

         call define_hist_field(n_fsalt_ai,"fsalt_ai","kg/m^2/s",tstr2D, tcstr, &
             "salt flux ice to ocean",                                          &
             "weighted by ice area", c1, c0,                                    &
             ns1, f_fsalt_ai)

         call define_hist_field(n_fbot,"fbot","W/m^2",tstr2D, tcstr,         &
             "heat flux ice to ocean (fbot)",                                &
             "if positive, ocean gains heat", c1, c0,                        &
             ns1, f_fbot)

         call define_hist_field(n_fhocn,"fhocn","W/m^2",tstr2D, tcstr,       &
             "heat flux ice to ocn (cpl)",                                   &
             "if positive, ocean gains heat", c1, c0,                        &
             ns1, f_fhocn)

         call define_hist_field(n_fhocn_ai,"fhocn_ai","W/m^2",tstr2D, tcstr, &
             "heat flux ice to ocean (fhocn_ai)",                            &
             "weighted by ice area", c1, c0,                                 &
             ns1, f_fhocn_ai)

         call define_hist_field(n_fswthru,"fswthru","W/m^2",tstr2D, tcstr,   &
             "SW thru ice to ocean (cpl)",                                   &
             "if positive, ocean gains heat", c1, c0,                        &
             ns1, f_fswthru)

         call define_hist_field(n_fswthru_ai,"fswthru_ai","W/m^2",tstr2D, tcstr,&
             "SW flux thru ice to ocean",                                       &
             "weighted by ice area", c1, c0,                                    &
             ns1, f_fswthru_ai)

         call define_hist_field(n_strairx,"strairx","N/m^2",ustr2D, ucstr,   &
             "atm/ice stress (x)",                                           &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_strairx)

         call define_hist_field(n_strairy,"strairy","N/m^2",ustr2D, ucstr,   &
             "atm/ice stress (y)",                                           &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_strairy)

         call define_hist_field(n_strtltx,"strtltx","N/m^2",ustr2D, ucstr,   &
             "sea sfc tilt stress (x)",                                      &
             "none", c1, c0,                                                 &
             ns1, f_strtltx)

         call define_hist_field(n_strtlty,"strtlty","N/m^2",ustr2D, ucstr,   &
             "sea sfc tilt stress (y)",                                      &
             "none", c1, c0,                                                 &
             ns1, f_strtlty)

         call define_hist_field(n_strcorx,"strcorx","N/m^2",ustr2D, ucstr,   &
             "coriolis stress (x)",                                          &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_strcorx)

         call define_hist_field(n_strcory,"strcory","N/m^2",ustr2D, ucstr,   &
             "coriolis stress (y)",                                          &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_strcory)

         call define_hist_field(n_strocnx,"strocnx","N/m^2",ustr2D, ucstr,   &
             "ocean/ice stress (x)",                                         &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_strocnx)

         call define_hist_field(n_strocny,"strocny","N/m^2",ustr2D, ucstr,   &
             "ocean/ice stress (y)",                                         &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_strocny)

         call define_hist_field(n_strintx,"strintx","N/m^2",ustr2D, ucstr,   &
             "internal ice stress (x)",                                      &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_strintx)

         call define_hist_field(n_strinty,"strinty","N/m^2",ustr2D, ucstr,   &
             "internal ice stress (y)",                                      &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_strinty)

         call define_hist_field(n_taubx,"taubx","N/m^2",ustr2D, ucstr,       &
             "seabed (basal) stress (x)",                                    &
             "positive is x direction on U grid", c1, c0,                    &
             ns1, f_taubx)

         call define_hist_field(n_tauby,"tauby","N/m^2",ustr2D, ucstr,       &
             "seabed (basal) stress (y)",                                    &
             "positive is y direction on U grid", c1, c0,                    &
             ns1, f_tauby)

         call define_hist_field(n_strairxN,"strairxN","N/m^2",nstr2D, ncstr, &
             "atm/ice stress (x)",                                           &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_strairxN)

         call define_hist_field(n_strairyN,"strairyN","N/m^2",nstr2D, ncstr, &
             "atm/ice stress (y)",                                           &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_strairyN)

         call define_hist_field(n_strairxE,"strairxE","N/m^2",estr2D, ecstr, &
             "atm/ice stress (x)",                                           &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_strairxE)

         call define_hist_field(n_strairyE,"strairyE","N/m^2",estr2D, ecstr, &
             "atm/ice stress (y)",                                           &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_strairyE)

         call define_hist_field(n_strtltxN,"strtltxN","N/m^2",nstr2D, ncstr, &
             "sea sfc tilt stress (x)",                                      &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_strtltxN)

         call define_hist_field(n_strtltyN,"strtltyN","N/m^2",nstr2D, ncstr, &
             "sea sfc tilt stress (y)",                                      &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_strtltyN)

         call define_hist_field(n_strtltxE,"strtltxE","N/m^2",estr2D, ecstr, &
             "sea sfc tilt stress (x)",                                      &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_strtltxE)

         call define_hist_field(n_strtltyE,"strtltyE","N/m^2",estr2D, ecstr, &
             "sea sfc tilt stress (y)",                                      &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_strtltyE)

         call define_hist_field(n_strcorxN,"strcorxN","N/m^2",nstr2D, ncstr, &
             "coriolis stress (x)",                                          &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_strcorxN)

         call define_hist_field(n_strcoryN,"strcoryN","N/m^2",nstr2D, ncstr, &
             "coriolis stress (y)",                                          &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_strcoryN)

         call define_hist_field(n_strcorxE,"strcorxE","N/m^2",estr2D, ecstr, &
             "coriolis stress (x)",                                          &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_strcorxE)

         call define_hist_field(n_strcoryE,"strcoryE","N/m^2",estr2D, ecstr, &
             "coriolis stress (y)",                                          &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_strcoryE)

         call define_hist_field(n_strocnxN,"strocnxN","N/m^2",nstr2D, ncstr, &
             "ocean/ice stress (x)",                                         &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_strocnxN)

         call define_hist_field(n_strocnyN,"strocnyN","N/m^2",nstr2D, ncstr, &
             "ocean/ice stress (y)",                                         &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_strocnyN)

         call define_hist_field(n_strocnxE,"strocnxE","N/m^2",estr2D, ecstr, &
             "ocean/ice stress (x)",                                         &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_strocnxE)

         call define_hist_field(n_strocnyE,"strocnyE","N/m^2",estr2D, ecstr, &
             "ocean/ice stress (y)",                                         &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_strocnyE)

         call define_hist_field(n_strintxN,"strintxN","N/m^2",nstr2D, ncstr, &
             "internal ice stress (x)",                                      &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_strintxN)

         call define_hist_field(n_strintyN,"strintyN","N/m^2",nstr2D, ncstr, &
             "internal ice stress (y)",                                      &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_strintyN)

         call define_hist_field(n_strintxE,"strintxE","N/m^2",estr2D, ecstr, &
             "internal ice stress (x)",                                      &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_strintxE)

         call define_hist_field(n_strintyE,"strintyE","N/m^2",estr2D, ecstr, &
             "internal ice stress (y)",                                      &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_strintyE)

         call define_hist_field(n_taubxN,"taubxN","N/m^2",nstr2D, ncstr,     &
             "seabed (basal) stress (x)",                                    &
             "positive is x direction on N grid", c1, c0,                    &
             ns1, f_taubxN)

         call define_hist_field(n_taubyN,"taubyN","N/m^2",nstr2D, ncstr,     &
             "seabed (basal) stress (y)",                                    &
             "positive is y direction on N grid", c1, c0,                    &
             ns1, f_taubyN)

         call define_hist_field(n_taubxE,"taubxE","N/m^2",estr2D, ecstr,     &
             "seabed (basal) stress (x)",                                    &
             "positive is x direction on E grid", c1, c0,                    &
             ns1, f_taubxE)

         call define_hist_field(n_taubyE,"taubyE","N/m^2",estr2D, ecstr,     &
             "seabed (basal) stress (y)",                                    &
             "positive is y direction on E grid", c1, c0,                    &
             ns1, f_taubyE)

         call define_hist_field(n_strength,"strength","N/m",tstr2D, tcstr,   &
             "compressive ice strength",                                     &
             "none", c1, c0,                                                 &
             ns1, f_strength)

         call define_hist_field(n_divu,"divu","%/day",tstr2D, tcstr,         &
             "strain rate (divergence)",                                     &
             "divu is instantaneous, on T grid", secday*c100, c0,            &
             ns1, f_divu)

         call define_hist_field(n_shear,"shear","%/day",tstr2D, tcstr,       &
             "strain rate (shear)",                                          &
             "shear is instantaneous, on T grid", secday*c100, c0,           &
             ns1, f_shear)

         call define_hist_field(n_vort,"vort","%/day",tstr2D, tcstr,         &
             "strain rate (vorticity)",                                      &
             "vort is instantaneous, on T grid", secday*c100, c0,            &
             ns1, f_vort)

         select case (grid_ice)
         case('B')
            description = ", on U grid  (NE corner values)"
            gridstr2d = trim(ustr2D)
            gridstr   = trim(ucstr)
         case ('CD','C')
            description = ", on T grid"
            gridstr2d = trim(tstr2D)
            gridstr   = trim(tcstr)
         end select

         call define_hist_field(n_sig1,"sig1","1",gridstr2d, gridstr,        &
             "norm. principal stress 1",                                     &
             "sig1 is instantaneous" // trim(description), c1, c0,           &
             ns1, f_sig1)

         call define_hist_field(n_sig2,"sig2","1",gridstr2d, gridstr,        &
             "norm. principal stress 2",                                     &
             "sig2 is instantaneous" // trim(description), c1, c0,           &
             ns1, f_sig2)

         call define_hist_field(n_sigP,"sigP","N/m",gridstr2d, gridstr,      &
             "ice pressure",                                                 &
             "sigP is instantaneous" // trim(description), c1, c0,           &
             ns1, f_sigP)

         call define_hist_field(n_dvidtt,"dvidtt","cm/day",tstr2D, tcstr,    &
             "volume tendency thermo",                                       &
             "none", mps_to_cmpdy, c0,                                       &
             ns1, f_dvidtt)

         call define_hist_field(n_dvidtd,"dvidtd","cm/day",tstr2D, tcstr,    &
             "volume tendency dynamics",                                     &
             "none", mps_to_cmpdy, c0,                                       &
             ns1, f_dvidtd)

         call define_hist_field(n_daidtt,"daidtt","%/day",tstr2D, tcstr,     &
             "area tendency thermo",                                         &
             "none", secday*c100, c0,                                        &
             ns1, f_daidtt)

         call define_hist_field(n_daidtd,"daidtd","%/day",tstr2D, tcstr,     &
             "area tendency dynamics",                                       &
             "none", secday*c100, c0,                                        &
             ns1, f_daidtd)

         call define_hist_field(n_dagedtt,"dagedtt","day/day",tstr2D, tcstr, &
             "age tendency thermo",                                          &
             "excludes time step increment", c1, c0,                         &
             ns1, f_dagedtt)

         call define_hist_field(n_dagedtd,"dagedtd","day/day",tstr2D, tcstr, &
             "age tendency dynamics",                                        &
             "excludes time step increment", c1, c0,                         &
             ns1, f_dagedtd)

         call define_hist_field(n_mlt_onset,"mlt_onset","day of year",       &
             tstr2D, tcstr,"melt onset date",                                &
             "midyear restart gives erroneous dates", c1, c0,                &
             ns1, f_mlt_onset)

         call define_hist_field(n_frz_onset,"frz_onset","day of year",       &
             tstr2D, tcstr,"freeze onset date",                              &
             "midyear restart gives erroneous dates", c1, c0,                &
             ns1, f_frz_onset)

         call define_hist_field(n_hisnap,"hisnap","m",tstr2D, tcstr,         &
             "ice volume snapshot",                                          &
             "none", c1, c0,                                                 &
             ns1, f_hisnap)

         call define_hist_field(n_aisnap,"aisnap","1",tstr2D, tcstr,         &
             "ice area snapshot",                                            &
             "none", c1, c0,                                                 &
             ns1, f_aisnap)

         call define_hist_field(n_trsig,"trsig","N/m",tstr2D, tcstr,         &
             "internal stress tensor trace",                                 &
             "ice strength approximation", c1, c0,                           &
             ns1, f_trsig)

         call define_hist_field(n_icepresent,"ice_present","1",tstr2D, tcstr,&
             "fraction of time-avg interval that ice is present",            &
             "ice extent flag", c1, c0,                                      &
             ns1, f_icepresent)

         call define_hist_field(n_fsurf_ai,"fsurf_ai","W/m^2",tstr2D, tcstr,      &
             "net surface heat flux",                                             &
             "positive downward, excludes conductive flux, weighted by ice area", &
             c1, c0, &
             ns1, f_fsurf_ai)

         call define_hist_field(n_fcondtop_ai,"fcondtop_ai","W/m^2",         &
             tstr2D, tcstr,"top surface conductive heat flux",               &
             "positive downward, weighted by ice area", c1, c0,              &
             ns1, f_fcondtop_ai)

         call define_hist_field(n_fmeltt_ai,"fmeltt_ai","W/m^2",tstr2D, tcstr, &
             "net surface heat flux causing melt",                             &
             "always >= 0, weighted by ice area", c1, c0,                      &
             ns1, f_fmeltt_ai)

         call define_hist_field(n_a11,"a11"," ",tstr2D, tcstr,               &
            "a11: component a11 of the structure tensor",                    &
            "none", c1, c0,                                                  &
            ns1, f_a11)

         call define_hist_field(n_a12,"a12"," ",tstr2D, tcstr,               &
            "a12: component a12 of the structure tensor",                    &
            "none", c1, c0,                                                  &
            ns1, f_a12)

         call define_hist_field(n_e11,"e11","1/s",tstr2D, tcstr,             &
            "e11: component e11 of the strain rate tensor",                  &
            "none", c1, c0,                                                  &
            ns1, f_e11)

         call define_hist_field(n_e12,"e12","1/s",tstr2D, tcstr,             &
            "e12: component e12 of the strain rate tensor",                  &
            "none", c1, c0,                                                  &
            ns1, f_e12)

         call define_hist_field(n_e22,"e22","1/s",tstr2D, tcstr,             &
            "e22: component e22 of the strain rate tensor",                  &
            "none", c1, c0,                                                  &
            ns1, f_e22)

         call define_hist_field(n_s11,"s11","kg/s^2",tstr2D, tcstr,          &
            "s11: component s11 of the stress tensor",                       &
            "none", c1, c0,                                                  &
            ns1, f_s11)

         call define_hist_field(n_s12,"s12","kg/s^2",tstr2D, tcstr,          &
            "s12: component s12 of the stress tensor",                       &
            "none", c1, c0,                                                  &
            ns1, f_s12)

         call define_hist_field(n_s22,"s22","kg/s^2",tstr2D, tcstr,          &
            "s22: component s12 of the stress tensor",                       &
            "none", c1, c0,                                                  &
            ns1, f_s22)

         call define_hist_field(n_yieldstress11,"yieldstress11","kg/s^2",tstr2D, tcstr, &
            "yieldstress11: component 11 of the yieldstress tensor",                    &
            "none", c1, c0,                                                             &
            ns1, f_yieldstress11)

         call define_hist_field(n_yieldstress12,"yieldstress12","kg/s^2",tstr2D, tcstr, &
            "yieldstress12: component 12 of the yieldstress tensor",                    &
            "none", c1, c0,                                                             &
            ns1, f_yieldstress12)

         call define_hist_field(n_yieldstress22,"yieldstress22","kg/s^2",tstr2D, tcstr, &
            "yieldstress22: component 12 of the yieldstress tensor",                    &
            "none", c1, c0,                                                             &
            ns1, f_yieldstress22)

      ! Tracers

      ! Ice Age
         call define_hist_field(n_iage,"iage","years",tstr2D, tcstr,         &
             "sea ice age",                                                  &
             "none", c1/(secday*days_per_year), c0,                          &
             ns1, f_iage)

      ! First Year Ice Area
         call define_hist_field(n_FY,"FYarea"," ",tstr2D, tcstr,             &
             "first-year ice area",                                          &
             "weighted by ice area", c1, c0,                                 &
              ns1, f_FY)

      ! CMIP 2D variables (for "intensive" variables per Notz et al 2016 definition,
      ! that is a weighted time average when ice is present)
      ! Use avg_ice_present = 'init', 'final', 'pond', or 'ridge' to divide by
      ! sum(aice), sum(apond), or sum(ardg) over time
      ! aice is at the start of the timestep ('init') or the end of the timestep ('final')
      ! avg_ice_present = 'none' produces a time average including zeroes when ice is not present

         call define_hist_field(n_siage,"siage","s",tstr2D, tcstr,           &
             "age of sea ice",                                               &
             "age of sea ice since its formation in open water", c1, c0,     &
             ns1, f_siage, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sicompstren,"sicompstren","N m-1",tstr2D, tcstr,                  &
             "compressive sea-ice strength",                                                        &
             "computed strength of the ice pack", c1, c0,                                           &
             ns1, f_sicompstren, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sidragbot,"sidragbot","1",tstr2D, tcstr,                          &
             "ocean drag coefficient",                                                              &
             "drag coefficient that is used to calculate the oceanic momentum drag on sea ice",     &
             c1, c0,                                                                                &
             ns1, f_sidragbot, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sidragtop,"sidragtop","1",tstr2D, tcstr,                          &
             "atmospheric drag coefficient",                                                        &
             "drag coefficient that is used to calculate the atmospheric momentum drag on sea ice", &
             c1, c0,                                                                                &
             ns1, f_sidragtop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sifb,"sifb","m",tstr2D, tcstr,                                    &
             "sea-ice freeboard",                                                                   &
             "mean height of sea-ice surface above sea level",                                      &
             c1, c0,                                                                                &
             ns1, f_sifb, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siflcondbot,"siflcondbot","W/m2",tstr2D, tcstr,                   &
             "net conductive heat flux in sea-ice at the base",                                     &
             "conductive heat flux from the centre of the lowermost vertical sea-ice grid box",     &
             c1, c0,                                                                                &
             ns1, f_siflcondbot, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflcondtop,"siflcondtop","W/m2",tstr2D, tcstr,                   &
             "net conductive heat flux in sea-ice at the surface",                                  &
             "conductive heat flux from the centre of the uppermost vertical sea-ice grid box",     &
             c1, c0,                                                                                &
             ns1, f_siflcondtop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflfwbot,"siflfwbot","kg m-2 s-1",tstr2D, tcstr,                 &
             "freshwater flux from sea-ice",                                                        &
             "total flux of fresh water between ocean and sea ice", c1, c0,                         &
             ns1, f_siflfwbot, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siflfwdrain,"siflfwdrain","kg m-2 s-1",tstr2D, tcstr,             &
             "freshwater flux from sea-ice surface",                                                &
             "total flux of fresh water from sea-ice surface into underlying ocean",                &
             c1, c0,                                                                                &
             ns1, f_siflfwdrain, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sifllattop,"sifllattop","W/m2",tstr2D, tcstr,                     &
             "net latent heat flux over sea ice",                                                   &
             "positive downward", c1, c0,                                                           &
             ns1, f_sifllattop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sifllwdtop,"sifllwdtop","W/m2",tstr2D, tcstr,                     &
             "downwelling longwave flux over sea ice",                                              &
             "downwelling longwave flux from the atmosphere to the sea-ice surface ",               &
             c1, c0,                                                                                &
             ns1, f_sifllwdtop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sifllwutop,"sifllwutop","W/m2",tstr2D, tcstr,                     &
             "upwelling longwave flux over sea ice",                                                &
             "upward longwave flux from the sea-ice surface to the atmosphere",                     &
             c1, c0,                                                                                &
             ns1, f_sifllwutop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflsaltbot,"siflsaltbot","kg m-2 s-1",tstr2D, tcstr,             &
             "salt flux from sea ice",                                                              &
             "total flux of salt between ocean and sea ice", c1, c0,                                &
             ns1, f_siflsaltbot, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siflsensbot,"siflsensbot","W/m2",tstr2D, tcstr,                   &
             "net upward sensible heat flux under sea ice",                                         &
             "net sensible heat flux under sea ice from or to the ocean", c1, c0,                   &
             ns1, f_siflsensbot, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflsenstop,"siflsenstop","W/m2",tstr2D, tcstr,                   &
             "net downward sensible heat flux over sea ice",                                        &
             "positive downward", c1, c0,                                                           &
             ns1, f_siflsenstop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflswdbot,"siflswdbot","W/m2",tstr2D, tcstr,                     &
             "downwelling shortwave flux underneath sea ice",                                       &
             "amount of shortwave radiation that penetrates the sea ice",                           &
             c1, c0,                                                                                &
             ns1, f_siflswdbot, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflswdtop,"siflswdtop","W/m2",tstr2D, tcstr,                     &
             "downwelling shortwave flux over sea ice",                                             &
             "downwelling shortwave flux from the atmosphere to the sea-ice surface",               &
             c1, c0,                                                                                &
             ns1, f_siflswdtop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siflswutop,"siflswutop","W/m2",tstr2D, tcstr,                     &
             "upwelling shortwave flux over sea ice",                                               &
             "upward shortwave flux from the sea-ice surface to the atmosphere",                    &
             c1, c0,                                                                                &
             ns1, f_siflswutop, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siforcecoriolx,"siforcecoriolx","N m-2",tstr2D, tcstr,            &
             "coriolis force term in force balance (x-component)",                                  &
             "x-component of the force on sea ice caused by the Coriolis force",                    &
             c1, c0,                                                                                &
             ns1, f_siforcecoriolx, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siforcecorioly,"siforcecorioly","N m-2",tstr2D, tcstr,            &
             "coriolis force term in force balance (y-component)",                                  &
             "y-component of the force on sea ice caused by the Coriolis force",                    &
             c1, c0,                                                                                &
             ns1, f_siforcecorioly, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siforceintstrx,"siforceintstrx","N m-2",tstr2D, tcstr,            &
             "internal stress force term in force balance (x-component)",                           &
             "x-component of the force on sea ice caused by internal stress (divergence of sigma)", &
             c1, c0,                                                                                &
             ns1, f_siforceintstrx, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siforceintstry,"siforceintstry","N m-2",tstr2D, tcstr,            &
             "internal stress force term in force balance (y-component)",                           &
             "y-component of the force on sea ice caused by internal stress (divergence of sigma)", &
             c1, c0,                                                                                &
             ns1, f_siforceintstry, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siforcetiltx,"siforcetiltx","N m-2",tstr2D, tcstr,                &
             "sea-surface tilt term in force balance (x-component)",                                &
             "x-component of the force on sea ice caused by sea-surface tilt",                      &
             c1, c0,                                                                                &
             ns1, f_siforcetiltx, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_siforcetilty,"siforcetilty","N m-2",tstr2D, tcstr,                &
             "sea surface tilt term in force balance (y-component)",                                &
             "y-component of the force on sea ice caused by sea-surface tilt",                      &
             c1, c0,                                                                                &
             ns1, f_siforcetilty, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sipr,"sipr","kg m-2 s-1",tstr2D, tcstr,                           &
             "rainfall rate over sea ice",                                                          &
             "mass of liquid precipitation falling onto sea ice", c1, c0,                           &
             ns1, f_sipr, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sisali,"sisali","ppt",tstr2D, tcstr,                              &
             "sea-ice salinity",                                                                    &
             "mean sea-ice salinity of all sea ice in grid cell",                                   &
             c1, c0,                                                                                &
             ns1, f_sisali, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sispeed,"sispeed","m/s",ustr2D, ucstr,                            &
             "sea-ice speed",                                                                       &
             "speed of ice (i.e. mean absolute velocity)", c1, c0,                                  &
             ns1, f_sispeed, avg_ice_present='final', mask_ice_free_points=.true.)

!        sidir is not actually in the CMIP7 table
!        call define_hist_field(n_sidir,"sidir","deg",ustr2D, ucstr,  &
!            "ice direction",                                         &
!            "vector direction - going to", c1, c0,                   &
!            ns1, f_sidir)

         call define_hist_field(n_sisnthick,"sisnthick","m",tstr2D, tcstr,            &
             "snow thickness",                                                        &
             "snow volume divided by sea-ice area", c1, c0,                           &
             ns1, f_sisnthick, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sistrxdtop,"sistrxdtop","N m-2",ustr2D, ucstr,      &
             "x-component of atmospheric stress on sea ice",                          &
             "x-component of the atmospheric stress on the surface of sea ice",       &
             c1, c0,                                                                  &
             ns1, f_sistrxdtop, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sistrydtop,"sistrydtop","N m-2",ustr2D, ucstr,      &
             "y-component of atmospheric stress on sea ice",                          &
             "y-component of the atmospheric stress on the surface of sea ice",       &
             c1, c0,                                                                  &
             ns1, f_sistrydtop, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sistrxubot,"sistrxubot","N m-2",ustr2D, ucstr,      &
             "x-component of ocean stress on sea ice",                                &
             "x-component of the ocean stress on the sea ice bottom ", c1, c0,        &
             ns1, f_sistrxubot, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sistryubot,"sistryubot","N m-2",ustr2D, ucstr,      &
             "y-component of ocean stress on sea ice",                                &
             "y-component of the ocean stress on the sea ice bottom ", c1, c0,        &
             ns1, f_sistryubot, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sitempbot,"sitempbot","K",tstr2D, tcstr,            &
             "temperature at ice-ocean interface",                                    &
             "mean temperature at the base of the sea ice", c1, Tffresh,              &
             ns1, f_sitempbot, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sitempsnic,"sitempsnic","K",tstr2D, tcstr,          &
             "temperature at snow-ice interface",                                     &
             "surface temperature when no snow present", c1, Tffresh,                 &
             ns1, f_sitempsnic, avg_ice_present='init', mask_ice_free_points=.true.)

         call define_hist_field(n_sitemptop,"sitemptop","K",tstr2D, tcstr,            &
             "surface temperature of sea ice",                                        &
             "mean surface temperature of the sea-ice covered part of the grid cell", &
             c1, Tffresh,                                                             &
             ns1, f_sitemptop, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_sithick,"sithick","m",tstr2D, tcstr,                &
             "sea-ice thickness",                                                     &
             "volume divided by sea-ice area", c1, c0,                                &
             ns1, f_sithick, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siu,"siu","m/s",ustr2D, ucstr,                      &
             "x-component of sea-ice velocity",                                       &
             "on native model grid", c1, c0,                                          &
             ns1, f_siu, avg_ice_present='final', mask_ice_free_points=.true.)

         call define_hist_field(n_siv,"siv","m/s",ustr2D, ucstr,                      &
             "y-component of sea-ice velocity",                                       &
             "on native model grid", c1, c0,                                          &
             ns1, f_siv, avg_ice_present='final', mask_ice_free_points=.true.)

         ! CMIP 2D extensive variables

         call define_hist_field(n_siconc,"siconc","%",tstr2D, tcstr,                            &
             "sea-ice area percentage (ocean grid)",                                            &
             "percentage of a given grid cell that is covered by sea ice on the ocean grid",    &
             c100, c0,                                                                          &
             ns1, f_siconc, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidconcdyn,"sidconcdyn","1/s",tstr2D, tcstr,                  &
             "sea-ice area fraction tendency due to dynamics",                                  &
             "total rate of change in sea-ice area fraction through dynamics-related processes",&
             c1, c0,                                                                            &
             ns1, f_sidconcdyn, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidconcth,"sidconcth","1/s",tstr2D, tcstr,                    &
             "sea-ice area fraction tendency due to thermodynamics",                            &
             "total rate of change in sea-ice area fraction through thermodynamic processes",   &
             c1, c0,                                                                            &
             ns1, f_sidconcth, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassdyn,"sidmassdyn","kg m-2 s-1",tstr2D, tcstr,           &
             "sea-ice mass change from dynamics",                                               &
             "total rate of change in sea-ice mass through dynamics-related processes",         &
             c1, c0,                                                                            &
             ns1, f_sidmassdyn, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassevapsubl,"sidmassevapsubl","kg m-2 s-1",tstr2D, tcstr, &
             "sea-ice mass change through evaporation and sublimation",                         &
             "rate of change of sea-ice mass through evaporation and sublimation",              &
             c1, c0,                                                                            &
             ns1, f_sidmassevapsubl, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassgrowthbot,"sidmassgrowthbot","kg m-2 s-1",tstr2D, tcstr,     &
             "sea-ice mass change through basal growth",                                              &
             "rate of change of sea-ice mass due to vertical growth of existing sea ice at its base", &
             c1, c0,                                                                                  &
             ns1, f_sidmassgrowthbot, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassgrowthsi,"sidmassgrowthsi","kg m-2 s-1",tstr2D, tcstr, &
             "sea-ice mass change from snow-to-ice conversion",                                 &
             "rate of change of sea-ice mass due to transformation of snow to sea ice",         &
             c1, c0,                                                                            &
             ns1, f_sidmassgrowthsi, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassgrowthwat,"sidmassgrowthwat","kg m-2 s-1",tstr2D, tcstr, &
             "sea-ice mass change through growth in supercooled open water (frazil)",             &
             "always positive or zero", c1, c0,                                                   &
             ns1, f_sidmassgrowthwat, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassmeltbot,"sidmassmeltbot","kg m-2 s-1",tstr2D, tcstr,   &
             "sea-ice mass change through bottom melting",                                      &
             "rate of change of sea-ice mass through melting/dissolution at the ice bottom",    &
             c1, c0,                                                                            &
             ns1, f_sidmassmeltbot, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassmeltlat,"sidmassmeltlat","kg m-2 s-1",tstr2D, tcstr,   &
             "sea-ice mass change through lateral melting",                                     &
             "rate of change of sea-ice mass through lateral melting/dissolution", c1, c0,      &
             ns1, f_sidmassmeltlat, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassmelttop,"sidmassmelttop","kg m-2 s-1",tstr2D, tcstr,   &
             "sea-ice mass change through surface melting",                                     &
             "rate of change of sea-ice mass through melting at the ice surface", c1, c0,       &
             ns1, f_sidmassmelttop, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmassth,"sidmassth","kg m-2 s-1",tstr2D, tcstr,             &
             "sea-ice mass change from thermodynamics",                                         &
             "total rate of change in sea-ice mass from thermodynamic processes",               &
             c1, c0,                                                                            &
             ns1, f_sidmassth, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmasstranx,"sidmasstranx","kg/s",ustr2D, ucstr,             &
             "x-component of sea-ice mass transport",                                           &
             "x-component of the sea-ice drift-induced transport of snow and sea ice mass",     &
             c1, c0,                                                                            &
             ns1, f_sidmasstranx, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sidmasstrany,"sidmasstrany","kg/s",ustr2D, ucstr,             &
             "y-component of sea-ice mass transport",                                           &
             "y-component of the sea-ice drift-induced transport of snow and sea ice mass",     &
             c1, c0,                                                                            &
             ns1, f_sidmasstrany, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sihc,"sihc","J m-2",tstr2D, tcstr,                            &
             "sea-ice heat content",                                                            &
             "heat content of all ice in grid cell", c1, c0,                                    &
             ns1, f_sihc, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_simass,"simass","kg m-2",tstr2D, tcstr,                       &
             "sea-ice mass per area",                                                           &
             "total mass of sea ice", c1, c0,                                                   &
             ns1, f_simass, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisaltmass,"sisaltmass","kg m-2",tstr2D, tcstr,               &
             "mass of salt in sea-ice per area",                                                &
             "total mass of all salt in sea ice", c1, c0,                                       &
             ns1, f_sisaltmass, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisnconc,"sisnconc","%",tstr2D, tcstr,                        &
             "snow area percentage",                                                            &
             "percentage of the sea-ice surface that is covered by snow",                       &
             c100, c0,                                                                          &
             ns1, f_sisnconc, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisndmassdyn,"sisndmassdyn","kg m-2 s-1",tstr2D, tcstr,       &
             "snow mass rate of change through advection by sea-ice dynamics",                  &
             "rate of change of snow mass due to sea ice dynamics", c1, c0,                     &
             ns1, f_sisndmassdyn, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisndmassmelt,"sisndmassmelt","kg m-2 s-1",tstr2D, tcstr,     &
             "snow mass rate of change through melt",                                           &
             "always negative or zero", c1, c0,                                                 &
             ns1, f_sisndmassmelt, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisndmasssi,"sisndmasssi","kg m-2 s-1",tstr2D, tcstr,         &
             "snow mass rate of change through snow-to-ice conversion",                         &
             "always negative or zero", c1, c0,                                                 &
             ns1, f_sisndmasssi, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisndmasssnf,"sisndmasssnf","kg m-2 s-1",tstr2D, tcstr,       &
             "snow mass change through snowfall",                                               &
             "rate of change of snow mass due to solid precipitation falling onto sea ice",     &
             c1, c0,                                                                            &
             ns1, f_sisndmasssnf, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisndmasssubl,"sisndmasssubl","kg m-2 s-1",tstr2D, tcstr,     &
             "snow mass rate of change through evaporation or sublimation",                     &
             "none", c1, c0,                                                                    &
             ns1, f_sisndmasssubl, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisnhc,"sisnhc","J m-2",tstr2D, tcstr,                        &
             "snow heat content",                                                               &
             "heat content of all snow in grid cell", c1, c0,                                   &
             ns1, f_sisnhc, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sisnmass,"sisnmass","kg m-2",tstr2D, tcstr,                   &
             "snow mass per area",                                                              &
             "total mass of snow on sea ice", c1, c0,                                           &
             ns1, f_sisnmass, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sitimefrac,"sitimefrac","1",tstr2D, tcstr,                    &
             "fraction of time steps with sea ice",                                             &
             "averaging period during which sea ice is present (siconc > 0) in a grid cell",    &
             c1, c0,                                                                            &
             ns1, f_sitimefrac, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sivol,"sivol","m",tstr2D, tcstr,                              &
             "sea-ice volume per area",                                                         &
             "total volume of sea ice divided by grid-cell area (equivalent thickness)",        &
             c1, c0,                                                                            &
             ns1, f_sivol, avg_ice_present='none', mask_ice_free_points=.false.)

         ! CMIP 2D instantaneous fields

         call define_hist_field(n_sidivvel,"sidivvel","s-1",ustr2D, ucstr,                      &
             "divergence of the sea-ice velocity field",                                        &
             "sidivvel is instantaneous", c1, c0,                                               &
             ns1, f_sidivvel, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sishearvel,"sishearvel","s-1",ustr2D, ucstr,                  &
             "maximum shear of the sea-ice velocity field",                                     &
             "sishearvel is instantaneous", c1, c0,                                             &
             ns1, f_sishearvel, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sistressave,"sistressave","N m-1",ustr2D, ucstr,              &
             "average normal stress in sea ice",                                                &
             "sistressave is instantaneous", c1, c0,                                            &
             ns1, f_sistressave, avg_ice_present='none', mask_ice_free_points=.false.)

         call define_hist_field(n_sistressmax,"sistressmax","N m-1",ustr2D, ucstr,              &
             "maximum shear stress in sea ice",                                                 &
             "sistressmax is instantaneous", c1, c0,                                            &
             ns1, f_sistressmax, avg_ice_present='none', mask_ice_free_points=.false.)

      endif ! if (histfreq_unit(ns1) /= 'x') then
      enddo ! ns1

      ! other 2D history variables

      ! mechanical redistribution
      call init_hist_mechred_2D

      ! melt ponds
      call init_hist_pond_2D

      ! biogeochemistry
      call init_hist_bgc_2D

      ! form drag
      call init_hist_drag_2D

      ! floe size distribution
      call init_hist_fsd_2D

      ! advanced snow physics
      call init_hist_snow_2D (dt)

      !-----------------------------------------------------------------
      ! 3D (category) variables looped separately for ordering
      !-----------------------------------------------------------------
      do ns1 = 1, nstreams
      if (histfreq_unit(ns1) /= 'x') then

           call define_hist_field(n_aicen,"aicen","1",tstr3Dc, tcstr,                 &
              "ice area, categories","none", c1, c0,                                  &
              ns1, f_aicen)

           call define_hist_field(n_vicen,"vicen","m",tstr3Dc, tcstr,                 &
              "ice volume, categories","none", c1, c0,                                &
              ns1, f_vicen)

           call define_hist_field(n_vsnon,"vsnon","m",tstr3Dc, tcstr,                 &
              "snow depth on ice, categories","volume per unit area of snow", c1, c0, &
              ns1, f_vsnon)

           call define_hist_field(n_snowfracn,"snowfracn","1",tstr3Dc, tcstr,         &
             "category mean snow fraction",                                           &
             "snow fraction per unit grid cell area", c1, c0,                         &
              ns1, f_snowfracn)

           call define_hist_field(n_fsurfn_ai,"fsurfn_ai","W/m^2",tstr3Dc, tcstr,     &
              "net surface heat flux, categories","weighted by ice area", c1, c0,     &
              ns1, f_fsurfn_ai)

           call define_hist_field(n_fcondtopn_ai,"fcondtopn_ai","W/m^2",tstr3Dc, tcstr, &
              "top sfc conductive heat flux, cat","weighted by ice area", c1, c0,       &
              ns1, f_fcondtopn_ai)

           call define_hist_field(n_fmelttn_ai,"fmelttn_ai","W/m^2",tstr3Dc, tcstr,   &
              "net sfc heat flux causing melt, cat","weighted by ice area", c1, c0,   &
              ns1, f_fmelttn_ai)

           call define_hist_field(n_flatn_ai,"flatn_ai","W/m^2",tstr3Dc, tcstr,       &
              "latent heat flux, category","weighted by ice area", c1, c0,            &
              ns1, f_flatn_ai)

           call define_hist_field(n_fsensn_ai,"fsensn_ai","W/m^2",tstr3Dc, tcstr,     &
              "sensible heat flux, category","weighted by ice area", c1, c0,          &
              ns1, f_fsensn_ai)

           call define_hist_field(n_keffn_top,"keffn_top","W/m^2/K",tstr3Dc, tcstr,   &
              "effective thermal conductivity of the top ice layer, categories",      &
              "multilayer scheme", c1, c0,                                            &
              ns1, f_keffn_top)

           ! CMIP 3D
           call define_hist_field(n_siitdconc,"siitdconc","%",tstr3Dc, tcstr,         &
              "sea-ice area percentages in ice thickness categories",                 &
              "percentage of grid cell covered by each ice thickness category",       &
              c100, c0,                                                               &
              ns1, f_siitdconc, avg_ice_present='none', mask_ice_free_points=.false.)

           call define_hist_field(n_siitdsnconc,"siitdsnconc","%",tstr3Dc, tcstr,       &
              "snow area percentages in ice thickness categories",                      &
              "percentage of grid cell covered by snow in each ice thickness category", &
              c100, c0,                                                                 &
              ns1, f_siitdsnconc, avg_ice_present='none', mask_ice_free_points=.false.)

           call define_hist_field(n_siitdsnthick,"siitdsnthick","m",tstr3Dc, tcstr,   &
              "snow thickness in ice thickness categories",                           &
              "actual thickness of snow in each ice thickness category",              &
              c1, c0,                                                                 &
              ns1, f_siitdsnthick, avg_ice_present='final', mask_ice_free_points=.false.)

           call define_hist_field(n_siitdthick,"siitdthick","m",tstr3Dc, tcstr,       &
              "sea-ice thickness in ice thickness categories",                        &
              "actual (floe) thickness of sea ice in each thickness category",        &
              c1, c0,                                                                 &
              ns1, f_siitdthick, avg_ice_present='final', mask_ice_free_points=.false.)

      endif ! if (histfreq_unit(ns1) /= 'x') then
      enddo ! ns1

      ! other 3D (category) history variables

      ! mechanical redistribution
      call init_hist_mechred_3Dc

      ! melt ponds
      call init_hist_pond_3Dc

      ! biogeochemistry
      call init_hist_bgc_3Dc

      ! advanced snow physics
      call init_hist_snow_3Dc

      !-----------------------------------------------------------------
      ! 3D (vertical) variables must be looped separately
      !-----------------------------------------------------------------

!      do ns1 = 1, nstreams
!      if (histfreq_unit(ns1) /= 'x') then

!         call define_hist_field(n_field3dz,"field3dz","1",tstr3Dz, tcstr, &
!            "example 3dz field",                    &
!            "vertical profile", c1, c0,                  &
!            ns1, f_field3dz)

!      endif ! if (histfreq_unit(ns1) /= 'x') then
!      enddo ! ns1

      ! biogeochemistry
      call init_hist_bgc_3Db
      call init_hist_bgc_3Da

      !-----------------------------------------------------------------
      ! 3D (floe size) variables must be looped separately
      !-----------------------------------------------------------------

      ! floe size distribution
      call init_hist_fsd_3Df

      !-----------------------------------------------------------------
      ! 4D (categories, vertical) variables must be looped separately
      !-----------------------------------------------------------------

      do ns1 = 1, nstreams
      if (histfreq_unit(ns1) /= 'x') then

         call define_hist_field(n_Tinz,"Tinz","C",tstr4Di, tcstr,   &
            "ice internal temperatures on CICE grid",               &
            "vertical profile", c1, c0,                             &
            ns1, f_Tinz)

         call define_hist_field(n_Sinz,"Sinz","ppt",tstr4Di, tcstr, &
            "ice internal bulk salinity",                           &
            "vertical profile", c1, c0,                             &
            ns1, f_Sinz)

      endif ! if (histfreq_unit(ns1) /= 'x') then
      enddo ! ns1

      do ns1 = 1, nstreams
      if (histfreq_unit(ns1) /= 'x') then

         call define_hist_field(n_Tsnz,"Tsnz","C",tstr4Ds, tcstr, &
            "snow internal temperatures",                         &
            "vertical profile", c1, c0,                           &
            ns1, f_Tsnz)

      endif ! if (histfreq_unit(ns1) /= 'x') then
      enddo

       if (f_Tinz   (1:1) /= 'x') then
            if (allocated(Tinz4d)) deallocate(Tinz4d)
            allocate(Tinz4d(nx_block,ny_block,nzilyr,ncat_hist))
       endif
       if (f_Sinz   (1:1) /= 'x')  then
            if (allocated(Sinz4d)) deallocate(Sinz4d)
            allocate(Sinz4d(nx_block,ny_block,nzilyr,ncat_hist))
       endif
       if (f_Tsnz   (1:1) /= 'x') then
            if (allocated(Tsnz4d)) deallocate(Tsnz4d)
            allocate(Tsnz4d(nx_block,ny_block,nzslyr,ncat_hist))
       endif

      !-----------------------------------------------------------------
      ! 4D (floe size, thickness categories) variables looped separately
      !-----------------------------------------------------------------

      ! floe size distribution
       call init_hist_fsd_4Df

      !-----------------------------------------------------------------
      ! fill icoord array with namelist values
      !-----------------------------------------------------------------

       icoord=.true.

       icoord(n_tlon   ) = f_tlon
       icoord(n_tlat   ) = f_tlat
       icoord(n_ulon   ) = f_ulon
       icoord(n_ulat   ) = f_ulat
       icoord(n_nlon   ) = f_nlon
       icoord(n_nlat   ) = f_nlat
       icoord(n_elon   ) = f_elon
       icoord(n_elat   ) = f_elat

      !-----------------------------------------------------------------
      ! fill igrd array with namelist values
      !-----------------------------------------------------------------

      igrd=.true.

      igrd(n_tmask     ) = f_tmask
      igrd(n_umask     ) = f_umask
      igrd(n_nmask     ) = f_nmask
      igrd(n_emask     ) = f_emask
      igrd(n_blkmask   ) = f_blkmask
      igrd(n_tarea     ) = f_tarea
      igrd(n_uarea     ) = f_uarea
      igrd(n_narea     ) = f_narea
      igrd(n_earea     ) = f_earea
      igrd(n_dxt       ) = f_dxt
      igrd(n_dyt       ) = f_dyt
      igrd(n_dxu       ) = f_dxu
      igrd(n_dyu       ) = f_dyu
      igrd(n_dxn       ) = f_dxn
      igrd(n_dyn       ) = f_dyn
      igrd(n_dxe       ) = f_dxe
      igrd(n_dye       ) = f_dye
      igrd(n_HTN       ) = f_HTN
      igrd(n_HTE       ) = f_HTE
      igrd(n_ANGLE     ) = f_ANGLE
      igrd(n_ANGLET    ) = f_ANGLET

      igrdz=.true.
      igrdz(n_NCAT     ) = f_NCAT
      igrdz(n_VGRDi    ) = f_VGRDi
      igrdz(n_VGRDs    ) = f_VGRDs
      igrdz(n_VGRDb    ) = f_VGRDb
      igrdz(n_VGRDa    ) = f_VGRDa
      igrdz(n_NFSD     ) = f_NFSD

      !-----------------------------------------------------------------
      ! diagnostic output
      !-----------------------------------------------------------------

      ntmp(:) = 0
      if (my_task == master_task) then
        write(nu_diag,*) ' '
        write(nu_diag,*) 'total number of history fields = ',num_avail_hist_fields_tot
        write(nu_diag,*) 'max number of history fields   = ',max_avail_hist_fields
        write(nu_diag,*) 'The following variables will be ', &
                         'written to the history tape: '
        write(nu_diag,101) 'description','units','variable','frequency','x'
        if (num_avail_hist_fields_tot == 0) &
           write(nu_diag,*) '*** WARNING: NO HISTORY FIELDS WILL BE WRITTEN ***'
        do n=1,num_avail_hist_fields_tot
           if (avail_hist_fields(n)%vhistfreq_n /= 0) &
           write(nu_diag,100) avail_hist_fields(n)%vdesc, &
              avail_hist_fields(n)%vunit, avail_hist_fields(n)%vname, &
              avail_hist_fields(n)%vhistfreq,avail_hist_fields(n)%vhistfreq_n
           do ns = 1, nstreams
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                 ntmp(ns)=ntmp(ns)+1
           enddo
        enddo ! num_avail_hist_fields_tot
        write(nu_diag,*) ' '
      endif
  100 format (1x,a40,2x,a16,2x,a12,1x,a1,2x,i6)
  101 format (2x,a19,10x,a16,9x,a12,2x,a,3x,a1)

      call broadcast_array(ntmp, master_task)
      do ns = 1, nstreams
         if (ntmp(ns)==0) histfreq_n(ns) = 0
      enddo

      !-----------------------------------------------------------------
      ! initialize the history arrays
      !-----------------------------------------------------------------

      if (allocated(a2D)) deallocate(a2D)
      if (num_avail_hist_fields_2D > 0) &
      allocate(a2D(nx_block,ny_block,num_avail_hist_fields_2D,max_blocks))

      if (allocated(a3Dc)) deallocate(a3Dc)
      if (num_avail_hist_fields_3Dc > 0) &
      allocate(a3Dc(nx_block,ny_block,ncat_hist,num_avail_hist_fields_3Dc,max_blocks))

      if (allocated(a3Dz)) deallocate(a3Dz)
      if (num_avail_hist_fields_3Dz > 0) &
      allocate(a3Dz(nx_block,ny_block,nzilyr,num_avail_hist_fields_3Dz,max_blocks))

      if (allocated(a3Db)) deallocate(a3Db)
      if (num_avail_hist_fields_3Db > 0) &
      allocate(a3Db(nx_block,ny_block,nzblyr,num_avail_hist_fields_3Db,max_blocks))

      if (allocated(a3Da)) deallocate(a3Da)
      if (num_avail_hist_fields_3Da > 0) &
      allocate(a3Da(nx_block,ny_block,nzalyr,num_avail_hist_fields_3Da,max_blocks))

      if (allocated(a3Df)) deallocate(a3Df)
      if (num_avail_hist_fields_3Df > 0) &
      allocate(a3Df(nx_block,ny_block,nfsd_hist,num_avail_hist_fields_3Df,max_blocks))

      if (allocated(a4Di)) deallocate(a4Di)
      if (num_avail_hist_fields_4Di > 0) &
      allocate(a4Di(nx_block,ny_block,nzilyr,ncat_hist,num_avail_hist_fields_4Di,max_blocks))

      if (allocated(a4Ds)) deallocate(a4Ds)
      if (num_avail_hist_fields_4Ds > 0) &
      allocate(a4Ds(nx_block,ny_block,nzslyr,ncat_hist,num_avail_hist_fields_4Ds,max_blocks))

      if (allocated(a4Df)) deallocate(a4Df)
      if (num_avail_hist_fields_4Df > 0) &
      allocate(a4Df(nx_block,ny_block,nfsd_hist,ncat_hist,num_avail_hist_fields_4Df,max_blocks))

      if (allocated(a2D))  a2D (:,:,:,:)     = c0
      if (allocated(a3Dc)) a3Dc(:,:,:,:,:)   = c0
      if (allocated(a3Dz)) a3Dz(:,:,:,:,:)   = c0
      if (allocated(a3Db)) a3Db(:,:,:,:,:)   = c0
      if (allocated(a3Da)) a3Da(:,:,:,:,:)   = c0
      if (allocated(a3Df)) a3Df(:,:,:,:,:)   = c0
      if (allocated(a4Di)) a4Di(:,:,:,:,:,:) = c0
      if (allocated(a4Ds)) a4Ds(:,:,:,:,:,:) = c0
      if (allocated(a4Df)) a4Df(:,:,:,:,:,:) = c0
      avgct(:) = c0
      albcnt(:,:,:,:) = c0
      snwcnt(:,:,:,:) = c0

      if (restart .and. yday >= c2) then
! restarting midyear gives erroneous onset dates
         mlt_onset = 999._dbl_kind
         frz_onset = 999._dbl_kind
      else
         mlt_onset = c0
         frz_onset = c0
      endif

      end subroutine init_hist

!=======================================================================

! accumulate average ice quantities or snapshots
!
! author:   Elizabeth C. Hunke, LANL

      subroutine accum_hist (dt)

      use ice_blocks, only: block, get_block, nx_block, ny_block
      use ice_domain, only: blocks_ice, nblocks
      use ice_domain_size, only: nfsd
      use ice_grid, only: tmask, lmask_n, lmask_s, dxU, dyU, grid_ice
      use ice_calendar, only: new_year, write_history, write_restart, &
                              write_ic, timesecs, histfreq_unit, nstreams, mmonth, &
                              new_month, write_histrest
      use ice_dyn_eap, only: a11, a12, e11, e12, e22, s11, s12, s22, &
          yieldstress11, yieldstress12, yieldstress22
      use ice_dyn_shared, only: kdyn, principal_stress
      use ice_flux, only: fsw, flw, fsnow, frain, sst, sss, uocn, vocn, &
          frzmlt_init, scale_factor, fswabs, fswup, fswthru, alvdr, alvdf, alidr, alidf, &
          albice, albsno, albpnd, coszen, flat, fsens, flwout, evap, evaps, evapi, &
          Tair, Tref, Qref, congel, frazil, frazil_diag, snoice, dsnow, &
          melts, meltb, meltt, meltl, fresh, fsalt, fresh_ai, fsalt_ai, &
          fhocn, fhocn_ai, uatm, vatm, fbot, Tbot, Tsnice, fswthru_ai, &
          strairxU, strairyU, strtltxU, strtltyU, strintxU, strintyU, &
          taubxU, taubyU, strocnxU, strocnyU, &
          strairxN, strairyN, strtltxN, strtltyN, strintxN, strintyN, &
          taubxN, taubyN, strocnxN, strocnyN, &
          strairxE, strairyE, strtltxE, strtltyE, strintxE, strintyE, &
          taubxE, taubyE, strocnxE, strocnyE, &
          fmU, fmN, fmE, daidtt, dvidtt, daidtd, dvidtd, dvsdtd, fsurf, &
          fcondtop, fcondbot, fsurfn, fcondtopn, flatn, fsensn, albcnt, snwcnt, &
          stressp_1, stressm_1, stress12_1, &
          stresspT, stressmT, stress12T, &
          stressp_2, stressp_3, stressp_4, sig1, sig2, sigP, &
          mlt_onset, frz_onset, dagedtt, dagedtd, fswint_ai, keffn_top, &
          snowfrac, alvdr_ai, alvdf_ai, alidr_ai, alidf_ai, update_ocn_f, &
          cpl_frazil
      use ice_arrays_column, only: snowfracn, Cdn_atm, Cdn_ocn
      use ice_history_shared ! almost everything
      use ice_history_write, only: ice_write_hist
      use ice_history_bgc, only: accum_hist_bgc
      use ice_history_mechred, only: accum_hist_mechred
      use ice_history_mechred, only: n_alvl, n_ardg, f_ardg
      use ice_history_pond, only: accum_hist_pond
      use ice_history_pond, only: n_apond_ai, f_apond_ai
      use ice_history_snow, only: accum_hist_snow, &
          f_rhos_cmp, f_rhos_cnt, n_rhos_cmp, n_rhos_cnt
      use ice_history_drag, only: accum_hist_drag
      use ice_history_fsd, only: accum_hist_fsd
      use ice_state ! almost everything
      use ice_timers, only: ice_timer_start, ice_timer_stop, timer_readwrite

      real (kind=dbl_kind), intent(in) :: &
         dt      ! time step

      ! local variables

      integer (kind=int_kind) :: &
           i,j,k,ic,n,ns,nn,  &
           iblk             , & ! block index
           ilo,ihi,jlo,jhi  , & ! beginning and end of physical domain
           nstrm                ! nstreams (1 if writing initial condition)

      real (kind=dbl_kind) :: &
           timedbl          , & ! temporary dbl for time bounds
           ravgct           , & ! 1/avgct
           ravgctz              ! 1/avgct

      real (kind=dbl_kind) :: &
           qn                ,& ! temporary variable for enthalpy
           sn                   ! temporary variable for salinity

      real (kind=dbl_kind), dimension (nx_block,ny_block) :: &
         worka, workb, ravgip, ravgip_init, ravgip_pond, ravgip_ridge, rho_ice, rho_ocn, sal_ice

      real (kind=dbl_kind), dimension (nx_block,ny_block,ncat_hist) :: &
         ravgipn, workc

      real (kind=dbl_kind) :: awtvdr, awtidr, awtvdf, awtidf, puny, secday, rad_to_deg
      real (kind=dbl_kind) :: Tffresh, rhoi, rhos, rhow, ice_ref_salinity
      real (kind=dbl_kind) :: dfresh, dfsalt, sicen
      logical (kind=log_kind) :: formdrag, skl_bgc
      logical (kind=log_kind) :: tr_pond, tr_aero, tr_brine, tr_snow, tr_pond_topo
      integer (kind=int_kind) :: ktherm
      integer (kind=int_kind) :: nt_sice, nt_qice, nt_qsno, nt_iage, nt_FY, nt_Tsfc, &
                                 nt_alvl, nt_apnd
      character (len=char_len) :: saltflux_option

      type (block) :: &
         this_block           ! block information for current block
      character(len=*), parameter :: subname = '(accum_hist)'

      call icepack_query_parameters(awtvdr_out=awtvdr, awtidr_out=awtidr, &
           awtvdf_out=awtvdf, awtidf_out=awtidf, puny_out=puny, secday_out=secday, &
           rad_to_deg_out=rad_to_deg)
      call icepack_query_parameters(Tffresh_out=Tffresh, rhoi_out=rhoi, rhos_out=rhos, &
           rhow_out=rhow, ice_ref_salinity_out=ice_ref_salinity)
      call icepack_query_parameters(formdrag_out=formdrag, skl_bgc_out=skl_bgc, ktherm_out=ktherm)
      call icepack_query_parameters(saltflux_option_out=saltflux_option)
      call icepack_query_tracer_flags(tr_aero_out=tr_aero, tr_brine_out=tr_brine, tr_snow_out=tr_snow, &
           tr_pond_out=tr_pond, tr_pond_topo_out=tr_pond_topo)
      call icepack_query_tracer_indices(nt_sice_out=nt_sice, nt_qice_out=nt_qice, &
           nt_qsno_out=nt_qsno, nt_iage_out=nt_iage, nt_FY_out=nt_FY, nt_Tsfc_out=nt_Tsfc, &
           nt_alvl_out=nt_alvl, nt_apnd_out=nt_apnd)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      !---------------------------------------------------------------
      ! increment step counter
      !---------------------------------------------------------------

      n2D     = num_avail_hist_fields_2D
      n3Dccum = n2D     + num_avail_hist_fields_3Dc
      n3Dzcum = n3Dccum + num_avail_hist_fields_3Dz
      n3Dbcum = n3Dzcum + num_avail_hist_fields_3Db
      n3Dacum = n3Dbcum + num_avail_hist_fields_3Da
      n3Dfcum = n3Dacum + num_avail_hist_fields_3Df
      n4Dicum = n3Dfcum + num_avail_hist_fields_4Di
      n4Dscum = n4Dicum + num_avail_hist_fields_4Ds
      n4Dfcum = n4Dscum + num_avail_hist_fields_4Df ! should equal num_avail_hist_fields_tot

      do ns = 1,nstreams
         if (.not. hist_avg(ns)) then  ! write snapshots
           do n = 1,n2D
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a2D(:,:,n,:) = c0
           enddo
           do n = n2D + 1, n3Dccum
              nn = n - n2D
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a3Dc(:,:,:,nn,:) = c0
           enddo
           do n = n3Dccum + 1, n3Dzcum
              nn = n - n3Dccum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a3Dz(:,:,:,nn,:) = c0
           enddo
           do n = n3Dzcum + 1, n3Dbcum
              nn = n - n3Dzcum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a3Db(:,:,:,nn,:) = c0
           enddo
           do n = n3Dbcum + 1, n3Dacum
              nn = n - n3Dbcum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a3Da(:,:,:,nn,:) = c0
           enddo
           do n = n3Dacum + 1, n3Dfcum
              nn = n - n3Dacum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a3Df(:,:,:,nn,:) = c0
           enddo
           do n = n3Dfcum + 1, n4Dicum
              nn = n - n3Dfcum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a4Di(:,:,:,:,nn,:) = c0
           enddo
           do n = n4Dicum + 1, n4Dscum
              nn = n - n4Dicum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a4Ds(:,:,:,:,nn,:) = c0
           enddo
           do n = n4Dscum + 1, n4Dfcum
              nn = n - n4Dscum
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) &
                  a4Df(:,:,:,:,nn,:) = c0
           enddo
           avgct(ns) = c1
         else                      ! write averages over time histfreq_unit
           avgct(ns) = avgct(ns) + c1
         endif
         if (avgct(ns) == c1) then
            timedbl = (timesecs-dt)/(secday)
            time_beg(ns) = real(timedbl,kind=real_kind)
         endif
      enddo  ! ns

      !---------------------------------------------------------------
      ! increment field
      !---------------------------------------------------------------

#ifndef __INTEL_LLVM_COMPILER
      !$OMP PARALLEL DO PRIVATE(iblk,i,j,ilo,ihi,jlo,jhi,this_block, &
      !$OMP             k,n,qn,ns,sn,rho_ocn,rho_ice,sal_ice,dfresh,dfsalt,sicen, &
      !$OMP             worka,workb,workc,Tinz4d,Sinz4d,Tsnz4d)
#endif

      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi

         worka(:,:) = c0
         workb(:,:) = c0

         if (allocated(a2D)) then

         workb(ilo:ihi,jlo:jhi) = aice_init(ilo:ihi,jlo:jhi,iblk)

!        if (f_example(1:1) /= 'x') &
!            call accum_hist_field(n_example,iblk, vice(:,:,iblk), a2D)
         if (f_hi       (1:1) /= 'x') &
            call accum_hist_field(n_hi       , iblk, vice     (:,:,iblk)        , a2D)
         if (f_hs       (1:1) /= 'x') &
            call accum_hist_field(n_hs       , iblk, vsno     (:,:,iblk)        , a2D)
         if (f_snowfrac (1:1) /= 'x') &
            call accum_hist_field(n_snowfrac , iblk, snowfrac (:,:,iblk)        , a2D)
         if (f_Tsfc     (1:1) /= 'x') &
            call accum_hist_field(n_Tsfc     , iblk, trcr     (:,:,nt_Tsfc,iblk), a2D)
         if (f_aice     (1:1) /= 'x') &
            call accum_hist_field(n_aice     , iblk, aice     (:,:,iblk)        , a2D)
         if (f_aice_init(1:1) /= 'x') &
            call accum_hist_field(n_aice_init, iblk, aice_init(:,:,iblk)        , a2D)
         if (f_uvel     (1:1) /= 'x') &
            call accum_hist_field(n_uvel     , iblk, uvel     (:,:,iblk)        , a2D)
         if (f_vvel     (1:1) /= 'x') &
            call accum_hist_field(n_vvel     , iblk, vvel     (:,:,iblk)        , a2D)

         if (f_icespd   (1:1) /= 'x') &
            call accum_hist_field_2D_speed(n_icespd, iblk, uvel(:,:,iblk), vvel(:,:,iblk), a2D)

         if (f_icedir(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              if (abs(uvel(i,j,iblk)) > puny .or. abs(vvel(i,j,iblk)) > puny) then
                 worka(i,j) = atan2(uvel(i,j,iblk),vvel(i,j,iblk))*rad_to_deg
                 worka(i,j) = worka(i,j) + c180
              endif
           enddo
           enddo
           call accum_hist_field(n_icedir, iblk, worka(:,:), a2D)
         endif
         if (f_uvelN   (1:1) /= 'x') &
            call accum_hist_field(n_uvelN , iblk, uvelN(:,:,iblk), a2D)
         if (f_vvelN   (1:1) /= 'x') &
            call accum_hist_field(n_vvelN , iblk, vvelN(:,:,iblk), a2D)
         if (f_icespdN (1:1) /= 'x') &
            call accum_hist_field_2D_speed(n_icespdN, iblk, uvelN(:,:,iblk), vvelN(:,:,iblk), a2D)

         if (f_icedirN(1:1) /= 'x') then
            worka(:,:) = c0
            do j = jlo, jhi
            do i = ilo, ihi
               if (abs(uvelN(i,j,iblk)) > puny .or. abs(vvelN(i,j,iblk)) > puny) &
                  worka(i,j) = atan2(uvelN(i,j,iblk),vvelN(i,j,iblk))*rad_to_deg
                  worka(i,j) = worka(i,j) + c180
            enddo
            enddo
            call accum_hist_field(n_icedirN, iblk, worka(:,:)     , a2D)
         endif
         if (f_uvelE   (1:1) /= 'x') &
            call accum_hist_field(n_uvelE , iblk, uvelE(:,:,iblk), a2D)
         if (f_vvelE   (1:1) /= 'x') &
            call accum_hist_field(n_vvelE , iblk, vvelE(:,:,iblk), a2D)
         if (f_icespdE (1:1) /= 'x') &
            call accum_hist_field_2D_speed(n_icespdE, iblk, uvelE(:,:,iblk), vvelE(:,:,iblk), a2D)

         if (f_icedirE(1:1) /= 'x') then
            worka(:,:) = c0
            do j = jlo, jhi
            do i = ilo, ihi
               if (abs(uvelE(i,j,iblk)) > puny .or. abs(vvelE(i,j,iblk)) > puny) &
                  worka(i,j) = atan2(uvelE(i,j,iblk),vvelE(i,j,iblk))*rad_to_deg
                  worka(i,j) = worka(i,j) + c180
            enddo
            enddo
            call accum_hist_field(n_icedirE , iblk, worka(:,:)    , a2D)
         endif
         if (f_uatm   (1:1) /= 'x')   &
            call accum_hist_field(n_uatm    , iblk, uatm(:,:,iblk), a2D)
         if (f_vatm   (1:1) /= 'x')   &
            call accum_hist_field(n_vatm    , iblk, vatm(:,:,iblk), a2D)
         if (f_atmspd   (1:1) /= 'x') &
            call accum_hist_field_2D_speed(n_atmspd, iblk, uatm(:,:,iblk), vatm(:,:,iblk), a2D)

         if (f_atmdir(1:1) /= 'x') then
            worka(:,:) = c0
            do j = jlo, jhi
            do i = ilo, ihi
               if (abs(uatm(i,j,iblk)) > puny .or. abs(vatm(i,j,iblk)) > puny) &
                  worka(i,j) = atan2(uatm(i,j,iblk),vatm(i,j,iblk))*rad_to_deg
                  worka(i,j) = worka(i,j) + c180
            enddo
            enddo
            call accum_hist_field(n_atmdir , iblk, worka(:,:)                , a2D)
         endif
         if (f_sice   (1:1) /= 'x') then
            do j = jlo, jhi
            do i = ilo, ihi
               worka(i,j) = c0
               do k = 1, nzilyr
                  worka(i,j) = worka(i,j) + trcr(i,j,nt_sice+k-1,iblk)
               enddo
               worka(i,j) = worka(i,j) / nzilyr
            enddo
            enddo
            call accum_hist_field(n_sice   , iblk, worka(:,:)                , a2D)
         endif

         if (f_fswup(1:1) /= 'x')   &
            call accum_hist_field(n_fswup  , iblk, fswup(:,:,iblk)           , a2D)
         if (f_fswdn  (1:1) /= 'x') &
            call accum_hist_field(n_fswdn  , iblk, fsw  (:,:,iblk)           , a2D)
         if (f_flwdn  (1:1) /= 'x') &
            call accum_hist_field(n_flwdn  , iblk, flw  (:,:,iblk)           , a2D)
         if (f_snow   (1:1) /= 'x') &
            call accum_hist_field(n_snow   , iblk, fsnow(:,:,iblk)           , a2D)
         if (f_snow_ai(1:1) /= 'x') &
            call accum_hist_field(n_snow_ai, iblk, fsnow(:,:,iblk),workb(:,:), a2D)
         if (f_rain   (1:1) /= 'x') &
            call accum_hist_field(n_rain   , iblk, frain(:,:,iblk)           , a2D)
         if (f_rain_ai(1:1) /= 'x') &
            call accum_hist_field(n_rain_ai, iblk, frain(:,:,iblk),workb(:,:), a2D)

         if (f_sst    (1:1) /= 'x') &
            call accum_hist_field(n_sst    , iblk, sst(:,:,iblk)             , a2D)
         if (f_sss    (1:1) /= 'x') &
            call accum_hist_field(n_sss    , iblk, sss(:,:,iblk)             , a2D)
         if (f_uocn   (1:1) /= 'x') &
            call accum_hist_field(n_uocn   , iblk, uocn(:,:,iblk)            , a2D)
         if (f_vocn   (1:1) /= 'x') &
            call accum_hist_field(n_vocn   , iblk, vocn(:,:,iblk)            , a2D)
         if (f_ocnspd (1:1) /= 'x') &
            call accum_hist_field_2D_speed(n_ocnspd, iblk, uocn(:,:,iblk), vocn(:,:,iblk), a2D)

         if (f_ocndir(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              if (abs(uocn(i,j,iblk)) > puny .or. abs(vocn(i,j,iblk)) > puny) &
                 worka(i,j) = atan2(uocn(i,j,iblk),vocn(i,j,iblk))*rad_to_deg
              if (worka(i,j) < 0.0 ) then
                 worka(i,j) = worka(i,j) + c360
              else
                 worka(i,j) = worka(i,j) * c1
              endif
           enddo
           enddo
           call accum_hist_field(n_ocndir     , iblk, worka       (:,:)               , a2D)
         endif
         if (f_frzmlt    (1:1) /= 'x') &
             call accum_hist_field(n_frzmlt   , iblk, frzmlt_init(:,:,iblk)           , a2D)
         if (f_fswfac    (1:1) /= 'x') &
             call accum_hist_field(n_fswfac   , iblk, scale_factor(:,:,iblk)          , a2D)
         if (f_fswabs    (1:1) /= 'x') &
             call accum_hist_field(n_fswabs   , iblk, fswabs(:,:,iblk)                , a2D)
         if (f_fswint_ai (1:1) /= 'x') &
             call accum_hist_field(n_fswint_ai, iblk, fswint_ai(:,:,iblk)             , a2D)

     if (f_fswabs_ai (1:1)/= 'x')  &
             call accum_hist_field(n_fswabs_ai, iblk, fswabs(:,:,iblk), aice(:,:,iblk), a2D)

         if (f_albsni(1:1) /= 'x') then
             worka(ilo:ihi,jlo:jhi) = awtvdr*alvdr_ai(ilo:ihi,jlo:jhi,iblk) &
                        + awtidr*alidr_ai(ilo:ihi,jlo:jhi,iblk)             &
                        + awtvdf*alvdf_ai(ilo:ihi,jlo:jhi,iblk)             &
                        + awtidf*alidf_ai(ilo:ihi,jlo:jhi,iblk)
             call accum_hist_field(n_albsni, iblk, worka, a2D)
         endif

         if (f_alvdr     (1:1) /= 'x') &
             call accum_hist_field(n_alvdr     , iblk, alvdr   (:,:,iblk), a2D)
         if (f_alidr     (1:1) /= 'x') &
             call accum_hist_field(n_alidr     , iblk, alidr   (:,:,iblk), a2D)
         if (f_alvdf     (1:1) /= 'x') &
             call accum_hist_field(n_alvdf     , iblk, alvdf   (:,:,iblk), a2D)
         if (f_alidf     (1:1) /= 'x') &
             call accum_hist_field(n_alidf     , iblk, alidf   (:,:,iblk), a2D)
         if (f_alvdr_ai  (1:1) /= 'x') &
             call accum_hist_field(n_alvdr_ai  , iblk, alvdr_ai(:,:,iblk), a2D)
         if (f_alidr_ai  (1:1) /= 'x') &
             call accum_hist_field(n_alidr_ai  , iblk, alidr_ai(:,:,iblk), a2D)
         if (f_alvdf_ai  (1:1) /= 'x') &
             call accum_hist_field(n_alvdf_ai  , iblk, alvdf_ai(:,:,iblk), a2D)
         if (f_alidf_ai  (1:1) /= 'x') &
             call accum_hist_field(n_alidf_ai  , iblk, alidf_ai(:,:,iblk), a2D)

         if (f_albice    (1:1) /= 'x') &
             call accum_hist_field(n_albice    , iblk, albice  (:,:,iblk), a2D)
         if (f_albsno    (1:1) /= 'x') &
             call accum_hist_field(n_albsno    , iblk, albsno  (:,:,iblk), a2D)
         if (f_albpnd    (1:1) /= 'x') &
             call accum_hist_field(n_albpnd    , iblk, albpnd  (:,:,iblk), a2D)
         if (f_coszen    (1:1) /= 'x') &
             call accum_hist_field(n_coszen    , iblk, coszen  (:,:,iblk), a2D)

         if (f_flat      (1:1) /= 'x') &
             call accum_hist_field(n_flat      , iblk, flat    (:,:,iblk)                , a2D)
         if (f_flat_ai   (1:1) /= 'x') &
             call accum_hist_field(n_flat_ai   , iblk, flat    (:,:,iblk), aice(:,:,iblk), a2D)
         if (f_fsens     (1:1) /= 'x') &
             call accum_hist_field(n_fsens     , iblk, fsens   (:,:,iblk)                , a2D)
         if (f_fsens_ai  (1:1) /= 'x') &
             call accum_hist_field(n_fsens_ai  , iblk, fsens   (:,:,iblk), aice(:,:,iblk), a2D)
         if (f_flwup     (1:1) /= 'x') &
             call accum_hist_field(n_flwup     , iblk, flwout  (:,:,iblk)                , a2D)
         if (f_flwup_ai  (1:1) /= 'x') &
             call accum_hist_field(n_flwup_ai  , iblk, flwout  (:,:,iblk), aice(:,:,iblk), a2D)
         if (f_evap      (1:1) /= 'x') &
             call accum_hist_field(n_evap      , iblk, evap    (:,:,iblk)                , a2D)
         if (f_evap_ai   (1:1) /= 'x') &
             call accum_hist_field(n_evap_ai   , iblk, evap    (:,:,iblk), aice(:,:,iblk), a2D)

         if (f_Tair      (1:1) /= 'x') &
             call accum_hist_field(n_Tair      , iblk, Tair    (:,:,iblk)                , a2D)
         if (f_Tref      (1:1) /= 'x') &
             call accum_hist_field(n_Tref      , iblk, Tref    (:,:,iblk)                , a2D)
         if (f_Qref      (1:1) /= 'x') &
             call accum_hist_field(n_Qref      , iblk, Qref    (:,:,iblk)                , a2D)
         if (f_congel    (1:1) /= 'x') &
             call accum_hist_field(n_congel    , iblk, congel  (:,:,iblk)                , a2D)
         if (f_frazil    (1:1) /= 'x') &
             call accum_hist_field(n_frazil    , iblk, frazil  (:,:,iblk)                , a2D)
         if (f_snoice    (1:1) /= 'x') &
             call accum_hist_field(n_snoice    , iblk, snoice  (:,:,iblk)                , a2D)
         if (f_dsnow     (1:1) /= 'x') &
             call accum_hist_field(n_dsnow     , iblk, dsnow   (:,:,iblk)                , a2D)
         if (f_meltt     (1:1) /= 'x') &
             call accum_hist_field(n_meltt     , iblk, meltt   (:,:,iblk)                , a2D)
         if (f_melts     (1:1) /= 'x') &
             call accum_hist_field(n_melts     , iblk, melts   (:,:,iblk)                , a2D)
         if (f_meltb     (1:1) /= 'x') &
             call accum_hist_field(n_meltb     , iblk, meltb   (:,:,iblk)                , a2D)
         if (f_meltl     (1:1) /= 'x') &
             call accum_hist_field(n_meltl     , iblk, meltl   (:,:,iblk)                , a2D)

         if (f_fresh     (1:1) /= 'x') &
             call accum_hist_field(n_fresh     , iblk, fresh   (:,:,iblk)                , a2D)
         if (f_fresh_ai  (1:1) /= 'x') &
             call accum_hist_field(n_fresh_ai  , iblk, fresh_ai(:,:,iblk)                , a2D)
         if (f_fsalt     (1:1) /= 'x') &
             call accum_hist_field(n_fsalt     , iblk, fsalt   (:,:,iblk)                , a2D)
         if (f_fsalt_ai  (1:1) /= 'x') &
             call accum_hist_field(n_fsalt_ai  , iblk, fsalt_ai(:,:,iblk)                , a2D)

         if (f_fbot      (1:1) /= 'x') &
             call accum_hist_field(n_fbot      , iblk, fbot      (:,:,iblk)                , a2D)
         if (f_fhocn     (1:1) /= 'x') &
             call accum_hist_field(n_fhocn     , iblk, fhocn     (:,:,iblk)                , a2D)
         if (f_fhocn_ai  (1:1) /= 'x') &
             call accum_hist_field(n_fhocn_ai  , iblk, fhocn_ai  (:,:,iblk)                , a2D)
         if (f_fswthru   (1:1) /= 'x') &
             call accum_hist_field(n_fswthru   , iblk, fswthru   (:,:,iblk)                , a2D)
         if (f_fswthru_ai(1:1) /= 'x') &
             call accum_hist_field(n_fswthru_ai, iblk, fswthru_ai(:,:,iblk)                , a2D)

         if (f_strairx   (1:1) /= 'x') &
             call accum_hist_field(n_strairx   , iblk, strairxU  (:,:,iblk)                , a2D)
         if (f_strairy   (1:1) /= 'x') &
             call accum_hist_field(n_strairy   , iblk, strairyU  (:,:,iblk)                , a2D)
         if (f_strtltx   (1:1) /= 'x') &
             call accum_hist_field(n_strtltx   , iblk, strtltxU  (:,:,iblk)                , a2D)
         if (f_strtlty   (1:1) /= 'x') &
             call accum_hist_field(n_strtlty   , iblk, strtltyU  (:,:,iblk)                , a2D)
         if (f_strcorx   (1:1) /= 'x') &
             call accum_hist_field(n_strcorx   , iblk, fmU       (:,:,iblk), vvel(:,:,iblk), a2D)
         if (f_strcory   (1:1) /= 'x') then
             worka(ilo:ihi,jlo:jhi) = -c1*fmU(ilo:ihi,jlo:jhi,iblk)
             call accum_hist_field(n_strcory   , iblk, worka               , uvel(:,:,iblk), a2D)
         endif
         if (f_strocnx   (1:1) /= 'x') &
            call accum_hist_field(n_strocnx   , iblk, strocnxU   (:,:,iblk)                , a2D)
         if (f_strocny   (1:1) /= 'x') &
            call accum_hist_field(n_strocny   , iblk, strocnyU   (:,:,iblk)                , a2D)
         if (f_strintx   (1:1) /= 'x') &
            call accum_hist_field(n_strintx   , iblk, strintxU   (:,:,iblk)                , a2D)
         if (f_strinty   (1:1) /= 'x') &
            call accum_hist_field(n_strinty   , iblk, strintyU   (:,:,iblk)                , a2D)
         if (f_taubx     (1:1) /= 'x') &
            call accum_hist_field(n_taubx     , iblk, taubxU     (:,:,iblk)                , a2D)
         if (f_tauby     (1:1) /= 'x') &
            call accum_hist_field(n_tauby     , iblk, taubyU     (:,:,iblk)                , a2D)
         if (f_strairxN  (1:1) /= 'x') &
            call accum_hist_field(n_strairxN  , iblk, strairxN   (:,:,iblk)                , a2D)
         if (f_strairyN  (1:1) /= 'x') &
            call accum_hist_field(n_strairyN  , iblk, strairyN   (:,:,iblk)                , a2D)
         if (f_strairxE  (1:1) /= 'x') &
            call accum_hist_field(n_strairxE  , iblk, strairxE   (:,:,iblk)                , a2D)
         if (f_strairyE  (1:1) /= 'x') &
            call accum_hist_field(n_strairyE  , iblk, strairyE   (:,:,iblk)                , a2D)
         if (f_strtltxN  (1:1) /= 'x') &
            call accum_hist_field(n_strtltxN  , iblk, strtltxN   (:,:,iblk)                , a2D)
         if (f_strtltyN  (1:1) /= 'x') &
            call accum_hist_field(n_strtltyN  , iblk, strtltyN   (:,:,iblk)                , a2D)
         if (f_strtltxE  (1:1) /= 'x') &
            call accum_hist_field(n_strtltxE  , iblk, strtltxE   (:,:,iblk)                , a2D)
         if (f_strtltyE  (1:1) /= 'x') &
            call accum_hist_field(n_strtltyE  , iblk, strtltyE   (:,:,iblk)                , a2D)
         if (f_strcorxN  (1:1) /= 'x') &
            call accum_hist_field(n_strcorxN  , iblk, fmN        (:,:,iblk),vvelN(:,:,iblk), a2D)
         if (f_strcoryN  (1:1) /= 'x') &
            call accum_hist_field(n_strcoryN  , iblk, -fmN       (:,:,iblk),uvelN(:,:,iblk), a2D)
         if (f_strcorxE  (1:1) /= 'x') &
            call accum_hist_field(n_strcorxE  , iblk, fmE        (:,:,iblk),vvelE(:,:,iblk), a2D)
         if (f_strcoryE  (1:1) /= 'x') &
            call accum_hist_field(n_strcoryE  , iblk, -fmE       (:,:,iblk),uvelE(:,:,iblk), a2D)
         if (f_strocnxN  (1:1) /= 'x') &
            call accum_hist_field(n_strocnxN  , iblk, strocnxN   (:,:,iblk)                , a2D)
         if (f_strocnyN  (1:1) /= 'x') &
            call accum_hist_field(n_strocnyN  , iblk, strocnyN   (:,:,iblk)                , a2D)
         if (f_strocnxE  (1:1) /= 'x') &
            call accum_hist_field(n_strocnxE  , iblk, strocnxE   (:,:,iblk)                , a2D)
         if (f_strocnyE  (1:1) /= 'x') &
            call accum_hist_field(n_strocnyE  , iblk, strocnyE   (:,:,iblk)                , a2D)
         if (f_strintxN  (1:1) /= 'x') &
            call accum_hist_field(n_strintxN  , iblk, strintxN   (:,:,iblk)                , a2D)
         if (f_strintyN  (1:1) /= 'x') &
            call accum_hist_field(n_strintyN  , iblk, strintyN   (:,:,iblk)                , a2D)
         if (f_strintxE  (1:1) /= 'x') &
            call accum_hist_field(n_strintxE  , iblk, strintxE   (:,:,iblk)                , a2D)
         if (f_strintyE  (1:1) /= 'x') &
            call accum_hist_field(n_strintyE  , iblk, strintyE   (:,:,iblk)                , a2D)
         if (f_taubxN    (1:1) /= 'x') &
            call accum_hist_field(n_taubxN    , iblk, taubxN     (:,:,iblk)                , a2D)
         if (f_taubyN    (1:1) /= 'x') &
            call accum_hist_field(n_taubyN    , iblk, taubyN     (:,:,iblk)                , a2D)
         if (f_taubxE    (1:1) /= 'x') &
            call accum_hist_field(n_taubxE    , iblk, taubxE     (:,:,iblk)                , a2D)
         if (f_taubyE    (1:1) /= 'x') &
            call accum_hist_field(n_taubyE    , iblk, taubyE     (:,:,iblk)                , a2D)
         if (f_strength  (1:1) /= 'x') &
            call accum_hist_field(n_strength  , iblk, strength   (:,:,iblk)                , a2D)

! The following fields (divu, shear, vort, sig1, and sig2) will be smeared
!  if averaged over more than a few days.
! Snapshots may be more useful (see below).

!        if (f_divu   (1:1) /= 'x') &
!             call accum_hist_field(n_divu,    iblk, divu(:,:,iblk), a2D)
!        if (f_shear  (1:1) /= 'x') &
!             call accum_hist_field(n_shear,   iblk, shear(:,:,iblk), a2D)
!        if (f_vort  (1:1) /= 'x') &
!             call accum_hist_field(n_vort,    iblk, vort(:,:,iblk), a2D)
!        if (f_sig1   (1:1) /= 'x') &
!             call accum_hist_field(n_sig1,    iblk, sig1(:,:,iblk), a2D)
!        if (f_sig2   (1:1) /= 'x') &
!             call accum_hist_field(n_sig2,    iblk, sig2(:,:,iblk), a2D)
!        if (f_trsig  (1:1) /= 'x') &
!             call accum_hist_field(n_trsig,   iblk, trsig(:,:,iblk), a2D)

         if (f_dvidtt    (1:1) /= 'x') &
            call accum_hist_field(n_dvidtt    , iblk, dvidtt     (:,:,iblk)                , a2D)
         if (f_dvidtd    (1:1) /= 'x') &
            call accum_hist_field(n_dvidtd    , iblk, dvidtd     (:,:,iblk)                , a2D)
         if (f_daidtt    (1:1) /= 'x') &
            call accum_hist_field(n_daidtt    , iblk, daidtt     (:,:,iblk)                , a2D)
         if (f_daidtd    (1:1) /= 'x') &
            call accum_hist_field(n_daidtd    , iblk, daidtd     (:,:,iblk)                , a2D)
         if (f_dagedtt   (1:1) /= 'x') &
            call accum_hist_field(n_dagedtt   , iblk, dagedtt    (:,:,iblk)                , a2D)
         if (f_dagedtd   (1:1) /= 'x') &
            call accum_hist_field(n_dagedtd   , iblk, dagedtd    (:,:,iblk)                , a2D)

         if (f_fsurf_ai  (1:1) /= 'x') &
            call accum_hist_field(n_fsurf_ai  , iblk, fsurf      (:,:,iblk), aice(:,:,iblk), a2D)
         if (f_fcondtop_ai(1:1)/= 'x') &
            call accum_hist_field(n_fcondtop_ai,iblk, fcondtop   (:,:,iblk), aice(:,:,iblk), a2D)

         if (f_icepresent(1:1) /= 'x') then
            worka(:,:) = c0
            do j = jlo, jhi
            do i = ilo, ihi
               if (aice(i,j,iblk) > puny) worka(i,j) = c1
            enddo
            enddo
            call accum_hist_field(n_icepresent, iblk, worka         , a2D)
         endif

         ! 2D CMIP fields

         if (f_sitimefrac(1:1) /= 'x') then
            worka(:,:) = c0
            do j = jlo, jhi
            do i = ilo, ihi
               if (aice(i,j,iblk) > puny) worka(i,j) = c1
            enddo
            enddo
            call accum_hist_field(n_sitimefrac, iblk, worka         , a2D)
         endif

         if (f_sithick(1:1) /= 'x') &
            call accum_hist_field(n_sithick   , iblk, vice(:,:,iblk), a2D)

         if (f_sivol(1:1) /= 'x')   &
            call accum_hist_field(n_sivol     , iblk, vice(:,:,iblk), a2D)

         rho_ice(:,:) = rhoi
         rho_ocn(:,:) = rhow
         sal_ice(:,:) = ice_ref_salinity

         if (ktherm == 2) then
            do j = jlo, jhi
            do i = ilo, ihi
               call ice_brine_density(trcr(i,j,nt_qice:nt_qice+nzilyr-1,iblk),trcr(i,j,nt_sice:nt_sice+nzilyr-1,iblk), &
                                      sss(i,j,iblk), rho_ice(i,j), rho_ocn(i,j), sal_ice(i,j))
            enddo
            enddo
         endif

         if (f_simass    (1:1) /= 'x') &
            call accum_hist_field(n_simass   , iblk, rho_ice (:,:)     , vice(:,:,iblk)       , a2D)

         if (f_sisaltmass(1:1) /= 'x') then
            worka(ilo:ihi,jlo:jhi) = rho_ice(ilo:ihi,jlo:jhi)*sal_ice(ilo:ihi,jlo:jhi)*vice(ilo:ihi,jlo:jhi,iblk)
            call accum_hist_field(n_sisaltmass, iblk, worka, a2D)
         endif

         if (f_sisali    (1:1) /= 'x') &
           call accum_hist_field(n_sisali    , iblk, aice    (:,:,iblk), sal_ice               , a2D)

         if (f_siconc    (1:1) /= 'x') &
           call accum_hist_field(n_siconc    , iblk, aice    (:,:,iblk)                        , a2D)

         if (f_sisnconc  (1:1) /= 'x') &
           call accum_hist_field(n_sisnconc  , iblk, snowfrac(:,:,iblk)                        , a2D)

         if (f_sisnmass  (1:1) /= 'x') &
           call accum_hist_field(n_sisnmass  , iblk, vsno    (:,:,iblk), rhos                  , a2D)

         if (f_siage     (1:1) /= 'x') &
           call accum_hist_field(n_siage     , iblk, aice    (:,:,iblk), trcr(:,:,nt_iage,iblk), a2D)

         if (f_sisnthick (1:1) /= 'x') &
           call accum_hist_field(n_sisnthick , iblk, vsno    (:,:,iblk)                        , a2D)

         if (f_sitemptop (1:1) /= 'x') &
           call accum_hist_field(n_sitemptop , iblk, aice    (:,:,iblk), trcr(:,:,nt_Tsfc,iblk), a2D)

         ! Tsnice is already multiplied by aicen in icepack.
         if (f_sitempsnic(1:1) /= 'x') &
           call accum_hist_field(n_sitempsnic, iblk, Tsnice  (:,:,iblk)                        , a2D)

         if (f_sitempbot (1:1) /= 'x') &
           call accum_hist_field(n_sitempbot , iblk,aice_init(:,:,iblk), Tbot(:,:,iblk)        , a2D)

         if (f_siu       (1:1) /= 'x') &
           call accum_hist_field(n_siu       , iblk, aice    (:,:,iblk), uvel(:,:,iblk)        , a2D)

         if (f_siv       (1:1) /= 'x') &
           call accum_hist_field(n_siv       , iblk, aice    (:,:,iblk), vvel(:,:,iblk)        , a2D)

         if (f_sispeed(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = aice(i,j,iblk) &
                         * sqrt(uvel(i,j,iblk)*uvel(i,j,iblk)+vvel(i,j,iblk)*vvel(i,j,iblk))
           enddo
           enddo
           call accum_hist_field(n_sispeed   , iblk, worka   (:,:)                             , a2D)
         endif

!        if (f_sidir(1:1) /= 'x') then
!          worka(:,:) = c0
!          do j = jlo, jhi
!          do i = ilo, ihi
!             if (abs(uvel(i,j,iblk)) > puny .or. abs(vvel(i,j,iblk)) > puny) &
!                worka(i,j) = atan2(uvel(i,j,iblk),vvel(i,j,iblk))*rad_to_deg
!             if (worka(i,j) < 0.0 ) then
!                worka(i,j) = worka(i,j) + c360
!             else
!                worka(i,j) = worka(i,j) * c1
!             endif
!          enddo
!          enddo
!          call accum_hist_field(n_sidir, iblk, worka(:,:), a2D)
!        endif

         if (f_sidmasstranx(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = (rho_ice(i,j)*p5*(vice(i+1,j,iblk)+vice(i,j,iblk))*dyU(i,j,iblk) &
                         + rhos*p5*(vsno(i+1,j,iblk)+vsno(i,j,iblk))*dyU(i,j,iblk)) &
                         *  p5*(uvel(i,j-1,iblk)+uvel(i,j,iblk))
           enddo
           enddo
           call accum_hist_field(n_sidmasstranx, iblk, worka(:,:), a2D)
         endif

         if (f_sidmasstrany(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = (rho_ice(i,j)*p5*(vice(i,j+1,iblk)+vice(i,j,iblk))*dxU(i,j,iblk) &
                         + rhos*p5*(vsno(i,j+1,iblk)+vsno(i,j,iblk))*dxU(i,j,iblk)) &
                         *  p5*(vvel(i-1,j,iblk)+vvel(i,j,iblk))
           enddo
           enddo
           call accum_hist_field(n_sidmasstrany, iblk, worka(:,:)                        , a2D)
         endif

         if (f_sistrxdtop (1:1) /= 'x') &
           call accum_hist_field(n_sistrxdtop  , iblk, aice (:,:,iblk),strairxU(:,:,iblk), a2D)

         if (f_sistrydtop (1:1) /= 'x') &
           call accum_hist_field(n_sistrydtop  , iblk, aice (:,:,iblk),strairyU(:,:,iblk), a2D)

         if (f_sistrxubot (1:1) /= 'x') &
           call accum_hist_field(n_sistrxubot  , iblk, aice (:,:,iblk),strocnxU(:,:,iblk), a2D)

         if (f_sistryubot (1:1) /= 'x') &
           call accum_hist_field(n_sistryubot  , iblk, aice (:,:,iblk),strocnyU(:,:,iblk), a2D)

         if (f_sicompstren(1:1) /= 'x') &
           call accum_hist_field(n_sicompstren , iblk, aice (:,:,iblk),strength(:,:,iblk), a2D)

         if (f_sihc(1:1) /= 'x') then
            worka(:,:) = c0
            do k = 1,nzilyr
            do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = worka(i,j) + trcr(i,j,nt_qice+k-1,iblk)*vice(i,j,iblk)/real(nzilyr,kind=dbl_kind)
           enddo
           enddo
           enddo
           call accum_hist_field(n_sihc        , iblk, worka(:,:)                        , a2D)
         endif

         if (f_sisnhc(1:1) /= 'x') then
           worka(:,:) = c0
           do k = 1,nzslyr
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = worka(i,j) + trcr(i,j,nt_qsno+k-1,iblk)*vsno(i,j,iblk)/real(nzslyr,kind=dbl_kind)
           enddo
           enddo
           enddo
           call accum_hist_field(n_sisnhc,     iblk, worka(:,:)                          , a2D)
         endif

         if (f_sidconcth       (1:1) /= 'x') &
            call accum_hist_field(n_sidconcth        , iblk, daidtt(:,:,iblk)            , a2D)

         if (f_sidconcdyn      (1:1) /= 'x') &
            call accum_hist_field(n_sidconcdyn       , iblk, daidtd(:,:,iblk)            , a2D)

         if (f_sidmassth       (1:1) /= 'x') &
            call accum_hist_field(n_sidmassth        , iblk, rho_ice(:,:),dvidtt(:,:,iblk), a2D)

         if (f_sidmassdyn      (1:1) /= 'x') &
            call accum_hist_field(n_sidmassdyn       , iblk, rho_ice(:,:),dvidtd(:,:,iblk), a2D)

         if (f_sidmassgrowthwat(1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = rho_ice(ilo:ihi,jlo:jhi)*frazil(ilo:ihi,jlo:jhi,iblk)/dt
            call accum_hist_field(n_sidmassgrowthwat, iblk, worka                          , a2D)

         if (f_sidmassgrowthbot(1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = rho_ice(ilo:ihi,jlo:jhi)*congel(ilo:ihi,jlo:jhi,iblk)/dt
            call accum_hist_field(n_sidmassgrowthbot, iblk, worka                          , a2D)

         if (f_sidmassgrowthsi (1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = rho_ice(ilo:ihi,jlo:jhi)*snoice(ilo:ihi,jlo:jhi,iblk)/dt
            call accum_hist_field(n_sidmassgrowthsi , iblk, worka                          , a2D)

         if (f_sisndmasssi     (1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = -snoice(ilo:ihi,jlo:jhi,iblk)*rhos/dt
            call accum_hist_field(n_sisndmasssi    , iblk, worka                           , a2D)

         if (f_sidmassevapsubl (1:1) /= 'x') &
           call accum_hist_field(n_sidmassevapsubl , iblk, rho_ice(:,:),evapi(:,:,iblk)    , a2D)

         if (f_sidmassmelttop  (1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = -rho_ice(ilo:ihi,jlo:jhi)*meltt(ilo:ihi,jlo:jhi,iblk)/dt
            call accum_hist_field(n_sidmassmelttop , iblk, worka                           , a2D)

         if (f_sidmassmeltbot  (1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = -rho_ice(ilo:ihi,jlo:jhi)*meltb(ilo:ihi,jlo:jhi,iblk)/dt
            call accum_hist_field(n_sidmassmeltbot, iblk, worka                            , a2D)

         if (f_sidmassmeltlat  (1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = -rho_ice(ilo:ihi,jlo:jhi)*meltl(ilo:ihi,jlo:jhi,iblk)/dt
            call accum_hist_field(n_sidmassmeltlat, iblk, worka                            , a2D)

         if (f_sisndmasssubl   (1:1) /= 'x') &
            call accum_hist_field(n_sisndmasssubl , iblk, evaps(:,:,iblk)                  , a2D)

         if (f_sisndmasssnf    (1:1) /= 'x') &
            call accum_hist_field(n_sisndmasssnf  , iblk, fsnow(:,:,iblk)                  , a2D)

         if (f_sisndmassmelt   (1:1) /= 'x') &
            worka(ilo:ihi,jlo:jhi) = -melts(ilo:ihi,jlo:jhi,iblk)*rhos/dt
            call accum_hist_field(n_sisndmassmelt , iblk, worka                            , a2D)

         if (f_sisndmassdyn    (1:1) /= 'x') &
            call accum_hist_field(n_sisndmassdyn  , iblk, dvsdtd(:,:,iblk), rhos           , a2D)

         if (f_siflswdtop      (1:1) /= 'x') &
           call accum_hist_field(n_siflswdtop     , iblk, aice_init(:,:,iblk),fsw(:,:,iblk), a2D)

         if (f_siflswutop      (1:1) /= 'x') &
           call accum_hist_field(n_siflswutop, iblk, fswup(:,:,iblk), a2D)

         if (f_siflswdbot      (1:1) /= 'x') &
           call accum_hist_field(n_siflswdbot, iblk, aice_init(:,:,iblk),fswthru(:,:,iblk) , a2D)

         if (f_sifllwdtop      (1:1) /= 'x') &
           call accum_hist_field(n_sifllwdtop, iblk, aice_init(:,:,iblk),flw(:,:,iblk)     , a2D)

         if (f_sifllwutop      (1:1) /= 'x') &
           call accum_hist_field(n_sifllwutop, iblk, aice(:,:,iblk)     , flwout(:,:,iblk) , a2D)

         if (f_siflsenstop     (1:1) /= 'x') &
           call accum_hist_field(n_siflsenstop,iblk, aice(:,:,iblk)     , fsens(:,:,iblk)  , a2D)

         if (f_siflsensbot     (1:1) /= 'x') &
           call accum_hist_field(n_siflsensbot,iblk, aice(:,:,iblk)     , fhocn(:,:,iblk)  , a2D)

         if (f_sifllattop      (1:1) /= 'x') &
           call accum_hist_field(n_sifllattop, iblk, aice(:,:,iblk)     , flat(:,:,iblk)   , a2D)

         if (f_siflcondtop     (1:1) /= 'x') &
           call accum_hist_field(n_siflcondtop,iblk, aice(:,:,iblk)     ,fcondtop(:,:,iblk), a2D)

         if (f_siflcondbot     (1:1) /= 'x') &
           call accum_hist_field(n_siflcondbot,iblk, aice(:,:,iblk)     ,fcondbot(:,:,iblk), a2D)

         if (f_sipr(1:1) /= 'x') then
           if (tr_pond_topo) then
              call accum_hist_field(n_sipr   , iblk, aice_init(:,:,iblk),frain   (:,:,iblk), a2D)
           else
              worka(:,:) = c0
              call accum_hist_field(n_sipr   , iblk, worka                                 , a2D)
           endif
         endif

         if (f_sifb(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              if (aice(i,j,iblk) > puny) then
                 worka(i,j) = max(((rho_ocn(i,j)-rho_ice(i,j))*vice(i,j,iblk)-rhos*vsno(i,j,iblk)) &
                                  / rho_ocn(i,j), c0)
              endif
           enddo
           enddo
           call accum_hist_field(n_sifb, iblk, worka(:,:), a2D)
         endif

         if (f_siflsaltbot(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              if (aice(i,j,iblk) > puny) then
!                Add in frazil flux
                 dfresh = c0
                 if (.not. update_ocn_f) then
                    if ( ktherm == 2 .and. cpl_frazil == 'fresh_ice_correction') then
                       dfresh = -rhoi*(frazil(i,j,iblk)-frazil_diag(i,j,iblk))/dt
                    else
                       dfresh = -rhoi*frazil(i,j,iblk)/dt
                    endif
                 endif
                 if (saltflux_option == 'prognostic') then
                    sicen = c0
                    do k = 1, nzilyr
                       sicen = sicen + trcr(i,j,nt_sice+k-1,iblk)*vice(i,j,iblk) &
                                     / real(nzilyr,kind=dbl_kind)
                    enddo
                    dfsalt = sicen*p001*dfresh
                 else
                    dfsalt = ice_ref_salinity*p001*dfresh
                 endif
                 worka(i,j) = aice(i,j,iblk)*(fsalt(i,j,iblk)+dfsalt)
              endif
           enddo
           enddo
           call accum_hist_field(n_siflsaltbot, iblk, worka(:,:), a2D)
         endif

         if (f_siflfwbot(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              if (aice(i,j,iblk) > puny) then
!                Add in frazil flux
                 dfresh = c0
                 if (.not. update_ocn_f) then
                    if ( ktherm == 2 .and. cpl_frazil == 'fresh_ice_correction') then
                       dfresh = -rhoi*(frazil(i,j,iblk)-frazil_diag(i,j,iblk))/dt
                    else
                       dfresh = -rhoi*frazil(i,j,iblk)/dt
                    endif
                 endif
                 worka(i,j) = aice(i,j,iblk)*(fresh(i,j,iblk)+dfresh)
              endif
           enddo
           enddo
           call accum_hist_field(n_siflfwbot, iblk, worka(:,:), a2D)
         endif

         if (f_siflfwdrain(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = aice(i,j,iblk)*(melts(i,j,iblk)+meltt(i,j,iblk))
           enddo
           enddo
           call accum_hist_field(n_siflfwdrain, iblk, worka(:,:), a2D)
         endif

         if (f_sidragtop   (1:1) /= 'x') &
           call accum_hist_field(n_sidragtop   , iblk, aice_init(:,:,iblk), Cdn_atm(:,:,iblk), a2D)

         if (f_sidragbot   (1:1) /= 'x') &
           call accum_hist_field(n_sidragbot   , iblk, aice_init(:,:,iblk), Cdn_ocn(:,:,iblk), a2D)

         if (f_siforcetiltx(1:1) /= 'x') &
           call accum_hist_field(n_siforcetiltx, iblk, aice_init(:,:,iblk), strtltxU(:,:,iblk), a2D)

         if (f_siforcetilty(1:1) /= 'x') &
           call accum_hist_field(n_siforcetilty, iblk, aice_init(:,:,iblk), strtltyU(:,:,iblk), a2D)

         if (f_siforcecoriolx(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = aice(i,j,iblk)*fmU(i,j,iblk)*vvel(i,j,iblk)
           enddo
           enddo
           call accum_hist_field(n_siforcecoriolx, iblk, worka(:,:), a2D)
         endif

         if (f_siforcecorioly(1:1) /= 'x') then
           worka(:,:) = c0
           do j = jlo, jhi
           do i = ilo, ihi
              worka(i,j) = -aice(i,j,iblk)*fmU(i,j,iblk)*uvel(i,j,iblk)
           enddo
           enddo
           call accum_hist_field(n_siforcecorioly, iblk, worka(:,:), a2D)
         endif

         if (f_siforceintstrx(1:1) /= 'x') &
           call accum_hist_field(n_siforceintstrx, iblk, aice(:,:,iblk),strintxU(:,:,iblk), a2D)

         if (f_siforceintstry(1:1) /= 'x') &
           call accum_hist_field(n_siforceintstry, iblk, aice(:,:,iblk),strintyU(:,:,iblk), a2D)

         endif ! if (allocated(a2D))

         if (allocated(a3Dc)) then

         ! 3D category fields
         if (f_aicen    (1:1) /= 'x') &
             call accum_hist_field(n_aicen-n2D      , iblk, ncat_hist, aicen    (:,:,1:ncat_hist,iblk), a3Dc)
         if (f_vicen    (1:1) /= 'x') &
             call accum_hist_field(n_vicen-n2D      , iblk, ncat_hist, vicen    (:,:,1:ncat_hist,iblk), a3Dc)
         if (f_vsnon    (1:1) /= 'x') &
             call accum_hist_field(n_vsnon-n2D      , iblk, ncat_hist, vsnon    (:,:,1:ncat_hist,iblk), a3Dc)
         if (f_snowfracn(1:1) /= 'x') &
             call accum_hist_field(n_snowfracn-n2D  , iblk, ncat_hist, snowfracn(:,:,1:ncat_hist,iblk), a3Dc)
         if (f_snowfracn(1:1) /= 'x') &
             call accum_hist_field(n_snowfracn-n2D  , iblk, ncat_hist, snowfracn(:,:,1:ncat_hist,iblk), a3Dc)
         if (f_keffn_top(1:1) /= 'x') &
             call accum_hist_field(n_keffn_top-n2D  , iblk, ncat_hist, keffn_top(:,:,1:ncat_hist,iblk), a3Dc)
         if (f_fsurfn_ai   (1:1) /= 'x') then
            workc(ilo:ihi,jlo:jhi,1:ncat_hist) =                                  &
                 fsurfn    (ilo:ihi,jlo:jhi,1:ncat_hist,iblk)                     &
               * aicen_init(ilo:ihi,jlo:jhi,1:ncat_hist,iblk)
            call accum_hist_field(n_fsurfn_ai-n2D   , iblk, ncat_hist, workc                          , a3Dc)
         endif
         if (f_fcondtopn_ai(1:1) /= 'x') then
            workc(ilo:ihi,jlo:jhi,1:ncat_hist) =                                  &
                 fcondtopn (ilo:ihi,jlo:jhi,1:ncat_hist,iblk)                     &
               * aicen_init(ilo:ihi,jlo:jhi,1:ncat_hist,iblk)
            call accum_hist_field(n_fcondtopn_ai-n2D, iblk, ncat_hist, workc                          , a3Dc)
         endif
         if (f_flatn_ai    (1:1) /= 'x') then
            workc(ilo:ihi,jlo:jhi,1:ncat_hist) =                                  &
                 flatn     (ilo:ihi,jlo:jhi,1:ncat_hist,iblk)                     &
               * aicen_init(ilo:ihi,jlo:jhi,1:ncat_hist,iblk)
            call accum_hist_field(n_flatn_ai-n2D    , iblk, ncat_hist, workc                          , a3Dc)
         endif
         if (f_fsensn_ai   (1:1) /= 'x') then
            workc(ilo:ihi,jlo:jhi,1:ncat_hist) =                                  &
                 fsensn    (ilo:ihi,jlo:jhi,1:ncat_hist,iblk)                     &
               * aicen_init(ilo:ihi,jlo:jhi,1:ncat_hist,iblk)
            call accum_hist_field(n_fsensn_ai-n2D   , iblk, ncat_hist, workc                          , a3Dc)
         endif
         ! Calculate surface heat flux that causes melt (calculated by the
         ! atmos in HadGEM3 so needed for checking purposes)
         if (f_fmelttn_ai   (1:1) /= 'x') then
            workc(ilo:ihi,jlo:jhi,1:ncat_hist) =                                  &
                 max(fsurfn   (ilo:ihi,jlo:jhi,1:ncat_hist,iblk)                  &
                   - fcondtopn(ilo:ihi,jlo:jhi,1:ncat_hist,iblk), c0)             &
               * aicen_init   (ilo:ihi,jlo:jhi,1:ncat_hist,iblk)
            call accum_hist_field(n_fmelttn_ai-n2D  , iblk, ncat_hist, workc                          , a3Dc)
         endif

         if (f_siitdconc   (1:1) /= 'x') &
           call accum_hist_field(n_siitdconc-n2D    , iblk, ncat_hist, aicen     (:,:,:,iblk)         , a3Dc)

         if (f_siitdsnconc   (1:1) /= 'x') &
           call accum_hist_field(n_siitdsnconc-n2D  , iblk, ncat_hist, snowfracn (:,:,:,iblk)         , a3Dc)

         if (f_siitdthick   (1:1) /= 'x') &
           call accum_hist_field(n_siitdthick-n2D   , iblk, ncat_hist, vicen     (:,:,:,iblk)         , a3Dc)

         if (f_siitdsnthick   (1:1) /= 'x') &
           call accum_hist_field(n_siitdsnthick-n2D , iblk, ncat_hist, vsnon     (:,:,:,iblk)         , a3Dc)

         endif ! if (allocated(a3Dc))

         if (allocated(a4Di)) then

! example for 3D field (x,y,z)
!         if (f_field3dz   (1:1) /= 'x') &
!             call accum_hist_field(n_field3dz-n3Dccum, iblk, nzilyr, &
!                                   field3dz(:,:,1:nzilyr,iblk), a3Dz)

         ! 4D category fields
         if (f_Tinz   (1:1) /= 'x') then
            Tinz4d(:,:,:,:) = c0
            do n = 1, ncat_hist
               do j = jlo, jhi
               do i = ilo, ihi
                  do k = 1, nzilyr
                     qn = trcrn(i,j,nt_qice+k-1,n,iblk)
                     sn = trcrn(i,j,nt_sice+k-1,n,iblk)
                     Tinz4d(i,j,k,n) = icepack_ice_temperature(qn,sn)
                  enddo
               enddo
               enddo
            enddo
            call accum_hist_field(n_Tinz-n3Dfcum, iblk, nzilyr, ncat_hist, &
                                  Tinz4d(:,:,1:nzilyr,1:ncat_hist), a4Di)
         endif
         if (f_Sinz   (1:1) /= 'x') then
            Sinz4d(:,:,:,:) = c0
            do n = 1, ncat_hist
               do j = jlo, jhi
               do i = ilo, ihi
                  if (vicen(i,j,n,iblk) > puny) then
                     Sinz4d(i,j,1:nzilyr,n) = trcrn(i,j,nt_sice:nt_sice+nzilyr-1,n,iblk)
                  endif
               enddo
               enddo
            enddo
            call accum_hist_field(n_Sinz-n3Dfcum, iblk, nzilyr, ncat_hist, &
                                  Sinz4d(:,:,1:nzilyr,1:ncat_hist), a4Di)
         endif

         endif ! if (allocated(a3Dc))

         if (allocated(a4Ds)) then

         if (f_Tsnz   (1:1) /= 'x') then
            Tsnz4d(:,:,:,:) = c0
            do n = 1, ncat_hist
               do j = jlo, jhi
               do i = ilo, ihi
                  do k = 1, nzslyr
                     qn = trcrn(i,j,nt_qsno+k-1,n,iblk)
                     Tsnz4d(i,j,k,n) = icepack_snow_temperature(qn)
                  enddo
               enddo
               enddo
            enddo
            call accum_hist_field(n_Tsnz-n4Dicum, iblk, nzslyr, ncat_hist, &
                                  Tsnz4d(:,:,1:nzslyr,1:ncat_hist), a4Ds)
         endif

         endif ! if (allocated(a4Ds))

         if (allocated(a3Dc) .and. allocated(a2D)) then

         ! Calculate aggregate surface melt flux by summing category values
         if (f_fmeltt_ai(1:1) /= 'x') then
          do ns = 1, nstreams
            if (n_fmeltt_ai(ns) /= 0) then
               worka(:,:) = c0
               do j = jlo, jhi
               do i = ilo, ihi
                if (tmask(i,j,iblk)) then
                  do n=1,ncat_hist
                     worka(i,j)  = worka(i,j) + a3Dc(i,j,n,n_fmelttn_ai(ns)-n2D,iblk)
                  enddo            ! n
                endif              ! tmask
               enddo                ! i
               enddo                ! j
               a2D(:,:,n_fmeltt_ai(ns),iblk) = worka(:,:)
            endif
          enddo
         endif

         endif
      !---------------------------------------------------------------
      ! accumulate other history output
      !---------------------------------------------------------------

         ! mechanical redistribution
         call accum_hist_mechred (iblk)

         ! melt ponds
         call accum_hist_pond (iblk)

         ! biogeochemistry
         call accum_hist_bgc (iblk)

         ! form drag
         call accum_hist_drag (iblk)

         ! floe size distribution
         call accum_hist_fsd (dt, iblk)

         ! advanced snow physics
         call accum_hist_snow (iblk)

      enddo                     ! iblk
#ifndef __INTEL_LLVM_COMPILER
      !$OMP END PARALLEL DO
#endif

      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      !---------------------------------------------------------------
      ! Write output files at prescribed intervals
      !---------------------------------------------------------------

      nstrm = nstreams
      if (write_ic) nstrm = 1

      do ns = 1, nstrm
      if (write_history(ns) .or. write_ic) then

      !---------------------------------------------------------------
      ! Mask out land points and convert units
      !---------------------------------------------------------------

        ravgct = c1/avgct(ns)
        !$OMP PARALLEL DO PRIVATE(iblk,i,j,ilo,ihi,jlo,jhi,this_block, &
        !$OMP                     n,nn,ravgctz,ravgip,ravgip_init,ravgip_pond, &
        !$OMP                     ravgip_ridge,ravgipn)
        do iblk = 1, nblocks
           this_block = get_block(blocks_ice(iblk),iblk)
           ilo = this_block%ilo
           ihi = this_block%ihi
           jlo = this_block%jlo
           jhi = this_block%jhi

           ! Ice fraction really needs to be on one of the history
           ! streams, but in case it is not.

           if (n_aice(ns) > 0 .and. any(avail_hist_fields(:)%avg_ice_present == 'final')) then
              do j = jlo, jhi
              do i = ilo, ihi
                 if (a2D(i,j,n_aice(ns),iblk) > puny) then
                    ravgip(i,j) = c1/(a2D(i,j,n_aice(ns),iblk))
                 else
                    ravgip(i,j) = c0
                 endif
              enddo             ! i
              enddo             ! j
           elseif (f_aice(1:1) == 'x' .and. any(avail_hist_fields(:)%avg_ice_present == 'final')) then
              call abort_ice(subname//' ERROR: f_aice must be defined', file=__FILE__, line=__LINE__)
           endif
           if (n_aice_init(ns) > 0 .and. any(avail_hist_fields(:)%avg_ice_present == 'init')) then
              do j = jlo, jhi
              do i = ilo, ihi
                 if (a2D(i,j,n_aice_init(ns),iblk) > puny) then
                    ravgip_init(i,j) = c1/(a2D(i,j,n_aice_init(ns),iblk))
                 else
                    ravgip_init(i,j) = c0
                 endif
              enddo             ! i
              enddo             ! j
           elseif (f_aice_init(1:1) == 'x' .and. any(avail_hist_fields(:)%avg_ice_present == 'init')) then
              call abort_ice(subname//' ERROR: f_aice_init must be defined', file=__FILE__, line=__LINE__)
           endif
           if (n_apond_ai(ns) > 0 .and. any(avail_hist_fields(:)%avg_ice_present == 'pond')) then
              do j = jlo, jhi
              do i = ilo, ihi
                 if (a2D(i,j,n_apond_ai(ns),iblk) > puny) then
                    ravgip_pond(i,j) = c1/a2D(i,j,n_apond_ai(ns),iblk)
                 else
                    ravgip_pond(i,j) = c0
                 endif
              enddo             ! i
              enddo             ! j
           elseif (f_apond_ai(1:1) == 'x' .and. any(avail_hist_fields(:)%avg_ice_present == 'pond')) then
              call abort_ice(subname//' ERROR: f_apond_ai must be defined', file=__FILE__, line=__LINE__)
           endif
           if (n_ardg(ns) > 0 .and. any(avail_hist_fields(:)%avg_ice_present == 'ridge')) then
              do j = jlo, jhi
              do i = ilo, ihi
                 if (a2D(i,j,n_ardg(ns),iblk) > puny) then
                    ravgip_ridge(i,j) = c1/a2D(i,j,n_ardg(ns),iblk)
                 else
                    ravgip_ridge(i,j) = c0
                 endif
              enddo             ! i
              enddo             ! j
           elseif (f_ardg(1:1) == 'x' .and. any(avail_hist_fields(:)%avg_ice_present == 'ridge')) then
              call abort_ice(subname//' ERROR: f_ardg must be defined', file=__FILE__, line=__LINE__)
           endif
           if (n_aicen(ns) > n2D .and. any(avail_hist_fields(:)%avg_ice_present == 'final')) then
              do k=1,ncat_hist
              do j = jlo, jhi
              do i = ilo, ihi
                 if (a3Dc(i,j,k,n_aicen(ns)-n2D,iblk) > puny) then
                    ravgipn(i,j,k) = c1/(a3Dc(i,j,k,n_aicen(ns)-n2D,iblk))
                 else
                    ravgipn(i,j,k) = c0
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! k
           elseif (f_aicen(1:1) == 'x' .and. any(avail_hist_fields(:)%avg_ice_present == 'final')) then
              call abort_ice(subname//' ERROR: f_aicen must be defined', file=__FILE__, line=__LINE__)
           endif

           do n = 1, num_avail_hist_fields_2D
              if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) then

              ! Only average when/where ice present
              if (trim(avail_hist_fields(n)%avg_ice_present) == 'final') then
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (.not. tmask(i,j,iblk)) then
                       a2D(i,j,n,iblk) = spval_dbl
                    else                            ! convert units
                       a2D(i,j,n,iblk) = avail_hist_fields(n)%cona*a2D(i,j,n,iblk) &
                                      * ravgip(i,j) + avail_hist_fields(n)%conb
                    endif
                 enddo             ! i
                 enddo             ! j
              elseif (trim(avail_hist_fields(n)%avg_ice_present) == 'init') then
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (.not. tmask(i,j,iblk)) then
                       a2D(i,j,n,iblk) = spval_dbl
                    else                            ! convert units
                       a2D(i,j,n,iblk) = avail_hist_fields(n)%cona*a2D(i,j,n,iblk) &
                                      * ravgip_init(i,j) + avail_hist_fields(n)%conb
                    endif
                 enddo             ! i
                 enddo             ! j
              elseif (trim(avail_hist_fields(n)%avg_ice_present) == 'pond') then
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (.not. tmask(i,j,iblk)) then
                       a2D(i,j,n,iblk) = spval_dbl
                    else                            ! convert units
                       a2D(i,j,n,iblk) = avail_hist_fields(n)%cona*a2D(i,j,n,iblk) &
                                      * ravgip_pond(i,j) + avail_hist_fields(n)%conb
                    endif
                 enddo             ! i
                 enddo             ! j
              elseif (trim(avail_hist_fields(n)%avg_ice_present) == 'ridge') then
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (.not. tmask(i,j,iblk)) then
                       a2D(i,j,n,iblk) = spval_dbl
                    else                            ! convert units
                       a2D(i,j,n,iblk) = avail_hist_fields(n)%cona*a2D(i,j,n,iblk) &
                                      * ravgip_ridge(i,j) + avail_hist_fields(n)%conb
                    endif
                 enddo             ! i
                 enddo             ! j
              else
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (.not. tmask(i,j,iblk)) then ! mask out land points
                       a2D(i,j,n,iblk) = spval_dbl
                    else                            ! convert units
                       a2D(i,j,n,iblk) = avail_hist_fields(n)%cona*a2D(i,j,n,iblk) &
                                      * ravgct + avail_hist_fields(n)%conb
                    endif
                 enddo             ! i
                 enddo             ! j
              endif

              ! Mask ice-free points
              if (avail_hist_fields(n)%mask_ice_free_points .and. &
                  trim(avail_hist_fields(n)%avg_ice_present) == 'final') then
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (ravgip(i,j) == c0) a2D(i,j,n,iblk) = spval_dbl
                 enddo             ! i
                 enddo             ! j
              endif

              if (avail_hist_fields(n)%mask_ice_free_points .and. &
                  trim(avail_hist_fields(n)%avg_ice_present) == 'init') then
                 do j = jlo, jhi
                 do i = ilo, ihi
                    if (ravgip_init(i,j) == c0) a2D(i,j,n,iblk) = spval_dbl
                 enddo             ! i
                 enddo             ! j
              endif
            endif

              ! back out albedo/zenith angle dependence
!             if (avail_hist_fields(n)%vname(1:6) == 'albice') then
!             do j = jlo, jhi
!             do i = ilo, ihi
!                if (tmask(i,j,iblk)) then
!                   ravgctz = c0
!                   if (albcnt(i,j,iblk,ns) > puny) &
!                       ravgctz = c1/albcnt(i,j,iblk,ns)
!                   if (f_albice (1:1) /= 'x' .and. n_albice(ns) /= 0) &
!                      a2D(i,j,n_albice(ns),iblk) = &
!                      a2D(i,j,n_albice(ns),iblk)*avgct(ns)*ravgctz
!                   if (f_albsno (1:1) /= 'x' .and. n_albsno(ns) /= 0) &
!                      a2D(i,j,n_albsno(ns),iblk) = &
!                      a2D(i,j,n_albsno(ns),iblk)*avgct(ns)*ravgctz
!                   if (f_albpnd (1:1) /= 'x' .and. n_albpnd(ns) /= 0) &
!                      a2D(i,j,n_albpnd(ns),iblk) = &
!                      a2D(i,j,n_albpnd(ns),iblk)*avgct(ns)*ravgctz
!                endif
!             enddo             ! i
!             enddo             ! j
!             endif
!             if (avail_hist_fields(n)%vname(1:6) == 'albsni') then
!             do j = jlo, jhi
!             do i = ilo, ihi
!                if (tmask(i,j,iblk)) then
!                   ravgctz = c0
!                   if (albcnt(i,j,iblk,ns) > puny) &
!                       ravgctz = c1/albcnt(i,j,iblk,ns)
!                   if (f_albsni (1:1) /= 'x' .and. n_albsni(ns) /= 0) &
!                      a2D(i,j,n_albsni(ns),iblk) = &
!                      a2D(i,j,n_albsni(ns),iblk)*avgct(ns)*ravgctz
!                endif
!             enddo             ! i
!             enddo             ! j
!             endif
!             if (avail_hist_fields(n)%vname(1:8) == 'alvdr_ai') then
!             do j = jlo, jhi
!             do i = ilo, ihi
!                if (tmask(i,j,iblk)) then
!                   ravgctz = c0
!                   if (albcnt(i,j,iblk,ns) > puny) &
!                       ravgctz = c1/albcnt(i,j,iblk,ns)
!                   if (f_alvdr_ai (1:1) /= 'x' .and. n_alvdr_ai(ns) /= 0) &
!                      a2D(i,j,n_alvdr_ai(ns),iblk) = &
!                      a2D(i,j,n_alvdr_ai(ns),iblk)*avgct(ns)*ravgctz
!                   if (f_alvdf_ai (1:1) /= 'x' .and. n_alvdf_ai(ns) /= 0) &
!                      a2D(i,j,n_alvdf_ai(ns),iblk) = &
!                      a2D(i,j,n_alvdf_ai(ns),iblk)*avgct(ns)*ravgctz
!                   if (f_alidr_ai (1:1) /= 'x' .and. n_alidr_ai(ns) /= 0) &
!                      a2D(i,j,n_alidr_ai(ns),iblk) = &
!                      a2D(i,j,n_alidr_ai(ns),iblk)*avgct(ns)*ravgctz
!                   if (f_alidf_ai (1:1) /= 'x' .and. n_alidf_ai(ns) /= 0) &
!                      a2D(i,j,n_alidf_ai(ns),iblk) = &
!                      a2D(i,j,n_alidf_ai(ns),iblk)*avgct(ns)*ravgctz
!                endif
!             enddo             ! i
!             enddo             ! j
!             endif

! snwcnt averaging is not working correctly
! for now, these history fields will have zeroes includes in the averages
!              if (avail_hist_fields(n)%vname(1:8) == 'rhos_cmp') then
!              do j = jlo, jhi
!              do i = ilo, ihi
!                 if (tmask(i,j,iblk)) then
!                    ravgctz = c0
!                    if (snwcnt(i,j,iblk,ns) > puny) &
!                        ravgctz = c1/snwcnt(i,j,iblk,ns)
!                    if (f_rhos_cmp (1:1) /= 'x' .and. n_rhos_cmp(ns) /= 0) &
!                       a2D(i,j,n_rhos_cmp(ns),iblk) = &
!                       a2D(i,j,n_rhos_cmp(ns),iblk)*avgct(ns)*ravgctz
!                 endif
!              enddo             ! i
!              enddo             ! j
!              endif
!              if (avail_hist_fields(n)%vname(1:8) == 'rhos_cnt') then
!              do j = jlo, jhi
!              do i = ilo, ihi
!                 if (tmask(i,j,iblk)) then
!                    ravgctz = c0
!                    if (snwcnt(i,j,iblk,ns) > puny) &
!                        ravgctz = c1/snwcnt(i,j,iblk,ns)
!                    if (f_rhos_cnt (1:1) /= 'x' .and. n_rhos_cnt(ns) /= 0) &
!                       a2D(i,j,n_rhos_cnt(ns),iblk) = &
!                       a2D(i,j,n_rhos_cnt(ns),iblk)*avgct(ns)*ravgctz
!                 endif
!              enddo             ! i
!              enddo             ! j
!              endif

           enddo                ! n

           do n = 1, num_avail_hist_fields_3Dc
              nn = n2D + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then

                 if (trim(avail_hist_fields(nn)%avg_ice_present) /= 'none') then
                    do k = 1, ncat_hist
                    do j = jlo, jhi
                    do i = ilo, ihi
                       if (.not. tmask(i,j,iblk)) then ! mask out land points
                          a3Dc(i,j,k,n,iblk) = spval_dbl
                       else                            ! convert units
                          a3Dc(i,j,k,n,iblk) = avail_hist_fields(nn)%cona*a3Dc(i,j,k,n,iblk) &
                                         * ravgipn(i,j,k) + avail_hist_fields(nn)%conb
                       endif
                    enddo             ! i
                    enddo             ! j
                    enddo             ! k
                 else
                    do k = 1, ncat_hist
                    do j = jlo, jhi
                    do i = ilo, ihi
                       if (.not. tmask(i,j,iblk)) then ! mask out land points
                          a3Dc(i,j,k,n,iblk) = spval_dbl
                       else                            ! convert units
                          a3Dc(i,j,k,n,iblk) = avail_hist_fields(nn)%cona*a3Dc(i,j,k,n,iblk) &
                                         * ravgct + avail_hist_fields(nn)%conb
                       endif
                    enddo             ! i
                    enddo             ! j
                    enddo             ! k
                 endif

              endif

           enddo                ! n

           do n = 1, num_avail_hist_fields_3Dz
              nn = n3Dccum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then

              do k = 1, nzilyr
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a3Dz(i,j,k,n,iblk) = spval_dbl
                 else                            ! convert units
                    a3Dz(i,j,k,n,iblk) = avail_hist_fields(nn)%cona*a3Dz(i,j,k,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! k
              endif
           enddo                ! n

           do n = 1, num_avail_hist_fields_3Db
              nn = n3Dzcum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then
              do k = 1, nzblyr
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a3Db(i,j,k,n,iblk) = spval_dbl
                 else                            ! convert units
                    a3Db(i,j,k,n,iblk) = avail_hist_fields(nn)%cona*a3Db(i,j,k,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! k
              endif
           enddo                ! n

           do n = 1, num_avail_hist_fields_3Da
              nn = n3Dbcum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then
              do k = 1, nzalyr
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a3Da(i,j,k,n,iblk) = spval_dbl
                 else                            ! convert units
                    a3Da(i,j,k,n,iblk) = avail_hist_fields(nn)%cona*a3Da(i,j,k,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! k
              endif
           enddo                ! n

           do n = 1, num_avail_hist_fields_3Df
              nn = n3Dacum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then
              do k = 1, nfsd
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a3Df(i,j,k,n,iblk) = spval_dbl
                 else                            ! convert units
                    a3Df(i,j,k,n,iblk) = avail_hist_fields(nn)%cona*a3Df(i,j,k,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! k
              endif
           enddo                ! n

           do n = 1, num_avail_hist_fields_4Di
              nn = n3Dfcum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then
              do k = 1, nzilyr
              do ic = 1, ncat_hist
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a4Di(i,j,k,ic,n,iblk) = spval_dbl
                 else                            ! convert units
                    a4Di(i,j,k,ic,n,iblk) = avail_hist_fields(nn)%cona*a4Di(i,j,k,ic,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! ic
              enddo             ! k
              endif
           enddo                ! n

           do n = 1, num_avail_hist_fields_4Ds
              nn = n4Dicum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then
              do k = 1, nzslyr
              do ic = 1, ncat_hist
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a4Ds(i,j,k,ic,n,iblk) = spval_dbl
                 else                            ! convert units
                    a4Ds(i,j,k,ic,n,iblk) = avail_hist_fields(nn)%cona*a4Ds(i,j,k,ic,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! ic
              enddo             ! k
              endif
           enddo                ! n

           do n = 1, num_avail_hist_fields_4Df
              nn = n4Dscum + n
              if (avail_hist_fields(nn)%vhistfreq == histfreq_unit(ns)) then
              do k = 1, nfsd
              do ic = 1, ncat_hist
              do j = jlo, jhi
              do i = ilo, ihi
                 if (.not. tmask(i,j,iblk)) then ! mask out land points
                    a4Df(i,j,k,ic,n,iblk) = spval_dbl
                 else                            ! convert units
                    a4Df(i,j,k,ic,n,iblk) = avail_hist_fields(nn)%cona*a4Df(i,j,k,ic,n,iblk) &
                                   * ravgct + avail_hist_fields(nn)%conb
                 endif
              enddo             ! i
              enddo             ! j
              enddo             ! ic
              enddo             ! k
              endif
           enddo                ! n

      !---------------------------------------------------------------
      ! snapshots
      !---------------------------------------------------------------

            ! compute sig1 and sig2
            select case (grid_ice)
            case('B')
               call principal_stress (nx_block,  ny_block,  &
                                      stressp_1 (:,:,iblk), &
                                      stressm_1 (:,:,iblk), &
                                      stress12_1(:,:,iblk), &
                                      strength  (:,:,iblk), &
                                      sig1      (:,:,iblk), &
                                      sig2      (:,:,iblk), &
                                      sigP      (:,:,iblk))
            case('CD','C')
               call principal_stress (nx_block,  ny_block,  &
                                      stresspT  (:,:,iblk), &
                                      stressmT  (:,:,iblk), &
                                      stress12T (:,:,iblk), &
                                      strength  (:,:,iblk), &
                                      sig1      (:,:,iblk), &
                                      sig2      (:,:,iblk), &
                                      sigP      (:,:,iblk))
            end select

           do j = jlo, jhi
           do i = ilo, ihi
              if (.not. tmask(i,j,iblk)) then ! mask out land points
                 if (n_divu     (ns) /= 0) a2D(i,j,n_divu(ns),     iblk) = spval_dbl
                 if (n_shear    (ns) /= 0) a2D(i,j,n_shear(ns),    iblk) = spval_dbl
                 if (n_vort     (ns) /= 0) a2D(i,j,n_vort(ns),     iblk) = spval_dbl
                 if (n_sig1     (ns) /= 0) a2D(i,j,n_sig1(ns),     iblk) = spval_dbl
                 if (n_sig2     (ns) /= 0) a2D(i,j,n_sig2(ns),     iblk) = spval_dbl
                 if (n_sigP     (ns) /= 0) a2D(i,j,n_sigP(ns),     iblk) = spval_dbl
                 if (n_sistressave(ns) /= 0) a2D(i,j,n_sistressave(ns),iblk) = spval_dbl
                 if (n_sistressmax(ns) /= 0) a2D(i,j,n_sistressmax(ns),iblk) = spval_dbl
                 if (n_sidivvel(ns) /= 0)    a2D(i,j,n_sidivvel(ns),iblk)    = spval_dbl
                 if (n_sishearvel(ns) /= 0)  a2D(i,j,n_sishearvel(ns),iblk)  = spval_dbl
                 if (n_mlt_onset(ns) /= 0) a2D(i,j,n_mlt_onset(ns),iblk) = spval_dbl
                 if (n_frz_onset(ns) /= 0) a2D(i,j,n_frz_onset(ns),iblk) = spval_dbl
                 if (n_hisnap   (ns) /= 0) a2D(i,j,n_hisnap(ns),   iblk) = spval_dbl
                 if (n_aisnap   (ns) /= 0) a2D(i,j,n_aisnap(ns),   iblk) = spval_dbl
                 if (n_trsig    (ns) /= 0) a2D(i,j,n_trsig(ns),    iblk) = spval_dbl
                 if (n_iage     (ns) /= 0) a2D(i,j,n_iage(ns),     iblk) = spval_dbl
                 if (n_FY       (ns) /= 0) a2D(i,j,n_FY(ns),       iblk) = spval_dbl

                 if (n_a11      (ns) /= 0) a2D(i,j,n_a11(ns),      iblk) = spval_dbl
                 if (n_a12      (ns) /= 0) a2D(i,j,n_a12(ns),      iblk) = spval_dbl
                 if (n_e11      (ns) /= 0) a2D(i,j,n_e11(ns),      iblk) = spval_dbl
                 if (n_e12      (ns) /= 0) a2D(i,j,n_e12(ns),      iblk) = spval_dbl
                 if (n_e22      (ns) /= 0) a2D(i,j,n_e22(ns),      iblk) = spval_dbl
                 if (n_s11      (ns) /= 0) a2D(i,j,n_s11(ns),      iblk) = spval_dbl
                 if (n_s12      (ns) /= 0) a2D(i,j,n_s12(ns),      iblk) = spval_dbl
                 if (n_s22      (ns) /= 0) a2D(i,j,n_s22(ns),      iblk) = spval_dbl
                 if (n_yieldstress11 (ns) /= 0) a2D(i,j,n_yieldstress11(ns),iblk) = spval_dbl
                 if (n_yieldstress12 (ns) /= 0) a2D(i,j,n_yieldstress12(ns),iblk) = spval_dbl
                 if (n_yieldstress22 (ns) /= 0) a2D(i,j,n_yieldstress22(ns),iblk) = spval_dbl
              else
                 if (n_divu     (ns) /= 0) a2D(i,j,n_divu(ns),iblk)      = &
                       divu (i,j,iblk)*avail_hist_fields(n_divu(ns))%cona
                 if (n_shear    (ns) /= 0) a2D(i,j,n_shear(ns),iblk)     = &
                       shear(i,j,iblk)*avail_hist_fields(n_shear(ns))%cona
                 if (n_vort     (ns) /= 0) a2D(i,j,n_vort(ns),iblk)      = &
                       vort(i,j,iblk)*avail_hist_fields(n_vort(ns))%cona
                 if (n_sig1     (ns) /= 0) a2D(i,j,n_sig1(ns),iblk)      = &
                       sig1 (i,j,iblk)*avail_hist_fields(n_sig1(ns))%cona
                 if (n_sig2     (ns) /= 0) a2D(i,j,n_sig2(ns),iblk)      = &
                       sig2 (i,j,iblk)*avail_hist_fields(n_sig2(ns))%cona
                 if (n_sigP     (ns) /= 0) a2D(i,j,n_sigP(ns),iblk)      = &
                       sigP (i,j,iblk)*avail_hist_fields(n_sigP(ns))%cona
                 if (n_sistressave(ns) /= 0) a2D(i,j,n_sistressave(ns),iblk) = &
                       p5*(sig1(i,j,iblk)+sig2(i,j,iblk))*avail_hist_fields(n_sistressave(ns))%cona
                 if (n_sistressmax(ns) /= 0) a2D(i,j,n_sistressmax(ns),iblk) = &
                       p5*(sig1(i,j,iblk)-sig2(i,j,iblk))*avail_hist_fields(n_sistressmax(ns))%cona
                 if (n_sidivvel(ns) /= 0) a2D(i,j,n_sidivvel(ns),iblk) = &
                       divu (i,j,iblk)*avail_hist_fields(n_sidivvel(ns))%cona
                 if (n_sishearvel(ns) /= 0) a2D(i,j,n_sishearvel(ns),iblk) = &
                       shear (i,j,iblk)*avail_hist_fields(n_sishearvel(ns))%cona
                 if (n_mlt_onset(ns) /= 0) a2D(i,j,n_mlt_onset(ns),iblk) = &
                       mlt_onset(i,j,iblk)
                 if (n_frz_onset(ns) /= 0) a2D(i,j,n_frz_onset(ns),iblk) = &
                       frz_onset(i,j,iblk)
                 if (n_hisnap   (ns) /= 0) a2D(i,j,n_hisnap(ns),iblk)    = &
                       vice(i,j,iblk)
                 if (n_aisnap   (ns) /= 0) a2D(i,j,n_aisnap(ns),iblk)    = &
                       aice(i,j,iblk)

                 if (kdyn == 2) then  ! for EAP dynamics different time of output
                    if (n_trsig    (ns) /= 0) a2D(i,j,n_trsig(ns),iblk ) = &
                                        strength(i,j,iblk)
                 else
                    if (n_trsig    (ns) /= 0) a2D(i,j,n_trsig(ns),iblk ) = &
                                       p25*(stressp_1(i,j,iblk) &
                                          + stressp_2(i,j,iblk) &
                                          + stressp_3(i,j,iblk) &
                                          + stressp_4(i,j,iblk))
                 endif

                 if (n_iage     (ns) /= 0) a2D(i,j,n_iage(ns),iblk)    = &
                       trcr(i,j,nt_iage,iblk)*avail_hist_fields(n_iage(ns))%cona
                 if (n_FY       (ns) /= 0) a2D(i,j,n_FY(ns),iblk)      = &
                       trcr(i,j,nt_FY,iblk)*avail_hist_fields(n_FY(ns))%cona

                 if (n_a11     (ns) /= 0) a2D(i,j,n_a11(ns),iblk)      = &
                       a11 (i,j,iblk)*avail_hist_fields(n_a11(ns))%cona
                 if (n_a12     (ns) /= 0) a2D(i,j,n_a12(ns),iblk)      = &
                       a12 (i,j,iblk)*avail_hist_fields(n_a12(ns))%cona
                 if (n_e11     (ns) /= 0) a2D(i,j,n_e11(ns),iblk)      = &
                       e11 (i,j,iblk)*avail_hist_fields(n_e11(ns))%cona
                 if (n_e12     (ns) /= 0) a2D(i,j,n_e12(ns),iblk)      = &
                       e12 (i,j,iblk)*avail_hist_fields(n_e12(ns))%cona
                 if (n_e22     (ns) /= 0) a2D(i,j,n_e22(ns),iblk)      = &
                       e22 (i,j,iblk)*avail_hist_fields(n_e22(ns))%cona
                 if (n_s11     (ns) /= 0) a2D(i,j,n_s11(ns),iblk)      = &
                       s11 (i,j,iblk)*avail_hist_fields(n_s11(ns))%cona
                 if (n_s12     (ns) /= 0) a2D(i,j,n_s12(ns),iblk)      = &
                       s12 (i,j,iblk)*avail_hist_fields(n_s12(ns))%cona
                 if (n_s22     (ns) /= 0) a2D(i,j,n_s22(ns),iblk)      = &
                       s22 (i,j,iblk)*avail_hist_fields(n_s22(ns))%cona
                 if (n_yieldstress11     (ns) /= 0) a2D(i,j,n_yieldstress11(ns),iblk)      = &
                       yieldstress11 (i,j,iblk)*avail_hist_fields(n_yieldstress11(ns))%cona
                 if (n_yieldstress12     (ns) /= 0) a2D(i,j,n_yieldstress12(ns),iblk)      = &
                       yieldstress12 (i,j,iblk)*avail_hist_fields(n_yieldstress12(ns))%cona
                 if (n_yieldstress22     (ns) /= 0) a2D(i,j,n_yieldstress22(ns),iblk)      = &
                       yieldstress22 (i,j,iblk)*avail_hist_fields(n_yieldstress22(ns))%cona
              endif
           enddo                ! i
           enddo                ! j

        enddo                   ! iblk
        !$OMP END PARALLEL DO

        timedbl = timesecs/secday
        time_end(ns) = real(timedbl,kind=real_kind)

      !---------------------------------------------------------------
      ! write file
      !---------------------------------------------------------------

        call ice_timer_start(timer_readwrite)  ! reading/writing
        call ice_write_hist (ns)
        call ice_timer_stop(timer_readwrite)  ! reading/writing

      !---------------------------------------------------------------
      ! reset to zero
      !------------------------------------------------------------
        if (write_ic) then
           if (allocated(a2D))  a2D (:,:,:,:)     = c0
           if (allocated(a3Dc)) a3Dc(:,:,:,:,:)   = c0
           if (allocated(a3Dz)) a3Dz(:,:,:,:,:)   = c0
           if (allocated(a3Db)) a3Db(:,:,:,:,:)   = c0
           if (allocated(a3Da)) a3Da(:,:,:,:,:)   = c0
           if (allocated(a3Df)) a3Df(:,:,:,:,:)   = c0
           if (allocated(a4Di)) a4Di(:,:,:,:,:,:) = c0
           if (allocated(a4Ds)) a4Ds(:,:,:,:,:,:) = c0
           if (allocated(a4Df)) a4Df(:,:,:,:,:,:) = c0
           avgct(:) = c0
           albcnt(:,:,:,:) = c0
           snwcnt(:,:,:,:) = c0
           write_ic = .false.        ! write initial condition once at most
        else
           avgct(ns) = c0
           albcnt(:,:,:,ns) = c0
           snwcnt(:,:,:,ns) = c0
        endif
!        if (write_history(ns)) albcnt(:,:,:,ns) = c0

        do n = 1,n2D
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a2D (:,:,n,:     ) = c0
        enddo
        do n = n2D + 1, n3Dccum
           nn = n - n2D
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a3Dc(:,:,:,nn,:  ) = c0
        enddo
        do n = n3Dccum + 1, n3Dzcum
           nn = n - n3Dccum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a3Dz(:,:,:,nn,:  ) = c0
        enddo
        do n = n3Dzcum + 1, n3Dbcum
           nn = n - n3Dzcum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a3Db(:,:,:,nn,:  ) = c0
        enddo
        do n = n3Dbcum + 1, n3Dacum
           nn = n - n3Dbcum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a3Da(:,:,:,nn,:  ) = c0
        enddo
        do n = n3Dacum + 1, n3Dfcum
           nn = n - n3Dacum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a3Df(:,:,:,nn,:  ) = c0
        enddo
        do n = n3Dfcum + 1, n4Dicum
           nn = n - n3Dfcum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a4Di(:,:,:,:,nn,:) = c0
        enddo
        do n = n4Dicum + 1, n4Dscum
           nn = n - n4Dicum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a4Ds(:,:,:,:,nn,:) = c0
        enddo
        do n = n4Dscum + 1, n4Dfcum
           nn = n - n4Dscum
           if (avail_hist_fields(n)%vhistfreq == histfreq_unit(ns)) a4Df(:,:,:,:,nn,:) = c0
        enddo

      endif  ! write_history or write_ic

      ! Turn off one-time grid output file
      if (histfreq_unit(ns) == 'g') then
         histfreq_unit(ns) = 'x'
         nstreams = nstreams - 1
      endif

      enddo  ! nstreams

      !$OMP PARALLEL DO PRIVATE(iblk,i,j,ilo,ihi,jlo,jhi,this_block)
      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi

         if (new_year) then
            do j=jlo,jhi
            do i=ilo,ihi
               ! reset NH Jan 1
               if (lmask_n(i,j,iblk)) mlt_onset(i,j,iblk) = c0
               ! reset SH Jan 1
               if (lmask_s(i,j,iblk)) frz_onset(i,j,iblk) = c0
            enddo
            enddo
         endif                  ! new_year

         if ( (mmonth .eq. 7) .and. new_month ) then
            do j=jlo,jhi
            do i=ilo,ihi
               ! reset SH Jul 1
               if (lmask_s(i,j,iblk)) mlt_onset(i,j,iblk) = c0
               ! reset NH Jul 1
               if (lmask_n(i,j,iblk)) frz_onset(i,j,iblk) = c0
            enddo
            enddo
         endif                  ! 1st of July
      enddo                     ! iblk
      !$OMP END PARALLEL DO

      !---------------------------------------------------------------
      ! write history restarts
      !---------------------------------------------------------------

      if (write_histrest .and. write_restart == 1) then
        ! turn on histrest features
        write_histrest_now = .true.

        ! write history restarts
        call ice_timer_start(timer_readwrite)  ! reading/writing
        do ns = 1, nstrm
           ! only write avg history file when something has accumulated
           if (hist_avg(ns) .and. avgct(ns)>0) then
              call ice_write_hist (ns)
           endif
        enddo
        call ice_timer_stop(timer_readwrite)  ! reading/writing

        ! turn off histrest features
        write_histrest_now = .false.
      endif

      end subroutine accum_hist

!=======================================================================

      end module ice_history

!=======================================================================
