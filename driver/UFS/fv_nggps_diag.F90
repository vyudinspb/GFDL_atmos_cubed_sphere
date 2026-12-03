
!***********************************************************************
!*                   GNU Lesser General Public License
!*
!* This file is part of the FV3 dynamical core.
!*
!* The FV3 dynamical core is free software: you can redistribute it
!* and/or modify it under the terms of the
!* GNU Lesser General Public License as published by the
!* Free Software Foundation, either version 3 of the License, or
!* (at your option) any later version.
!*
!* The FV3 dynamical core is distributed in the hope that it will be
!* useful, but WITHOUT ANYWARRANTY; without even the implied warranty
!* of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!* See the GNU General Public License for more details.
!*
!* You should have received a copy of the GNU Lesser General Public
!* License along with the FV3 dynamical core.
!* If not, see <http://www.gnu.org/licenses/>.
!***********************************************************************

!>@brief The module 'fv_nggps_diags' computes output diagnostics entirely
!! on 3D pressure levels
!>@details The module is designed for applications that process the full
!!3D fields through the NCEP post-processor.

module fv_nggps_diags_mod

! <table>
! <tr>
!     <th>Module Name</th>
!     <th>Functions Included</th>
!   </tr>
!   <tr>
!     <td>constants_mod</td>
!     <td>kappa, grav, rdgas</td>
!   </tr>
!   <tr>
!     <td>diag_manager_mod</td>
!     <td>register_diag_field, send_data</td>
!   </tr>
!   <tr>
!     <td>field_manager_mod</td>
!     <td>MODEL_ATMOS</td>
!   </tr>
!   <tr>
!     <td>fv_arrays_mod</td>
!     <td>fv_atmos_type</td>
!   </tr>
!   <tr>
!     <td>fv_diagnostics_mod</td>
!     <td>range_check</td>
!   </tr>
!   <tr>
!     <td>mpp_mod</td>
!     <td>mpp_pe, mpp_root_pe</td>
!   </tr>
!   <tr>
!     <td>tracer_manager_mod</td>
!     <td>get_tracer_names, get_number_tracers, get_tracer_index</td>
!   </tr>
! </table>

 use mpp_mod,            only: mpp_pe, mpp_root_pe,FATAL,mpp_error, input_nml_file, stdlog
#ifdef OVERLOAD_R4
 use constantsR4_mod,    only: grav, rdgas
#else
 use constants_mod,      only: grav, rdgas
#endif
 use time_manager_mod,   only: time_type, get_time
 use diag_manager_mod,   only: register_diag_field, send_data
 use diag_axis_mod,      only: get_axis_global_length, get_diag_axis, get_diag_axis_name
 use diag_data_mod,      only: output_fields, max_output_fields
 use diag_util_mod,      only: find_input_field
 use tracer_manager_mod, only: get_tracer_names, get_number_tracers, get_tracer_index
 use field_manager_mod,  only: MODEL_ATMOS
 use fv_diagnostics_mod, only: range_check, dbzcalc,max_vv,get_vorticity, &
                               max_uh,max_vorticity,bunkers_vector,       &
                               helicity_relative_CAPS,max_vorticity_hy1, fv_time
 use fv_arrays_mod,      only: fv_atmos_type
 use module_diag_hailcast, only: do_hailcast, id_hailcast_dhail,         &
                                 id_hailcast_dhail1, id_hailcast_dhail2, &
                                 id_hailcast_dhail3, id_hailcast_dhail4, id_hailcast_dhail5, &
                                 id_hailcast_wdur, id_hailcast_wup_mask, &
                                 hailcast_dhail1, hailcast_dhail1_max,   &
                                 hailcast_dhail2, hailcast_dhail2_max,   &
                                 hailcast_dhail3, hailcast_dhail3_max,   &
                                 hailcast_dhail4, hailcast_dhail4_max,   &
                                 hailcast_dhail5, hailcast_dhail5_max,   &
                                 hailcast_wdur, hailcast_wup_mask, hailcast_dhail_max, &
                                 kstt_hc, kend_hc,                       &
                                 kstt_hc1,kstt_hc2,kstt_hc3,kstt_hc4,kstt_hc5, &
                                 kend_hc1,kend_hc2,kend_hc3,kend_hc4,kend_hc5, &
                                 kstt_hcd, kend_hcd, kstt_hcm, kend_hcm,       &
                                 hailcast_init, hailcast_compute
 use fms_mod,            only: check_nml_error
 use mpp_domains_mod,    only: domain1d, domainUG
#ifdef MULTI_GASES
 use multi_gases_mod,  only:  virq
#endif

 use fv_mp_mod,        only: is_master

 implicit none
 private

 real, parameter:: missing_value = 9.99e20
 real, parameter:: stndrd_atmos_ps = 101325.
 real, parameter:: stndrd_atmos_lapse = 0.0065

 logical master
 integer :: id_ua, id_va, id_pt, id_delp, id_pfhy, id_pfnh
 integer :: id_w, id_delz, id_diss, id_ps, id_hs, id_dbz, id_omga
 
! ufswam_swa: 
 integer :: id_dens, id_zhyd, id_dhyd 
 integer :: kstt_dens, kstt_dhyd, kstt_zhyd, kend_dens, kend_dhyd, kend_zhyd
  
 integer :: kstt_ua, kstt_va, kstt_pt, kstt_delp, kstt_pfhy
 integer :: kstt_pfnh, kstt_w, kstt_delz, kstt_diss, kstt_ps,kstt_hs
 integer :: kend_ua, kend_va, kend_pt, kend_delp, kend_pfhy
 integer :: kend_pfnh, kend_w, kend_delz, kend_diss, kend_ps,kend_hs
 integer :: kstt_dbz, kend_dbz, kstt_omga, kend_omga
 integer :: kstt_windvect, kend_windvect
 integer :: kstt_o3_ave, kend_o3_ave, kstt_pm25_ave, kend_pm25_ave
 integer :: kstt_no_ave, kend_no_ave, kstt_no2_ave, kend_no2_ave
 
!
! UFSWAM-2026 Tidal diagnostics (24-hr, 12-hr, 8-hr modes + daily mean)
! 
 integer :: id_ps24s,  id_ps24c, id_ps12s,  id_ps12c, id_ps08s,  id_ps08c
 integer :: id_psav 
 integer :: kstt_ps24s, kstt_ps24c, kstt_ps12s, kstt_ps12c, kstt_ps08s, kstt_ps08c
 integer :: kstt_psav
 
 integer :: kend_ps24s, kend_ps24c, kend_ps12s, kend_ps12c, kend_ps08s, kend_ps08c
 integer :: kend_psav 
   
 integer :: id_t24s,  id_t24c, id_t12s,  id_t12c, id_t08s,  id_t08c 
 integer :: id_tav 
 integer :: kstt_t24s,  kstt_t24c, kstt_t12s,  kstt_t12c, kstt_t08s,  kstt_t08c 
 integer :: kstt_tav 
 integer :: kend_t24s,  kend_t24c, kend_t12s,  kend_t12c, kend_t08s,  kend_t08c 
 integer :: kend_tav 
 
 integer :: id_v24s,  id_v24c, id_v12s,  id_v12c, id_v08s,  id_v08c
 integer :: id_vav  
 integer :: kstt_v24s,  kstt_v24c, kstt_v12s,  kstt_v12c, kstt_v08s,  kstt_v08c 
 integer :: kstt_vav 
 integer :: kend_v24s,  kend_v24c, kend_v12s,  kend_v12c, kend_v08s,  kend_v08c 
 integer :: kend_vav  
 
 integer :: id_u24s,  id_u24c, id_u12s,  id_u12c, id_u08s,  id_u08c
 integer :: id_uav
 integer :: kstt_u24s,  kstt_u24c, kstt_u12s,  kstt_u12c, kstt_u08s,  kstt_u08c 
 integer :: kstt_uav 
 integer :: kend_u24s,  kend_u24c, kend_u12s,  kend_u12c, kend_u08s,  kend_u08c 
 integer :: kend_uav 
 
 integer :: id_w24s,  id_w24c, id_w12s,  id_w12c, id_w08s,  id_w08c   
 integer :: id_wav 
 integer :: kstt_w24s,  kstt_w24c, kstt_w12s,  kstt_w12c, kstt_w08s,  kstt_w08c 
 integer :: kstt_wav 
 integer :: kend_w24s,  kend_w24c, kend_w12s,  kend_w12c, kend_w08s,  kend_w08c 
 integer :: kend_wav   
!------------------------------ tides PS, T, U, V, W 
  
 integer :: id_wmaxup,id_wmaxdn,kstt_wup, kend_wup,kstt_wdn,kend_wdn
 integer :: id_uhmax03,id_uhmin03,id_uhmax25,id_uhmin25,id_maxvort01
 integer :: id_maxvorthy1,kstt_maxvorthy1,kstt_maxvort01,id_ustm
 integer :: id_o3_ave,id_pm25_ave,id_no_ave,id_no2_ave
 integer :: kend_maxvorthy1,kend_maxvort01,id_vstm,id_srh01,id_srh03
 integer :: kstt_uhmax03,kstt_uhmin03,kend_uhmax03,kend_uhmin03
 integer :: kstt_uhmax25,kstt_uhmin25,kend_uhmax25,kend_uhmin25
 integer :: kstt_ustm,kstt_vstm,kend_ustm,kend_vstm,kstt_srh01
 integer :: kstt_srh03,kend_srh01,kend_srh03
 integer :: id_maxvort02,kstt_maxvort02,kend_maxvort02
 integer :: isco, ieco, jsco, jeco, npzo, ncnsto
 integer :: isdo, iedo, jsdo, jedo
 integer :: nlevs
 logical :: hydrostatico
 integer, allocatable :: id_tracer(:), all_axes(:)
 integer, allocatable :: kstt_tracer(:), kend_tracer(:)
 real,    allocatable :: ak(:), bk(:)
 character(20),allocatable :: axis_name(:),axis_name_vert(:)

 logical :: module_is_initialized=.false.
 logical :: use_wrtgridcomp_output=.false.
 integer :: sphum, liq_wat, ice_wat       !< GFDL physics
 integer :: rainwat, snowwat, graupel
 real :: vrange(2), wrange(2), trange(2), psrange(2), urange(2)
 real :: skrange(2) = (/ -10000000.0,  10000000.0 /)  !< dissipation estimate for SKEB

! file name
 character(len=64) :: file_name = 'gfs_dyn'
 INTEGER :: istatus

! tracers
 character(len=128)   :: tname
 character(len=256)   :: tlongname, tunits

! wrtout buffer
 real(4), dimension(:,:,:), allocatable, target   :: buffer_dyn
 real(4), dimension(:,:,:,:), allocatable, target :: windvect
 real(4), dimension(:,:), allocatable, target     :: psurf
 real, dimension(:,:), allocatable                :: lon, lat
 real, dimension(:,:),allocatable :: up2,dn2,uhmax03,uhmin03
 real, dimension(:,:),allocatable :: uhmax25,uhmin25,maxvort01
 real, dimension(:,:),allocatable :: maxvorthy1,maxvort02
 real, dimension(:,:,:),allocatable :: o3_ave,pm25_ave,no_ave,no2_ave
 
! UFSWAM write-out buffer-daily mean and tides 

 real, dimension(:,:,:),allocatable :: udaily, vdaily, tdaily, wdaily
 real, dimension(:,:)  ,allocatable :: psdaily
 
 real, dimension(:,:,:),allocatable :: u24s, u24c, u12s, u12c, u08s, u08c 
 real, dimension(:,:,:),allocatable :: v24s, v24c, v12s, v12c, v08s, v08c
 real, dimension(:,:,:),allocatable :: w24s, w24c, w12s, w12c, w08s, w08c 
 real, dimension(:,:,:),allocatable :: t24s, t24c, t12s, t12c, t08s, t08c 
 real, dimension(:,:), allocatable ::  p24s, p24c, p12s, p12c, p08s, p08c  
 

 public :: fv_nggps_diag_init, fv_nggps_diag, fv_nggps_tavg
#ifdef use_WRTCOMP
 public :: fv_dyn_bundle_setup
#endif

contains

 subroutine fv_nggps_diag_init(Atm, axes, Time)
    type(fv_atmos_type), intent(inout), target :: Atm(:)
    integer, intent(in)         :: axes(4)
    type(time_type), intent(in) :: Time
    integer :: n, i, j, nz

    namelist /fv_diagnostics_nml/ do_hailcast
    integer :: ios, ierr
    integer :: unit

    !namelist file for hailcast

    ! Read Main namelist
    read (input_nml_file,fv_diagnostics_nml,iostat=ios)
    ierr = check_nml_error(ios,'fv_diagnostics_nml')

    unit = stdlog()
    write(unit, nml=fv_diagnostics_nml)
    !end hailcast nml

    n = 1
    ncnsto = Atm(1)%ncnst
    npzo   = Atm(1)%npz
    isco = Atm(n)%bd%isc; ieco = Atm(n)%bd%iec
    jsco = Atm(n)%bd%jsc; jeco = Atm(n)%bd%jec
    isdo = Atm(n)%bd%isd; iedo = Atm(n)%bd%ied
    jsdo = Atm(n)%bd%jsd; jedo = Atm(n)%bd%jed
    hydrostatico = Atm(n)%flagstruct%hydrostatic

    sphum   = get_tracer_index (MODEL_ATMOS, 'sphum')
    liq_wat = get_tracer_index (MODEL_ATMOS, 'liq_wat')
    ice_wat = get_tracer_index (MODEL_ATMOS, 'ice_wat')

    rainwat = get_tracer_index (MODEL_ATMOS, 'rainwat')
    snowwat = get_tracer_index (MODEL_ATMOS, 'snowwat')
    graupel = get_tracer_index (MODEL_ATMOS, 'graupel')

!--------------------------------------------------------------
! Register main prognostic fields: ps, (u,v), t, omega (dp/dt)
!--------------------------------------------------------------
    allocate(id_tracer(ncnsto))
    allocate(kstt_tracer(ncnsto), kend_tracer(ncnsto))
    id_tracer(:) = 0
    kstt_tracer(:) = 0
    kend_tracer(:) = 0

    if ( Atm(n)%flagstruct%molecular_diffusion.or.Atm(n)%flagstruct%ufswam_med) then
         vrange = (/ -3000.,  3000. /)  !< winds for wam
         wrange = (/ -500.,  500. /)  !< vertical wind for ufswam
         trange = (/  80., 4000. /)  !< temperature for ufswam
	 psrange = (/ -1000., 110000./)
	 urange = (/ -900., 900./)	 	 
    else
         vrange = (/ -330.,  330. /)  !< winds
         wrange = (/ -100.,  100. /)  !< vertical wind
         trange = (/  100.,  350. /)  !< temperature	 
    endif

    if (Atm(n)%flagstruct%write_3d_diags) then
!-------------------
! A grid winds (lat-lon)
!-------------------
       id_ua = register_diag_field ( trim(file_name), 'ucomp', axes(1:3), Time,        &
            'zonal wind', 'm/sec', missing_value=missing_value, range=vrange )
       if (id_ua>0) then
         kstt_ua = 1; kend_ua = npzo
         nlevs = nlevs + npzo
       endif

       id_va = register_diag_field ( trim(file_name), 'vcomp', axes(1:3), Time,        &
            'meridional wind', 'm/sec', missing_value=missing_value, range=vrange)
       if (id_va>0) then
         kstt_va = nlevs+1; kend_va = nlevs+npzo
         nlevs = nlevs + npzo
       endif

       if(id_ua>0 .and. id_va>0) then
         kstt_windvect = 1;  kend_windvect = npzo
         allocate(windvect(3,isco:ieco,jsco:jeco,npzo))
         windvect = 0.
       endif

       if( Atm(n)%flagstruct%hydrostatic ) then
          id_pfhy = register_diag_field ( trim(file_name), 'pfhy', axes(1:3), Time,        &
               'hydrostatic pressure', 'pa', missing_value=missing_value )
          if (id_pfhy>0) then
             kstt_pfhy = nlevs+1; kend_pfhy = nlevs+npzo
             nlevs = nlevs + npzo
          endif
       else
          id_pfnh = register_diag_field ( trim(file_name), 'pfnh', axes(1:3), Time,        &
               'non-hydrostatic pressure', 'pa', missing_value=missing_value )
          if (id_pfnh>0) then
             kstt_pfnh = nlevs+1; kend_pfnh = nlevs+npzo
             nlevs = nlevs + npzo
          endif
          id_w = register_diag_field ( trim(file_name), 'w', axes(1:3), Time,        &
               'vertical wind', 'm/sec', missing_value=missing_value, range=wrange )
          if (id_w>0) then
             kstt_w = nlevs+1; kend_w = nlevs+npzo
             nlevs = nlevs + npzo
          endif
          id_delz = register_diag_field ( trim(file_name), 'delz', axes(1:3), Time,        &
               'height thickness', 'm', missing_value=missing_value )
          if (id_delz>0) then
             kstt_delz = nlevs+1; kend_delz = nlevs+npzo
             nlevs = nlevs + npzo
          endif
       endif

       id_omga = register_diag_field ( trim(file_name), 'omga', axes(1:3), Time,        &
            'Vertical pressure velocity', 'pa/sec', missing_value=missing_value )
       if (id_omga>0) then
          kstt_omga = nlevs+1; kend_omga = nlevs+npzo
          nlevs = nlevs + npzo
       endif

       id_pt   = register_diag_field ( trim(file_name), 'temp', axes(1:3), Time,       &
            'temperature', 'K', missing_value=missing_value, range=trange )
       if (id_pt>0) then
          kstt_pt = nlevs+1; kend_pt = nlevs+npzo
          nlevs = nlevs + npzo
       endif

       id_delp = register_diag_field ( trim(file_name), 'delp', axes(1:3), Time,        &
            'pressure thickness', 'pa', missing_value=missing_value )
       if (id_delp>0) then
          kstt_delp = nlevs+1; kend_delp = nlevs+npzo
          nlevs = nlevs + npzo
       endif

       !--- diagnostic output for skeb: dissipation estimate
       id_diss = register_diag_field ( trim(file_name), 'diss_est', axes(1:3), Time,    &
            'dissipation estimate', 'none', missing_value=missing_value, range=skrange )
       if (id_delp>0) then
          kstt_diss = nlevs+1; kend_diss = nlevs+npzo
          nlevs = nlevs + npzo
       endif
!

!========================================================================================       
! UFSWAM output for daily means and tidal diagnostics!
!        daily mean  ids and register/allocate diag_fields
!
!========================================================================================    
       id_uav   = register_diag_field ( trim(file_name), 'u_daily', axes(1:3), Time,       &
               'udaily_zwind', 'm/s', missing_value=missing_value, range=vrange )  
	    
       if (id_uav>0) then
         allocate ( udaily(isco:ieco,jsco:jeco,npzo) ) 
         kstt_uav =nlevs+1; kend_uav = nlevs+npzo
         nlevs = nlevs + npzo
       endif          
       id_vav   = register_diag_field ( trim(file_name), 'v_daily', axes(1:3), Time,       &
               'vdaily_mwind', 'm/s', missing_value=missing_value, range=vrange )
	       
       if (id_vav>0) then
         allocate ( vdaily(isco:ieco,jsco:jeco,npzo) )        
         kstt_vav =nlevs+1; kend_vav = nlevs+npzo
         nlevs = nlevs + npzo
       endif
       
       id_wav   = register_diag_field ( trim(file_name), 'w_daily', axes(1:3), Time,       &
               'wdaily_wwind', 'm/s', missing_value=missing_value, range=vrange )	       
       if (id_wav>0) then
         allocate ( wdaily(isco:ieco,jsco:jeco,npzo) )        
         kstt_wav =nlevs+1; kend_wav = nlevs+npzo
         nlevs = nlevs + npzo
       endif
       
       id_tav   = register_diag_field ( trim(file_name), 't_daily', axes(1:3), Time,       &
               'tdaily_temp', 'K', missing_value=missing_value, range=trange ) 
       if (id_tav>0) then
         allocate ( tdaily(isco:ieco,jsco:jeco,npzo) )          
         kstt_tav =nlevs+1; kend_tav = nlevs+npzo
         nlevs = nlevs + npzo
       endif
       	          	       
!
! Tidal ids and register/allocate diag_fields
!=======================================	       
       id_t24s   = register_diag_field ( trim(file_name), 'td_t24s', axes(1:3), Time,       &
               'tide24s_temp', 'K', missing_value=missing_value, range=trange )	  
       if (id_t24s>0) then
         allocate ( t24s(isco:ieco,jsco:jeco,npzo) )       
         kstt_t24s =nlevs+1; kend_t24s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	            
       id_t24c   = register_diag_field ( trim(file_name), 'td_t24c', axes(1:3), Time,       &
               'tide24c_temp', 'K', missing_value=missing_value, range=trange )		       
       if (id_t24c>0) then
         allocate ( t24c(isco:ieco,jsco:jeco,npzo) )            
         kstt_t24c =nlevs+1; kend_t24c = nlevs+npzo
         nlevs = nlevs + npzo
       endif	
       id_t12s   = register_diag_field ( trim(file_name), 'td_t12s', axes(1:3), Time,       &
               'tide12s_temp', 'K', missing_value=missing_value, range=trange )	              
       if (id_t12s>0) then
         allocate ( t12s(isco:ieco,jsco:jeco,npzo) )        
         kstt_t12s =nlevs+1; kend_t12s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       		      
       id_t12c   = register_diag_field ( trim(file_name), 'td_t12c', axes(1:3), Time,       &
               'tide12c_temp', 'K', missing_value=missing_value, range=trange )	
       if (id_t12c>0) then
         allocate ( t12c(isco:ieco,jsco:jeco,npzo) )           
         kstt_t12c =nlevs+1; kend_t12c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
       		       	       
      id_t08s   = register_diag_field ( trim(file_name), 'td_t08s', axes(1:3), Time,       &
               'tide08s_temp', 'K', missing_value=missing_value, range=trange )	
       if (id_t08s>0) then
         allocate ( t08s(isco:ieco,jsco:jeco,npzo) )         
         kstt_t08s =nlevs+1; kend_t08s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	
                     
       id_t08c   = register_diag_field ( trim(file_name), 'td_t08c', axes(1:3), Time,       &
               'tide08c_temp', 'K', missing_value=missing_value, range=trange )	
       if (id_t08c>0) then
         allocate ( t08c(isco:ieco,jsco:jeco,npzo) )          
         kstt_t08c =nlevs+1; kend_t08c = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
	       
!=======================================	       
       id_v24s   = register_diag_field ( trim(file_name), 'td_v24s', axes(1:3), Time,       &
               'tide24s_nswind', 'm/s', missing_value=missing_value, range=vrange )
       if (id_v24s>0) then
         allocate ( v24s(isco:ieco,jsco:jeco,npzo) )        
         kstt_v24s =nlevs+1; kend_v24s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_v24c   = register_diag_field ( trim(file_name), 'td_v24c', axes(1:3), Time,       &
               'tide24c_nswind', 'm/s', missing_value=missing_value, range=vrange )
       if (id_v24c>0) then
         allocate ( v24c(isco:ieco,jsco:jeco,npzo) )           
         kstt_v24c =nlevs+1; kend_v24c = nlevs+npzo
         nlevs = nlevs + npzo
       endif

      id_v12s   = register_diag_field ( trim(file_name), 'td_v12s', axes(1:3), Time,       &
               'tide12s_nswind', 'm/s', missing_value=missing_value, range=vrange )
       if (id_v12s>0) then
         allocate ( v12s(isco:ieco,jsco:jeco,npzo) )        
         kstt_v12s =nlevs+1; kend_v12s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_v12c   = register_diag_field ( trim(file_name), 'td_v12c', axes(1:3), Time,       &
               'tide12c_nswind', 'm/s', missing_value=missing_value, range=vrange )
       if (id_v12c>0) then
         allocate ( v12c(isco:ieco,jsco:jeco,npzo) )           
         kstt_v12c =nlevs+1; kend_v12c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
      id_v08s   = register_diag_field ( trim(file_name), 'td_v08s', axes(1:3), Time,       &
               'tide08s_nswind', 'm/s', missing_value=missing_value, range=vrange )
       if (id_v08s>0) then
         allocate ( v08s(isco:ieco,jsco:jeco,npzo) )        
         kstt_v08s =nlevs+1; kend_v08s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_v08c   = register_diag_field ( trim(file_name), 'td_v08c', axes(1:3), Time,       &
               'tide08c_nswind', 'm/s', missing_value=missing_value, range=vrange )
       if (id_v08c>0) then
         allocate ( v08c(isco:ieco,jsco:jeco,npzo) )           
         kstt_v08c =nlevs+1; kend_v08c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
!=====================================================
       id_w24s   = register_diag_field ( trim(file_name), 'td_w24s', axes(1:3), Time,       &
               'tide24s_wzwind', 'm/s', missing_value=missing_value, range=wrange )
       if (id_w24s>0) then
         allocate ( w24s(isco:ieco,jsco:jeco,npzo) )        
         kstt_w24s =nlevs+1; kend_w24s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_w24c   = register_diag_field ( trim(file_name), 'td_w24c', axes(1:3), Time,       &
               'tide24c_wzwind', 'm/s', missing_value=missing_value, range=wrange )
       if (id_w24c>0) then
         allocate ( w24c(isco:ieco,jsco:jeco,npzo) )           
         kstt_w24c =nlevs+1; kend_w24c = nlevs+npzo
         nlevs = nlevs + npzo
       endif

      id_w12s   = register_diag_field ( trim(file_name), 'td_w12s', axes(1:3), Time,       &
               'tide12s_wzwind', 'm/s', missing_value=missing_value, range=wrange )
       if (id_w12s>0) then
         allocate ( w12s(isco:ieco,jsco:jeco,npzo) )        
         kstt_w12s =nlevs+1; kend_w12s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_w12c   = register_diag_field ( trim(file_name), 'td_w12c', axes(1:3), Time,       &
               'tide12c_wzwind', 'm/s', missing_value=missing_value, range=wrange )
       if (id_w12c>0) then
         allocate ( w12c(isco:ieco,jsco:jeco,npzo) )           
         kstt_w12c =nlevs+1; kend_w12c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
      id_w08s   = register_diag_field ( trim(file_name), 'td_w08s', axes(1:3), Time,       &
               'tide08s_wzwind', 'm/s', missing_value=missing_value, range=wrange )
       if (id_w08s>0) then
         allocate ( w08s(isco:ieco,jsco:jeco,npzo) )        
         kstt_w08s =nlevs+1; kend_u08s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_w08c   = register_diag_field ( trim(file_name), 'td_w08c', axes(1:3), Time,       &
               'tide08c_wzwind', 'm/s', missing_value=missing_value, range=wrange )
       if (id_w08c>0) then
         allocate ( w08c(isco:ieco,jsco:jeco,npzo) )           
         kstt_w08c =nlevs+1; kend_w08c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
!=====================================================
       id_u24s   = register_diag_field ( trim(file_name), 'td_u24s', axes(1:3), Time,       &
               'tide24s_ewwind', 'm/s', missing_value=missing_value, range=urange )
       if (id_u24s>0) then
         allocate ( u24s(isco:ieco,jsco:jeco,npzo) )        
         kstt_u24s =nlevs+1; kend_u24s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_u24c   = register_diag_field ( trim(file_name), 'td_u24c', axes(1:3), Time,       &
               'tide24c_ewwind', 'm/s', missing_value=missing_value, range=urange )
       if (id_u24c>0) then
         allocate ( u24c(isco:ieco,jsco:jeco,npzo) )           
         kstt_u24c =nlevs+1; kend_u24c = nlevs+npzo
         nlevs = nlevs + npzo
       endif

      id_u12s   = register_diag_field ( trim(file_name), 'td_u12s', axes(1:3), Time,       &
               'tide12s_ewwind', 'm/s', missing_value=missing_value, range=urange )
       if (id_u12s>0) then
         allocate ( u12s(isco:ieco,jsco:jeco,npzo) )        
         kstt_u12s =nlevs+1; kend_u12s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_u12c   = register_diag_field ( trim(file_name), 'td_u12c', axes(1:3), Time,       &
               'tide12c_ewwind', 'm/s', missing_value=missing_value, range=urange )
       if (id_u12c>0) then
         allocate ( u12c(isco:ieco,jsco:jeco,npzo) )           
         kstt_u12c =nlevs+1; kend_u12c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
      id_u08s   = register_diag_field ( trim(file_name), 'td_u08s', axes(1:3), Time,       &
               'tide08s_ewwind', 'm/s', missing_value=missing_value, range=urange )
       if (id_u08s>0) then
         allocate ( u08s(isco:ieco,jsco:jeco,npzo) )        
         kstt_u08s =nlevs+1; kend_u08s = nlevs+npzo
         nlevs = nlevs + npzo
       endif	       	       
       id_u08c   = register_diag_field ( trim(file_name), 'td_u08c', axes(1:3), Time,       &
               'tide08c_ewwind', 'm/s', missing_value=missing_value, range=urange )
       if (id_u08c>0) then
         allocate ( u08c(isco:ieco,jsco:jeco,npzo) )           
         kstt_u08c =nlevs+1; kend_u08c = nlevs+npzo
         nlevs = nlevs + npzo
       endif
!========================pressure===============================================================

       id_ps24s   = register_diag_field ( trim(file_name), 'td_ps24s', axes(1:2), Time,       &
               'tide24s_press', 'pa', missing_value=missing_value )
	if ( is_master() ) write(*,*) 'id_ps24s-check', id_ps24s     
	if( id_ps24s > 0) then
          kstt_ps24s = nlevs+1; kend_ps24s = nlevs+1
          nlevs = nlevs + 1
          allocate(p24s(isco:ieco,jsco:jeco))
       endif       
       	       
       id_ps24c   = register_diag_field ( trim(file_name), 'td_ps24c', axes(1:2), Time,       &
               'tide24c_press', 'pa', missing_value=missing_value )
       if (id_ps24c>0) then
       kstt_ps24c = nlevs+1; kend_ps24c = nlevs+1
          nlevs = nlevs + 1
         allocate ( p24c(isco:ieco,jsco:jeco) )           

       endif

      id_ps12s   = register_diag_field ( trim(file_name), 'td_ps12s', axes(1:2), Time,       &
               'tide12s_press', 'pa', missing_value=missing_value )
       if (id_ps12s>0) then
       kstt_ps12s = nlevs+1; kend_ps12s = nlevs+1
          nlevs = nlevs + 1
         allocate ( p12s(isco:ieco,jsco:jeco) )        
       endif	       	       
       id_ps12c   = register_diag_field ( trim(file_name), 'td_ps12c', axes(1:2), Time,       &
               'tide12c_press', 'pa', missing_value=missing_value )
       if (id_ps12c>0) then
       kstt_ps12c = nlevs+1; kend_ps12c = nlevs+1
          nlevs = nlevs + 1
         allocate ( p12c(isco:ieco,jsco:jeco) )           

       endif
      id_ps08s   = register_diag_field ( trim(file_name), 'td_ps08s', axes(1:2), Time,       &
               'tide08s_press', 'pa', missing_value=missing_value)
       if (id_ps08s>0) then
       kstt_ps08s = nlevs+1; kend_ps08s = nlevs+1
          nlevs = nlevs + 1
         allocate ( p08s(isco:ieco,jsco:jeco) )        
 
       endif	       	       
       id_ps08c   = register_diag_field ( trim(file_name), 'td_ps08c', axes(1:2), Time,       &
               'tide08c_press', 'pa', missing_value=missing_value )
       if (id_ps08c>0) then
       kstt_ps08c = nlevs+1; kend_ps08c = nlevs+1
          nlevs = nlevs + 1
         allocate ( p08c(isco:ieco,jsco:jeco) )           

       endif
       id_psav = register_diag_field ( trim(file_name), 'ps_daily', axes(1:2), Time,    &
           'daily surface pressure', 'pa',  missing_value=missing_value )
       if( id_psav > 0) then
          kstt_psav = nlevs+1; kend_psav = nlevs+1
          nlevs = nlevs + 1
          allocate(psdaily(isco:ieco,jsco:jeco))
       endif       
!=============================================================================================
!  UFSWAM tides and daily mean above       
!=============================================================================================      
!       
!ufswam_swa density
!      
!--- diagnostic output for density: air density kg/m3
        id_dens = register_diag_field ( trim(file_name), 'wdens', axes(1:3), Time,    &
            'air density', 'none', missing_value=missing_value, range=skrange )
       if (id_dens>0) then
          kstt_dens = nlevs+1; kend_dens = nlevs+npzo
          nlevs = nlevs + npzo
       endif
!--- diagnostic output for density: air density kg/m3       
        id_dhyd = register_diag_field ( trim(file_name), 'wdhyd', axes(1:3), Time,    &
            'air hyd-dens', 'none', missing_value=missing_value, range=skrange )
       if (id_dens>0) then
          kstt_dhyd = nlevs+1; kend_dens = nlevs+npzo
          nlevs = nlevs + npzo
       endif       
!--- diagnostic output for hydrostat height: height im m
        id_zhyd = register_diag_field ( trim(file_name), 'wzhyd', axes(1:3), Time,    &
            'hydro-height', 'none', missing_value=missing_value, range=skrange )
       if (id_zhyd>0) then
          kstt_zhyd = nlevs+1; kend_zhyd = nlevs+npzo
          nlevs = nlevs + npzo
       endif     
!--------------------
! Tracer diagnostics:
!--------------------
       do i=1, ncnsto
         call get_tracer_names ( MODEL_ATMOS, i, tname, tlongname, tunits )
         id_tracer(i) = register_diag_field ( file_name, trim(tname),  &
                                   axes(1:3), Time, trim(tlongname), &
                                   trim(tunits), missing_value=missing_value)
          if (id_tracer(i)>0) then
             kstt_tracer(i) = nlevs+1; kend_tracer(i) = nlevs+npzo
             nlevs = nlevs + npzo
          endif
       enddo
!
       id_ps = register_diag_field ( trim(file_name), 'ps', axes(1:2), Time,    &
           'surface pressure', 'pa',  missing_value=missing_value )
       if( id_ps > 0) then
          kstt_ps = nlevs+1; kend_ps = nlevs+1
          nlevs = nlevs + 1
          allocate(psurf(isco:ieco,jsco:jeco))
       endif
!
       id_hs = register_diag_field ( trim(file_name), 'hs', axes(1:2), Time,    &
           'surface geopotential height', 'gpm',  missing_value=missing_value )
       if( id_hs > 0) then
          kstt_hs = nlevs+1; kend_hs = nlevs+1
          nlevs = nlevs + 1
       endif
!
       id_dbz = register_diag_field ( trim(file_name), 'reflectivity', axes(1:3), Time,    &
           'Stoelinga simulated reflectivity', 'dBz', missing_value=missing_value)
       if( rainwat > 0 .and. id_dbz > 0) then
          kstt_dbz = nlevs+1; kend_dbz = nlevs+npzo
          nlevs = nlevs + npzo
       endif
       id_ustm = register_diag_field ( trim(file_name), 'ustm',axes(1:2), Time,       &
          'u comp of storm motion', 'm/s', missing_value=missing_value )
       if( id_ustm > 0) then
          kstt_ustm = nlevs+1; kend_ustm = nlevs+1
          nlevs = nlevs + 1
       endif
       id_vstm = register_diag_field ( trim(file_name), 'vstm',axes(1:2), Time,       &
          'v comp of storm motion', 'm/s', missing_value=missing_value )
       if( id_vstm > 0) then
          kstt_vstm = nlevs+1; kend_vstm = nlevs+1
          nlevs = nlevs + 1
       endif

       id_srh01 = register_diag_field ( trim(file_name), 'srh01',axes(1:2), Time,       &
          '0-1km storm rel. helicity', 'm/s**2', missing_value=missing_value )
       if( id_srh01 > 0) then
          kstt_srh01 = nlevs+1; kend_srh01 = nlevs+1
          nlevs = nlevs + 1
       endif
       id_srh03 = register_diag_field ( trim(file_name), 'srh03',axes(1:2), Time,       &
          '0-3km storm rel. helicity', 'm/s**2', missing_value=missing_value )
       if( id_srh03 > 0) then
          kstt_srh03 = nlevs+1; kend_srh03 = nlevs+1
          nlevs = nlevs + 1
       endif
       id_maxvort01 = register_diag_field ( trim(file_name), 'maxvort01',axes(1:2), Time,       &
          'Max hourly 0-1km vert vorticity', '1/s', missing_value=missing_value )
       if( id_maxvort01 > 0) then
          allocate ( maxvort01(isco:ieco,jsco:jeco) )
          kstt_maxvort01 = nlevs+1; kend_maxvort01 = nlevs+1
          nlevs = nlevs + 1
       endif
       id_maxvort02 = register_diag_field ( trim(file_name), 'maxvort02',axes(1:2), Time,       &
          'Max hourly 0-2km vert vorticity', '1/s', missing_value=missing_value )
       if( id_maxvort02 > 0) then
          allocate ( maxvort02(isco:ieco,jsco:jeco) )
          kstt_maxvort02 = nlevs+1; kend_maxvort02 = nlevs+1
          nlevs = nlevs + 1
       endif
       id_maxvorthy1 = register_diag_field ( trim(file_name), 'maxvorthy1',axes(1:2), Time,       &
          'Max hourly hybrid lev1 vert. vorticity', '1/s', missing_value=missing_value )
       if( id_maxvorthy1 > 0) then
          allocate ( maxvorthy1(isco:ieco,jsco:jeco) )
          kstt_maxvorthy1 = nlevs+1; kend_maxvorthy1 = nlevs+1
          nlevs = nlevs + 1
       endif
       id_wmaxup = register_diag_field ( trim(file_name), 'wmaxup',axes(1:2), Time,       &
          'Max hourly updraft velocity', 'm/s', missing_value=missing_value )
       if( id_wmaxup > 0) then
          allocate ( up2(isco:ieco,jsco:jeco) )
          kstt_wup = nlevs+1; kend_wup = nlevs+1
          nlevs = nlevs + 1
       endif
       id_wmaxdn = register_diag_field ( trim(file_name), 'wmaxdn',axes(1:2), Time,      &
          'Max hourly downdraft velocity', 'm/s', missing_value=missing_value )
!       write (0,*)'id_wmaxdn in fv_nggps=',id_wmaxdn
       if( id_wmaxdn > 0) then
          allocate ( dn2(isco:ieco,jsco:jeco) )
          kstt_wdn = nlevs+1; kend_wdn = nlevs+1
          nlevs = nlevs + 1
       endif
       id_uhmax03 = register_diag_field ( trim(file_name), 'uhmax03',axes(1:2), Time,      &
          'Max hourly max 0-3km updraft helicity', 'm/s**2', missing_value=missing_value )
!       write (0,*)'id_uhmax03 in fv_nggps=',id_uhmax03
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmax03 > 0 ) then
          allocate ( uhmax03(isco:ieco,jsco:jeco) )
          kstt_uhmax03 = nlevs+1; kend_uhmax03 = nlevs+1
          nlevs = nlevs + 1
       endif
!
       id_uhmin03 = register_diag_field ( trim(file_name), 'uhmin03',axes(1:2), Time,      &
          'Max hourly min 0-3km updraft helicity', 'm/s**2', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmin03 > 0 ) then
          allocate ( uhmin03(isco:ieco,jsco:jeco) )
          kstt_uhmin03 = nlevs+1; kend_uhmin03 = nlevs+1
          nlevs = nlevs + 1
       endif
!
       id_uhmax25 = register_diag_field ( trim(file_name), 'uhmax25',axes(1:2), Time,      &
          'Max hourly max 2-5km updraft helicity', 'm/s**2', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmax25 > 0 ) then
          allocate ( uhmax25(isco:ieco,jsco:jeco) )
          kstt_uhmax25 = nlevs+1; kend_uhmax25 = nlevs+1
          nlevs = nlevs + 1
       endif
!
       id_uhmin25 = register_diag_field ( trim(file_name), 'uhmin25',axes(1:2), Time,      &
          'Max hourly min 2-5km updraft helicity', 'm/s**2', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmin25 > 0 ) then
          allocate ( uhmin25(isco:ieco,jsco:jeco) )
          kstt_uhmin25 = nlevs+1; kend_uhmin25 = nlevs+1
          nlevs = nlevs + 1
       endif
        id_o3_ave = register_diag_field ( trim(file_name), 'o3_ave',axes(1:3), Time,      &
           'Hourly averaged o3', 'ppbv', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_o3_ave > 0 ) then
           allocate ( o3_ave(isco:ieco,jsco:jeco,npzo) )
           kstt_o3_ave = nlevs+1; kend_o3_ave = nlevs+npzo
           nlevs = nlevs + npzo
       endif
        id_no_ave = register_diag_field ( trim(file_name), 'no_ave',axes(1:3), Time,      &
           'Hourly averaged no', 'ppbv', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_no_ave > 0 ) then
           allocate ( no_ave(isco:ieco,jsco:jeco,npzo) )
           kstt_no_ave = nlevs+1; kend_no_ave = nlevs+npzo
           nlevs = nlevs + npzo
       endif
        id_no2_ave = register_diag_field ( trim(file_name), 'no2_ave',axes(1:3), Time,      &
           'Hourly averaged no2', 'ppbv', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_no2_ave > 0 ) then
           allocate ( no2_ave(isco:ieco,jsco:jeco,npzo) )
           kstt_no2_ave = nlevs+1; kend_no2_ave = nlevs+npzo
           nlevs = nlevs + npzo
       endif
        id_pm25_ave = register_diag_field ( trim(file_name), 'pm25_ave',axes(1:3), Time,      &
           'Hourly averaged pm25', 'ug/m3', missing_value=missing_value )
       if( .not.Atm(n)%flagstruct%hydrostatic .and. id_pm25_ave > 0 ) then
           allocate ( pm25_ave(isco:ieco,jsco:jeco,npzo) )
           kstt_pm25_ave = nlevs+1; kend_pm25_ave = nlevs+npzo
           nlevs = nlevs + npzo
       endif
!
       nz = size(atm(1)%ak)
       allocate(ak(nz))
       allocate(bk(nz))
       do i=1,nz
         ak(i) = atm(1)%ak(i)
         bk(i) = atm(1)%bk(i)
       enddo
!      print *,'in ngpps diag init, ak=',ak(1:5),' bk=',bk(1:5)

! get lon,lat information
       if(.not.allocated(lon)) then
         allocate(lon(isco:ieco,jsco:jeco))
         do j=jsco,jeco
           do i=isco,ieco
             lon(i,j) = Atm(n)%gridstruct%agrid(i,j,1)
           enddo
         enddo
!        if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,lon=',lon(isco,jsco),lon(ieco-2:ieco,jeco-2:jeco)*180./3.14157
       endif
       if(.not.allocated(lat)) then
         allocate(lat(isco:ieco,jsco:jeco))
         do j=jsco,jeco
           do i=isco,ieco
             lat(i,j) = Atm(n)%gridstruct%agrid(i,j,2)
           enddo
         enddo
!        if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,lat=',lat(isco,jsco),lat(ieco-2:ieco,jeco-2:jeco)*180./3.14157
       endif

    endif

    if (do_hailcast) then
        !initialize hailcast
        call hailcast_init(file_name, axes, Time, isco,ieco,jsco,jeco,      &
                isdo,iedo,jsdo,jedo,nlevs, missing_value, istatus)
    endif
!
!------------------------------------
! use wrte grid component for output
!------------------------------------
      use_wrtgridcomp_output = .false.

 end subroutine fv_nggps_diag_init


 subroutine fv_nggps_diag(Atm, zvir, Time)

    type(fv_atmos_type), intent(inout) :: Atm(:)
    real,                intent(in):: zvir
    type(time_type),     intent(in) :: Time

    integer :: i, j, k, n, ngc, nq, itrac
    logical :: bad_range
    real    :: ptop, allmax
    real, allocatable :: wk(:,:,:), wk2(:,:,:)
    real, dimension(:,:),allocatable :: ustm,vstm,srh01,srh03

    n = 1
    ngc = Atm(n)%ng
    ptop = Atm(n)%ak(1)
    allmax = -20.
    nq = size (Atm(n)%q,4)
    allocate ( wk(isco:ieco,jsco:jeco,npzo) )
    allocate ( wk2(isco:ieco,jsco:jeco,npzo) )
    allocate ( ustm(isco:ieco,jsco:jeco) )
    allocate ( vstm(isco:ieco,jsco:jeco) )
    allocate ( srh01(isco:ieco,jsco:jeco) )
    allocate ( srh03(isco:ieco,jsco:jeco) )
    if ( Atm(n)%flagstruct%range_warn ) then
         call range_check('DELP', Atm(n)%delp, isco, ieco, jsco, jeco, ngc, npzo, Atm(n)%gridstruct%agrid,    &
                           0.01*ptop, 200.E2, bad_range)
         call range_check('UA', Atm(n)%ua, isco, ieco, jsco, jeco, ngc, npzo, Atm(n)%gridstruct%agrid,   &
                           -250., 250., bad_range)
         call range_check('VA', Atm(n)%va, isco, ieco, jsco, jeco, ngc, npzo, Atm(n)%gridstruct%agrid,   &
                           -250., 250., bad_range)
         call range_check('TA', Atm(n)%pt, isco, ieco, jsco, jeco, ngc, npzo, Atm(n)%gridstruct%agrid,   &
                           150., 350., bad_range) !DCMIP ICs have very low temperatures
    endif
    !--- A-GRID WINDS
    if ( .not. allocated(buffer_dyn)) allocate(buffer_dyn(isco:ieco,jsco:jeco,nlevs))
    if(id_ua > 0) call store_data(id_ua, Atm(n)%ua(isco:ieco,jsco:jeco,:), Time, kstt_ua, kend_ua)

    if(id_va > 0) call store_data(id_va, Atm(n)%va(isco:ieco,jsco:jeco,:), Time, kstt_va, kend_va)

    !--- set up 3D wind vector
    if(id_ua>0 .and. id_va>0) then
      do k=1,npzo
        do j=jsco,jeco
          do i=isco,ieco
            windvect(1,i,j,k) = Atm(n)%ua(i,j,k)*cos(lon(i,j)) - Atm(n)%va(i,j,k)*sin(lat(i,j))*sin(lon(i,j))
            windvect(2,i,j,k) = Atm(n)%ua(i,j,k)*sin(lon(i,j)) + Atm(n)%va(i,j,k)*sin(lat(i,j))*cos(lon(i,j))
            windvect(3,i,j,k) =                                  Atm(n)%va(i,j,k)*cos(lat(i,j))
          enddo
        enddo
      enddo
    endif

    !--- W (non-hydrostatic)
    if ( .not.Atm(n)%flagstruct%hydrostatic .and. id_w>0  ) then
       call store_data(id_w, Atm(n)%w(isco:ieco,jsco:jeco,:), Time, kstt_w, kend_w)
    endif

    !--- OMGA (non-hydrostatic)
    if ( id_omga>0  ) then
       call store_data(id_omga, Atm(n)%omga(isco:ieco,jsco:jeco,:), Time, kstt_omga, kend_omga)
    endif

    !--- TEMPERATURE
    if(id_pt   > 0) call store_data(id_pt, Atm(n)%pt(isco:ieco,jsco:jeco,:), Time, kstt_pt, kend_pt)


    ! UFSWAM Tides    
!--- daily mean and tides    
    if(id_tav   > 0) call store_data(id_tav, tdaily(isco:ieco,jsco:jeco,:), Time, kstt_tav, kend_tav)
    if(id_uav   > 0) call store_data(id_uav, udaily(isco:ieco,jsco:jeco,:), Time, kstt_uav, kend_uav)    
    if(id_psav  > 0) call store_data(id_psav,psdaily(isco:ieco,jsco:jeco), Time, kstt_psav, kend_psav)    
     if(id_t24s   > 0  .and. id_t24c > 0)  then       
	call store_data(id_t24s, t24s(isco:ieco,jsco:jeco,:), Time, kstt_t24s, kend_t24s) 
	call store_data(id_t24c, t24c(isco:ieco,jsco:jeco,:), Time, kstt_t24c, kend_t24c)  	
     endif
    if(id_t12s   > 0  .and. id_t12c > 0)  then       
	call store_data(id_t12s, t12s(isco:ieco,jsco:jeco,:), Time, kstt_t12s, kend_t12s) 
	call store_data(id_t12c, t12c(isco:ieco,jsco:jeco,:), Time, kstt_t12c, kend_t12c)  	
     endif     
     
    if(id_t08s   > 0  .and. id_t08c > 0)  then     
        call store_data(id_t08s  ,t08s(isco:ieco,jsco:jeco,:), Time, kstt_t08s, kend_t08s)
	call store_data(id_t08c  ,t08c(isco:ieco,jsco:jeco,:), Time, kstt_t08c, kend_t08c)    
     endif   
       	 	      
!============
    if(id_v24s   > 0  .and. id_v24c > 0)  then     
	call store_data(id_v24s, v24s(isco:ieco,jsco:jeco,:), Time, kstt_v24s, kend_v24s) 
	call store_data(id_v24c, v24c(isco:ieco,jsco:jeco,:), Time, kstt_v24c, kend_v24c) 
	   if ( is_master() ) write(*,*) ' send-data V24-tides nggps +++ '		
    endif   	
    if(id_v12s   > 0  .and. id_v12c > 0)  then     
	call store_data(id_v12s, v12s(isco:ieco,jsco:jeco,:), Time, kstt_v12s, kend_v12s) 
	call store_data(id_v12c, v12c(isco:ieco,jsco:jeco,:), Time, kstt_v12c, kend_v12c) 
	   if ( is_master() ) write(*,*) ' send-data V12-tides nggps +++ '		
    endif   	
    if(id_v08s   > 0  .and. id_v08c > 0)  then     
	call store_data(id_v08s, v08s(isco:ieco,jsco:jeco,:), Time, kstt_v08s, kend_v08s) 
	call store_data(id_v08c, v08c(isco:ieco,jsco:jeco,:), Time, kstt_v08c, kend_v08c) 
	   if ( is_master() ) write(*,*) ' send-data V08-tides nggps +++ '		
    endif   	
!============
!============
    if(id_u24s   > 0  .and. id_u24c > 0)  then     
	call store_data(id_u24s, u24s(isco:ieco,jsco:jeco,:), Time, kstt_u24s, kend_u24s) 
	call store_data(id_u24c, u24c(isco:ieco,jsco:jeco,:), Time, kstt_u24c, kend_u24c) 
	   if ( is_master() ) write(*,*) ' send-data U24-tides nggps +++ '		
    endif   	
    if(id_u12s   > 0  .and. id_u12c > 0)  then     
	call store_data(id_u12s, u12s(isco:ieco,jsco:jeco,:), Time, kstt_u12s, kend_u12s) 
	call store_data(id_u12c, u12c(isco:ieco,jsco:jeco,:), Time, kstt_u12c, kend_u12c) 
	   if ( is_master() ) write(*,*) ' send-data U12-tides nggps +++ '		
    endif   	
    if(id_u08s   > 0  .and. id_u08c > 0)  then     
	call store_data(id_u08s, u08s(isco:ieco,jsco:jeco,:), Time, kstt_u08s, kend_u08s) 
	call store_data(id_u08c, u08c(isco:ieco,jsco:jeco,:), Time, kstt_u08c, kend_u08c) 
	   if ( is_master() ) write(*,*) ' send-data U08-tides nggps +++ '		
    endif   	
!============
!============
    if(id_w24s   > 0  .and. id_w24c > 0)  then     
	call store_data(id_w24s, w24s(isco:ieco,jsco:jeco,:), Time, kstt_w24s, kend_w24s) 
	call store_data(id_w24c, w24c(isco:ieco,jsco:jeco,:), Time, kstt_w24c, kend_w24c) 
	   if ( is_master() ) write(*,*) ' send-data W24-tides nggps +++ '		
    endif   	
    if(id_w12s   > 0  .and. id_w12c > 0)  then     
	call store_data(id_w12s, w12s(isco:ieco,jsco:jeco,:), Time, kstt_w12s, kend_w12s) 
	call store_data(id_w12c, w12c(isco:ieco,jsco:jeco,:), Time, kstt_w12c, kend_w12c) 
	   if ( is_master() ) write(*,*) ' send-data W12-tides nggps +++ '		
    endif   	
    if(id_w08s   > 0  .and. id_w08c > 0)  then     
	call store_data(id_w08s, w08s(isco:ieco,jsco:jeco,:), Time, kstt_w08s, kend_w08s) 
	call store_data(id_w08c, w08c(isco:ieco,jsco:jeco,:), Time, kstt_w08c, kend_w08c) 
	   if ( is_master() ) write(*,*) ' send-data W08-tides nggps +++ '		
    endif   	
!============
   if(id_ps24s   > 0  .and. id_ps24c > 0)  then     
	call store_data(id_ps24s, p24s(isco:ieco,jsco:jeco), Time, kstt_ps24s, kend_ps24s) 
	call store_data(id_ps24c, p24c(isco:ieco,jsco:jeco), Time, kstt_ps24c, kend_ps24c) 
	   if ( is_master() ) write(*,*) ' send-data PS24-tides nggps +++ '		
    endif   	
    if(id_ps12s   > 0  .and. id_ps12c > 0)  then     
	call store_data(id_ps12s, p12s(isco:ieco,jsco:jeco), Time, kstt_ps12s, kend_ps12s) 
	call store_data(id_ps12c, p12c(isco:ieco,jsco:jeco), Time, kstt_ps12c, kend_ps12c) 
	   if ( is_master() ) write(*,*) ' send-data PS12-tides nggps +++ '		
    endif   	
    if(id_ps08s   > 0  .and. id_ps08c > 0)  then     
	call store_data(id_ps08s, p08s(isco:ieco,jsco:jeco), Time, kstt_ps08s, kend_ps08s) 
	call store_data(id_ps08c, p08c(isco:ieco,jsco:jeco), Time, kstt_ps08c, kend_ps08c) 
	   if ( is_master() ) write(*,*) ' send-data PS08-tides nggps +++ '		
    endif   	
!============!--- daily mean and tides  

! ufswam_swa:   call store_data(id_dens/id_dhyd/id_zhyd
    !--- density
    if(id_dens   > 0) then
       call store_data(id_dens, Atm(n)%wam_dens(isco:ieco,jsco:jeco,:), Time, kstt_dens, kend_dens)
    endif
    !--- hyd-density
    if(id_dhyd   > 0) then
       call store_data(id_dhyd, Atm(n)%wam_dhyd(isco:ieco,jsco:jeco,:), Time, kstt_dens, kend_dens)
    endif    
    !--- hydrostatic height
    if(id_zhyd   > 0) call store_data(id_zhyd, Atm(n)%wam_zhyd(isco:ieco,jsco:jeco,:), Time, kstt_zhyd, kend_zhyd)

    !--- TRACERS
    do itrac=1, ncnsto
      call get_tracer_names (MODEL_ATMOS, itrac, tname)
      if (id_tracer(itrac) > 0 .and. itrac.gt.nq) then
        call store_data (id_tracer(itrac), Atm(n)%qdiag(isco:ieco,jsco:jeco,:,itrac), Time,  &
                         kstt_tracer(itrac),kend_tracer(itrac) )
      else
        call store_data (id_tracer(itrac), Atm(n)%q(isco:ieco,jsco:jeco,:,itrac), Time,      &
                         kstt_tracer(itrac),kend_tracer(itrac) )
      endif
    enddo

    !--- DELZ (non-hydrostatic)
    if((.not. Atm(n)%flagstruct%hydrostatic) .and. id_delz > 0) then
       do k=1,npzo
         do j=jsco,jeco
           do i=isco,ieco
             wk(i,j,k) = Atm(n)%delz(i,j,k)
           enddo
         enddo
       enddo
       call store_data(id_delz, wk, Time, kstt_delz, kend_delz)
    endif

    !--- PRESSURE (hydrostatic)
    if( Atm(n)%flagstruct%hydrostatic .and. id_pfhy > 0 ) then
       do k=1,npzo
         do j=jsco,jeco
           do i=isco,ieco
             wk(i,j,k) = 0.5 *(Atm(n)%pe(i,k,j)+Atm(n)%pe(i,k+1,j))
           enddo
         enddo
       enddo
       call store_data(id_pfhy, wk, Time, kstt_pfhy, kend_pfhy)
    endif

#ifdef GFS_PHYS
    !--- DELP
    if(id_delp > 0 .or. ((.not. Atm(n)%flagstruct%hydrostatic) .and. id_pfnh > 0)) then
       do k=1,npzo
         do j=jsco,jeco
           do i=isco,ieco
             wk(i,j,k) = Atm(n)%delp(i,j,k)*(1.-sum(Atm(n)%q(i,j,k,2:Atm(n)%flagstruct%nwat)))
           enddo
         enddo
       enddo
       call store_data(id_delp, wk, Time, kstt_delp, kend_delp)
    endif

    !--- Surface Pressure (PS)
    ! Re-compute pressure (dry_mass + water_vapor) surface pressure
    if(id_ps > 0) then
      do k=1,npzo
        do j=jsco,jeco
          do i=isco,ieco
            wk(i,j,k) = Atm(n)%delp(i,j,k)*(1.-sum(Atm(n)%q(i,j,k,2:Atm(n)%flagstruct%nwat)))
          enddo
        enddo
      enddo
      do j=jsco,jeco
        do i=isco,ieco
           psurf(i,j) = ptop
           do k=npzo,1,-1
             psurf(i,j)  = psurf(i,j) + wk(i,j,k)
           enddo
        enddo
      enddo
    endif

    !--- PRESSURE (non-hydrostatic)
    if( (.not. Atm(n)%flagstruct%hydrostatic) .and. id_pfnh > 0) then
       do k=1,npzo
         do j=jsco,jeco
           do i=isco,ieco
             wk(i,j,k) = -wk(i,j,k)/(Atm(n)%delz(i,j,k)*grav)*rdgas*Atm(n)%pt(i,j,k)
#ifdef MULTI_GASES
             wk(i,j,k) = wk(i,j,k) * virq(Atm(n)%q(i,j,k,:))
#else
             wk(i,j,k) = wk(i,j,k) * (1.+zvir*Atm(n)%q(i,j,k,sphum))
#endif
           enddo
         enddo
       enddo
       call store_data(id_pfnh, wk, Time, kstt_pfnh, kend_pfnh)
    endif
#else
    !--- DELP
    if(id_delp > 0) call store_data(id_delp, Atm(n)%delp(isco:ieco,jsco:jeco,:), Time, kstt_delp, kend_delp)

    !--- Surface Pressure (PS)
    if( id_ps > 0) then
      do j=jsco,jeco
        do i=isco,ieco
          psurf(i,j) = Atm(n)%ps(i,j)
        enddo
      enddo
    endif

    !--- PRESSURE (non-hydrostatic)
    if( (.not. Atm(n)%flagstruct%hydrostatic) .and. id_pfnh > 0) then
       do k=1,npzo
         do j=jsco,jeco
           do i=isco,ieco
             wk(i,j,k) = -Atm(n)%delp(i,j,k)/(Atm(n)%delz(i,j,k)*grav)*rdgas*Atm(n)%pt(i,j,k)
#ifdef MULTI_GASES
             wk(i,j,k) = wk(i,j,k)*virq(Atm(n)%q(i,j,k,:))
#else
             wk(i,j,k) = wk(i,j,k)*(1.+zvir*Atm(n)%q(i,j,k,sphum))
#endif
           enddo
         enddo
       enddo
       call store_data(id_pfnh, wk, Time, kstt_pfnh, kend_pfnh)
    endif
#endif

    !--- DISS_EST (skeb: dissipation estimate)
    if(id_diss > 0) call store_data(id_diss, Atm(n)%diss_est(isco:ieco,jsco:jeco,:), Time, kstt_diss, kend_diss)
!
    if(id_ps > 0) then
      if(  use_wrtgridcomp_output ) then
        do j=jsco,jeco
          do i=isco,ieco
            wk(i,j,1) = (psurf(i,j)/stndrd_atmos_ps)**(rdgas/grav*stndrd_atmos_lapse)
          enddo
        enddo
      else
        do j=jsco,jeco
          do i=isco,ieco
            wk(i,j,1) = psurf(i,j)
          enddo
        enddo
      endif
!      print *,'in comput ps, i=',isco,'j=',jsco,'psurf=',psurf(isco,jsco),'stndrd_atmos_ps=',stndrd_atmos_ps, &
!       'rdgas=',rdgas,'grav=',grav,'stndrd_atmos_lapse=',stndrd_atmos_lapse,rdgas/grav*stndrd_atmos_lapse
      call store_data(id_ps, wk, Time, kstt_ps, kend_ps)
    endif

    if( id_hs > 0) then
      do j=jsco,jeco
        do i=isco,ieco
          wk(i,j,1) = Atm(n)%phis(i,j)/grav
        enddo
      enddo
      call store_data(id_hs, wk, Time, kstt_hs, kend_hs)
    endif

    !--- 3-D Reflectivity field
    if ( rainwat > 0 .and. id_dbz>0) then
      call dbzcalc(Atm(n)%q, Atm(n)%pt, Atm(n)%delp, Atm(n)%peln, Atm(n)%delz, &
                   wk, wk2, allmax, Atm(n)%bd, npzo, Atm(n)%ncnst, Atm(n)%flagstruct%hydrostatic, &
                   zvir, .false., .false., .false., .true., Atm(n)%flagstruct%do_inline_mp ) ! GFDL MP has constant N_0 intercept
      call store_data(id_dbz, wk, Time, kstt_dbz, kend_dbz)
    endif

    deallocate ( wk )
    !---u and v comp of storm motion, 0-1, 0-3km SRH
    if ( id_ustm > 0 .or. id_vstm > 0 .or. id_srh01 > 0 .or. id_srh03 > 0) then
      if ( id_ustm > 0 .and. id_vstm > 0 .and. id_srh01 > 0 .and. id_srh03 > 0) then
        call bunkers_vector(isco,ieco,jsco,jeco,ngc,npzo,zvir,sphum,ustm,vstm,    &
                          Atm(n)%ua,Atm(n)%va, Atm(n)%delz, Atm(n)%q,           &
                          Atm(n)%flagstruct%hydrostatic, Atm(n)%pt, Atm(n)%peln,&
                          Atm(n)%phis, grav)

        call helicity_relative_CAPS(isco,ieco,jsco,jeco,ngc,npzo,zvir,sphum,srh01, &
                                 ustm, vstm,Atm(n)%ua, Atm(n)%va, Atm(n)%delz,  &
                                 Atm(n)%q,Atm(n)%flagstruct%hydrostatic,        &
                                 Atm(n)%pt, Atm(n)%peln, Atm(n)%phis, grav, 0., 1.e3)

        call helicity_relative_CAPS(isco,ieco,jsco,jeco,ngc,npzo,zvir,sphum,srh03, &
                                 ustm, vstm,Atm(n)%ua, Atm(n)%va, Atm(n)%delz,  &
                                 Atm(n)%q,Atm(n)%flagstruct%hydrostatic,        &
                                 Atm(n)%pt, Atm(n)%peln, Atm(n)%phis, grav, 0., 3.e3)

        call store_data(id_ustm, ustm, Time, kstt_ustm, kend_ustm)
        call store_data(id_vstm, vstm, Time, kstt_vstm, kend_vstm)
        call store_data(id_srh01, srh01, Time, kstt_srh01, kend_srh01)
        call store_data(id_srh03, srh03, Time, kstt_srh03, kend_srh03)
       else
         print *,'Missing fields in diag_table'
         print *,'Make sure the following are listed in the diag_table under gfs_dyn:'
         print *,'ustm,vstm,srh01,shr03'
         call mpp_error(FATAL, 'Missing fields in diag_table')
         stop
       endif
      endif
        deallocate ( ustm )
        deallocate ( vstm )
        deallocate ( srh01 )
        deallocate ( srh03 )

    !--- hourly averaged o3  
    if ( id_o3_ave > 0) then
      call store_data(id_o3_ave, o3_ave, Time, kstt_o3_ave, kend_o3_ave)
    endif
     !--- hourly averaged no  
    if ( id_no_ave > 0) then
      call store_data(id_no_ave, no_ave, Time, kstt_no_ave, kend_no_ave)
    endif
     !--- hourly averaged no2  
    if ( id_no2_ave > 0) then
      call store_data(id_no2_ave, no2_ave, Time, kstt_no2_ave, kend_no2_ave)
    endif
    !--- hourly averaged pm25  
    if ( id_pm25_ave > 0) then
      call store_data(id_pm25_ave, pm25_ave, Time, kstt_pm25_ave, kend_pm25_ave)
    endif
    !--- max hourly 0-1km vert. vorticity
    if ( id_maxvort01 > 0) then
      call store_data(id_maxvort01, maxvort01, Time, kstt_maxvort01, kend_maxvort01)
    endif
    !--- max hourly 0-2km vert. vorticity
    if ( id_maxvort02 > 0) then
      call store_data(id_maxvort02, maxvort02, Time, kstt_maxvort02, kend_maxvort02)
    endif
    !--- max hourly hybrid lev 1 vert. vorticity
    if ( id_maxvorthy1 > 0) then
      call store_data(id_maxvorthy1, maxvorthy1, Time, kstt_maxvorthy1, kend_maxvorthy1)
    endif
!
    !--- max hourly updraft velocity
    if ( id_wmaxup > 0) then
      call store_data(id_wmaxup, up2, Time, kstt_wup, kend_wup)
    endif
    !--- max hourly downdraft velocity
    if ( id_wmaxdn > 0) then
      call store_data(id_wmaxdn, dn2, Time, kstt_wdn, kend_wdn)
    endif
    !--- max hourly max 0-3km updraft helicity
    if ( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmax03 > 0) then
      call store_data(id_uhmax03, uhmax03, Time, kstt_uhmax03, kend_uhmax03)
    endif
!
    !--- max hourly min 0-3km updraft helicity
    if ( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmin03 > 0) then
      call store_data(id_uhmin03, uhmin03, Time, kstt_uhmin03, kend_uhmin03)
    endif
!
    !--- max hourly max 2-5km updraft helicity
    if ( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmax25 > 0) then
      call store_data(id_uhmax25, uhmax25, Time, kstt_uhmax25, kend_uhmax25)
    endif
!
    !--- max hourly min 2-5km updraft helicity
    if ( .not.Atm(n)%flagstruct%hydrostatic .and. id_uhmin25 > 0) then
      call store_data(id_uhmin25, uhmin25, Time, kstt_uhmin25, kend_uhmin25)
    endif

    IF ( .not. Atm(n)%flagstruct%hydrostatic .and. do_hailcast ) THEN
        !--- max hourly hailcast hail diameter
        if (id_hailcast_dhail > 0) then
          call store_data(id_hailcast_dhail, hailcast_dhail_max, Time, kstt_hc, kend_hc)
        endif

        !--- max hourly hailcast hail diameter (embryo 1)
        if ( id_hailcast_dhail1 > 0) then
          call store_data(id_hailcast_dhail1, hailcast_dhail1_max, Time, kstt_hc1, kend_hc1)
        endif

        !--- max hourly hailcast hail diameter (embryo 2)
        if ( id_hailcast_dhail2 > 0) then
          call store_data(id_hailcast_dhail2, hailcast_dhail2_max, Time, kstt_hc2, kend_hc2)
        endif

        !--- max hourly hailcast hail diameter (embryo 3)
        if ( id_hailcast_dhail3 > 0) then
          call store_data(id_hailcast_dhail3, hailcast_dhail3_max, Time, kstt_hc3, kend_hc3)
        endif

        !--- max hourly hailcast hail diameter (embryo 4)
        if ( id_hailcast_dhail4 > 0) then
          call store_data(id_hailcast_dhail4, hailcast_dhail4_max, Time, kstt_hc4, kend_hc4)
        endif

        !--- max hourly hailcast hail diameter (embryo 5)
        if ( id_hailcast_dhail5 > 0) then
          call store_data(id_hailcast_dhail5, hailcast_dhail5_max, Time, kstt_hc5, kend_hc5)
        endif

        !--- hailcast updraft duration
        if ( id_hailcast_wdur > 0) then
          call store_data(id_hailcast_wdur, hailcast_wdur(isco:ieco, jsco:jeco), Time, kstt_hcd, kend_hcd)
        endif
        !--- hailcast updraft mask
        if ( id_hailcast_wup_mask > 0) then
          call store_data(id_hailcast_wup_mask, hailcast_wup_mask(isco:ieco, jsco:jeco), Time, kstt_hcm, kend_hcm)
        endif
    END IF

    !call nullify_domain()

 end subroutine fv_nggps_diag

 subroutine fv_nggps_tavg(Atm, Time_step_atmos,avg_max_length,zvir)
    type(fv_atmos_type), intent(inout) :: Atm(:)
    type(time_type),     intent(in) :: Time_step_atmos
    real,                intent(in):: zvir
    integer :: i, j, k, n, ngc, nq, itrac
    integer :: o3_idx,no_idx,no2_idx,pm25_idx
    integer seconds, days, nsteps_per_reset
    logical, save :: first_call=.true.
    real, save :: first_time = 0.
    integer, save :: kdtt = 0, kdtt1 = 0
    real, save :: ucf1 = 1000., ucf2 = 1.
    real :: avg_max_length
    real,dimension(:,:,:),allocatable :: vort
!
! UFSWAM tidal diag
!  
    real  :: rhour, t24_sin, t24_cos, t12_sin, t12_cos, t08_sin, t08_cos
    
    real, parameter :: pi2 = 8*atan(1.0)    
    real, parameter :: tdp_24 = pi2/24.,    tdp_12 = pi2/12.,   tdp_08 = pi2/8.
    real  :: fdaily, fdaily2  
          
!----------------------------- tidal and daily mean diag

    if(id_tav > 0 ) then 
    
        n  = 1                 ! maxval(Atm(n)%pt....
!if ( is_master() ) write(*,*) 'Atm(n)%pt_maxmin', maxval(Atm(n)%pt(isco:ieco,jsco:jeco,:))
	
        if ( is_master() ) write(*,*) 'first_call', first_call  
    
       if (first_call) then
         call get_time (Time_step_atmos, seconds,  days)
!         call get_time (fv_time, seconds,  days)
         first_time=seconds
         first_call=.false.
         kdtt=0	 
       endif 
!        if ( is_master() ) write(*,*) 'seconds_before=',seconds
!	 if ( is_master() ) write(*,*) 'days_before=',days
! 
       nsteps_per_reset = nint(avg_max_length/first_time)
       
       fdaily = 1./nsteps_per_reset
       fdaily2 = 2.*fdaily

!       if ( is_master() ) write(*,*) 'avg_m_l=',avg_max_length
!       if ( is_master() ) write(*,*) 'first_time=',first_time
!       if ( is_master() ) write(*,*) 'kdtt,nsteps_per_reset=',kdtt,nsteps_per_reset

       if(mod(kdtt, nsteps_per_reset)==0)then
       
         if ( is_master() ) write(*,*) 'mod(kdtt,nsteps_per_reset)',mod(kdtt,nsteps_per_reset) 
            do j=jsco,jeco
              do i=isco,ieco		    
                   if (id_uav > 0)  udaily(i,j,:)=  0.
                   if (id_vav > 0)  vdaily(i,j,:)= 0.
                   if (id_tav > 0)  tdaily(i,j,:)= 0.
                   if (id_wav > 0)  wdaily(i,j,:)= 0.
                   if (id_psav > 0)  psdaily(i,j)= 0.
                   if (id_t24s > 0)  t24s(i,j,:)= 0.
                   if (id_t24c > 0)  t24c(i,j,:)= 0.
		   
                   if (id_v24s > 0)  v24s(i,j,:)= 0.
                   if (id_v24c > 0)  v24c(i,j,:)= 0.
                   if (id_t12s > 0)  t12s(i,j,:)= 0.
                   if (id_t12c > 0)  t12c(i,j,:)= 0.
		   
                   if (id_t08s > 0)  t08s(i,j,:)= 0.
                   if (id_t08c > 0)  t08c(i,j,:)= 0.
		   if (id_v12s > 0)  v12s(i,j,:)= 0.
                   if (id_v12c > 0)  v12c(i,j,:)= 0.
		   
                   if (id_v08s > 0)  v08s(i,j,:)= 0.
                   if (id_v08c > 0)  v08c(i,j,:)= 0.
!========================
		   if (id_u24s > 0)  u24s(i,j,:)= 0.
                   if (id_u24c > 0)  u24c(i,j,:)= 0
                   if (id_u12s > 0)  u12s(i,j,:)= 0.
                   if (id_u12c > 0)  u12c(i,j,:)= 0.
		   if (id_u08s > 0)  u08s(i,j,:)= 0.
                   if (id_u08c > 0)  u08c(i,j,:)= 0.
!==============		   
                   if (id_w24s > 0)  w24s(i,j,:)= 0.
                   if (id_w24c > 0)  w24c(i,j,:)= 0.
                   if (id_w12s > 0)  w12s(i,j,:)= 0.
                   if (id_w12c > 0)  w12c(i,j,:)= 0.
                   if (id_w08s > 0)  w08s(i,j,:)= 0.
                   if (id_w08c > 0)  w08c(i,j,:)= 0.
!===================		   
                   if (id_ps24s > 0)  p24s(i,j)= 0.
                   if (id_ps24c > 0)  p24c(i,j)= 0.
                   if (id_ps12s > 0)  p12s(i,j)= 0.
                   if (id_ps12c > 0)  p12c(i,j)= 0.
                   if (id_ps08s > 0)  p08s(i,j)= 0.
                   if (id_ps08c > 0)  p08c(i,j)= 0.		   
	       enddo
            enddo
	    
       endif

!compute
!----  daily mean ---------------------------------------------------
!     if ( is_master() ) write(*,*) 'maxtdaily=', maxval(tdaily(isco:ieco,jsco:jeco,:))
!     if ( is_master() ) write(*,*) 'fdaily=',fdaily 
!     if ( is_master() ) write(*,*) 'Atm(n)%pt_maxmin', maxval(Atm(n)%pt(isco:ieco,jsco:jeco,:)), &
!     minval(Atm(n)%pt(isco:ieco,jsco:jeco,:))
     
     tdaily(isco:ieco,jsco:jeco,:) = tdaily(isco:ieco,jsco:jeco,:) + fdaily*Atm(n)%pt(isco:ieco,jsco:jeco,:) 
     vdaily(isco:ieco,jsco:jeco,:) = vdaily(isco:ieco,jsco:jeco,:) + fdaily*Atm(n)%va(isco:ieco,jsco:jeco,:)
     udaily(isco:ieco,jsco:jeco,:) = udaily(isco:ieco,jsco:jeco,:) + fdaily*Atm(n)%ua(isco:ieco,jsco:jeco,:) 
     wdaily(isco:ieco,jsco:jeco,:) = wdaily(isco:ieco,jsco:jeco,:) + fdaily*Atm(n)%w(isco:ieco,jsco:jeco,:)      
     psdaily(isco:ieco,jsco:jeco) = psdaily(isco:ieco,jsco:jeco) + fdaily*Atm(n)%ps(isco:ieco,jsco:jeco) 
      
      call get_time (fv_time, seconds,  days) 

!      if ( is_master() ) write(*,*) 'fv_time=', fv_time
!      if ( is_master() ) write(*,*) ' days ',  days
!      if ( is_master() ) write(*,*) ' seconds ',  seconds  
   
         rhour = seconds*1./3600.
	t24_sin = sin(tdp_24*rhour)*fdaily2
	t24_cos = cos(tdp_24*rhour)*fdaily2
	t12_sin = sin(tdp_12*rhour)*fdaily2
	t12_cos = cos(tdp_12*rhour)*fdaily2
	t08_sin = sin(tdp_08*rhour)*fdaily2
	t08_cos=  cos(tdp_08*rhour)*fdaily2 
!	if ( is_master() ) write(*,*) ' tide-rhour ', rhour

     	   t24s(isco:ieco,jsco:jeco,:) =  t24s(isco:ieco,jsco:jeco,:)+Atm(n)%pt(isco:ieco,jsco:jeco,:)*t24_sin
	   t24c(isco:ieco,jsco:jeco,:) =  t24c(isco:ieco,jsco:jeco,:)+Atm(n)%pt(isco:ieco,jsco:jeco,:)*t24_cos
	   	
           t12s(isco:ieco,jsco:jeco,:) =  t12s(isco:ieco,jsco:jeco,:)+Atm(n)%pt(isco:ieco,jsco:jeco,:)*t12_sin
	   t12c(isco:ieco,jsco:jeco,:) =  t12c(isco:ieco,jsco:jeco,:)+Atm(n)%pt(isco:ieco,jsco:jeco,:)*t12_cos
	   
	   t08s(isco:ieco,jsco:jeco,:) =  t08s(isco:ieco,jsco:jeco,:)+Atm(n)%pt(isco:ieco,jsco:jeco,:)*t08_sin	   
	   t08c(isco:ieco,jsco:jeco,:) =  t08c(isco:ieco,jsco:jeco,:)+Atm(n)%pt(isco:ieco,jsco:jeco,:)*t08_cos

    	   v24s(isco:ieco,jsco:jeco,:) =  v24s(isco:ieco,jsco:jeco,:)+Atm(n)%va(isco:ieco,jsco:jeco,:)*t24_sin
	   v24c(isco:ieco,jsco:jeco,:) =  v24c(isco:ieco,jsco:jeco,:)+Atm(n)%va(isco:ieco,jsco:jeco,:)*t24_cos
	   
	   v12s(isco:ieco,jsco:jeco,:) =  v12s(isco:ieco,jsco:jeco,:)+Atm(n)%va(isco:ieco,jsco:jeco,:)*t12_sin	  
	   v12c(isco:ieco,jsco:jeco,:) =  v12c(isco:ieco,jsco:jeco,:)+Atm(n)%va(isco:ieco,jsco:jeco,:)*t12_cos
	   
	   v08s(isco:ieco,jsco:jeco,:) =  v08s(isco:ieco,jsco:jeco,:)+Atm(n)%va(isco:ieco,jsco:jeco,:)*t08_sin	   
	   v08c(isco:ieco,jsco:jeco,:) =  v08c(isco:ieco,jsco:jeco,:)+Atm(n)%va(isco:ieco,jsco:jeco,:)*t08_cos
	   
	   u24s(isco:ieco,jsco:jeco,:) =  u24s(isco:ieco,jsco:jeco,:)+Atm(n)%ua(isco:ieco,jsco:jeco,:)*t24_sin
	   u24c(isco:ieco,jsco:jeco,:) =  u24c(isco:ieco,jsco:jeco,:)+Atm(n)%ua(isco:ieco,jsco:jeco,:)*t24_cos
	   u12s(isco:ieco,jsco:jeco,:) =  u12s(isco:ieco,jsco:jeco,:)+Atm(n)%ua(isco:ieco,jsco:jeco,:)*t12_sin
	   u12c(isco:ieco,jsco:jeco,:) =  u12c(isco:ieco,jsco:jeco,:)+Atm(n)%ua(isco:ieco,jsco:jeco,:)*t12_cos
	   
	   u08s(isco:ieco,jsco:jeco,:) =  u08s(isco:ieco,jsco:jeco,:)+Atm(n)%ua(isco:ieco,jsco:jeco,:)*t08_sin	   
	   u08c(isco:ieco,jsco:jeco,:) =  u08c(isco:ieco,jsco:jeco,:)+Atm(n)%ua(isco:ieco,jsco:jeco,:)*t08_cos
	   
	   w24s(isco:ieco,jsco:jeco,:) =  w24s(isco:ieco,jsco:jeco,:)+Atm(n)%w(isco:ieco,jsco:jeco,:)*t24_sin
	   w24c(isco:ieco,jsco:jeco,:) =  w24c(isco:ieco,jsco:jeco,:)+Atm(n)%w(isco:ieco,jsco:jeco,:)*t24_cos
	   w12s(isco:ieco,jsco:jeco,:) =  w12s(isco:ieco,jsco:jeco,:)+Atm(n)%w(isco:ieco,jsco:jeco,:)*t12_sin
	   w12c(isco:ieco,jsco:jeco,:) =  w12c(isco:ieco,jsco:jeco,:)+Atm(n)%w(isco:ieco,jsco:jeco,:)*t12_cos
	   
	   w08s(isco:ieco,jsco:jeco,:) =  w08s(isco:ieco,jsco:jeco,:)+Atm(n)%w(isco:ieco,jsco:jeco,:)*t08_sin	   
	   w08c(isco:ieco,jsco:jeco,:) =  w08c(isco:ieco,jsco:jeco,:)+Atm(n)%w(isco:ieco,jsco:jeco,:)*t08_cos	
	      
!           if ( is_master() ) write(*,*) ' p24s,ps ', maxval(p24s),maxval(Atm(n)%ps(isco:ieco,jsco:jeco)), &
!	   minval(Atm(n)%ps(isco:ieco,jsco:jeco))

	   p24s(isco:ieco,jsco:jeco) =  p24s(isco:ieco,jsco:jeco)+Atm(n)%ps(isco:ieco,jsco:jeco)*t24_sin
	   p24c(isco:ieco,jsco:jeco) =  p24c(isco:ieco,jsco:jeco)+Atm(n)%ps(isco:ieco,jsco:jeco)*t24_cos
	   p12s(isco:ieco,jsco:jeco) =  p12s(isco:ieco,jsco:jeco)+Atm(n)%ps(isco:ieco,jsco:jeco)*t12_sin
	   p12c(isco:ieco,jsco:jeco) =  p12c(isco:ieco,jsco:jeco)+Atm(n)%ps(isco:ieco,jsco:jeco)*t12_cos
	   
	   p08s(isco:ieco,jsco:jeco) =  p08s(isco:ieco,jsco:jeco)+Atm(n)%ps(isco:ieco,jsco:jeco)*t08_sin	   
	   p08c(isco:ieco,jsco:jeco) =  p08c(isco:ieco,jsco:jeco)+Atm(n)%ps(isco:ieco,jsco:jeco)*t08_cos		!============ tides and daily mean ==================================== 
	       
    endif          ! if(id_tav > 0
    
        kdtt=kdtt+1
   
    return
!
! Below GFS/UFS diag for hourly fields: vorticity/tracers outsid the UFSWAM scope
!    
       
    n = 1
    ngc = Atm(n)%ng
    nq = size (Atm(n)%q,4)
!
!Check if any of the max hourly fields are being requested otherwise skip
!
    if(id_wmaxup > 0 .or. id_wmaxdn > 0 .or. id_uhmax03 > 0 .or. id_uhmin03 > 0 &
          .or. id_uhmax25 > 0 .or. id_uhmin25 > 0 .or. id_maxvort01 > 0 &
          .or. id_maxvorthy1 > 0 .or. id_maxvort02 > 0) then
!Make sure the group of max hrly fields listed below are ALL present otherwise
!abort
!
     if(id_wmaxup > 0 .and. id_wmaxdn > 0 .and. id_uhmax03 > 0 .and. id_uhmin03 > 0 &
          .and. id_uhmax25 > 0 .and. id_uhmin25 > 0 .and. id_maxvort01 > 0  &
          .and. id_maxvorthy1 > 0 .and. id_maxvort02 > 0) then
       allocate ( vort(isco:ieco,jsco:jeco,npzo) )
       if (first_call) then
         call get_time (Time_step_atmos, seconds,  days)
         first_time=seconds
         first_call=.false.
         kdtt=0
       endif
       nsteps_per_reset = nint(avg_max_length/first_time)
       if(mod(kdtt,nsteps_per_reset)==0)then
            do j=jsco,jeco
              do i=isco,ieco
                    up2(i,j) = -999.
                    dn2(i,j) = 999.
                    maxvorthy1(i,j)= 0.
                    maxvort01(i,j)= 0.
                    maxvort02(i,j)= 0.
              enddo
            enddo
       endif
         call get_vorticity(isco,ieco,jsco,jeco,isdo,iedo,jsdo,jedo, &
                           npzo,Atm(n)%u,Atm(n)%v,vort,    &
                           Atm(n)%gridstruct%dx,Atm(n)%gridstruct%dy,&
                           Atm(n)%gridstruct%rarea)
         call max_vorticity_hy1(isco,ieco,jsco,jeco,npzo,vort,maxvorthy1)
         call max_vorticity(isco,ieco,jsco,jeco,ngc,npzo,zvir, &
                           sphum,Atm(n)%delz,Atm(n)%q, &
                           Atm(n)%flagstruct%hydrostatic, &
                           Atm(n)%pt,Atm(n)%peln,Atm(n)%phis,grav, &
                           vort,maxvort01,0., 1.e3)
         call max_vorticity(isco,ieco,jsco,jeco,ngc,npzo,zvir, &
                           sphum,Atm(n)%delz,Atm(n)%q, &
                           Atm(n)%flagstruct%hydrostatic, &
                           Atm(n)%pt,Atm(n)%peln,Atm(n)%phis,grav, &
                           vort,maxvort02,0., 2.e3)
         if( .not.Atm(n)%flagstruct%hydrostatic ) then
            call max_vv(isco,ieco,jsco,jeco,npzo,ngc,up2,dn2,Atm(n)%pe,Atm(n)%w)
            if(mod(kdtt,nsteps_per_reset)==0)then
                do j=jsco,jeco
                  do i=isco,ieco
                       uhmax03(i,j)= 0.
                       uhmin03(i,j)= 0.
                       uhmax25(i,j)= 0.
                       uhmin25(i,j)= 0.
                  enddo
                enddo
            endif

             call max_uh(isco,ieco,jsco,jeco,ngc,npzo,zvir, &
                           sphum,uhmax03,uhmin03,Atm(n)%w,vort,Atm(n)%delz, &
                           Atm(n)%q,Atm(n)%flagstruct%hydrostatic, &
                           Atm(n)%pt,Atm(n)%peln,Atm(n)%phis,grav, &
                           0., 3.e3)
             call max_uh(isco,ieco,jsco,jeco,ngc,npzo,zvir, &
                           sphum,uhmax25,uhmin25,Atm(n)%w,vort,Atm(n)%delz, &
                           Atm(n)%q,Atm(n)%flagstruct%hydrostatic, &
                           Atm(n)%pt,Atm(n)%peln,Atm(n)%phis,grav, &
                           2.e3, 5.e3)
         endif
         kdtt=kdtt+1
         deallocate (vort)
    else
       print *,'Missing max/min hourly field in diag_table'
       print *,'Make sure the following are listed in the diag_table under gfs_dyn:'
       print *,'wmaxup,wmaxdn,uhmax03,uhmin03,uhmax25,uhmin25,maxvort01,maxvort02 and maxvorthy1'
       call mpp_error(FATAL, 'Missing max hourly fields in diag_table')
       stop
    endif
   endif

   if ( id_o3_ave > 0 .and. id_no_ave >0 &
       .and. id_no2_ave > 0 .and. id_pm25_ave >0 ) then
       o3_idx = get_tracer_index(MODEL_ATMOS, 'O3')
       no_idx = get_tracer_index(MODEL_ATMOS, 'NO')
       no2_idx = get_tracer_index(MODEL_ATMOS, 'NO2')
       pm25_idx = get_tracer_index(MODEL_ATMOS, 'PM25_TOT')
    if (first_call) then
       call get_time(Time_step_atmos, seconds,  days)
       first_time=seconds
       first_call=.false.
       kdtt1=0
    endif
       nsteps_per_reset = nint(avg_max_length/first_time)
    if(mod(kdtt1,nsteps_per_reset)==0)then
       do k=1,npzo
        do j=jsco,jeco
         do i=isco,ieco
            o3_ave(i,j,k)= 0.
            no_ave(i,j,k)= 0.
            no2_ave(i,j,k)= 0.
            pm25_ave(i,j,k)= 0.
         enddo      
        enddo      
       enddo      
    endif
    call average_tracer_hy1(isco,ieco,jsco,jeco,isdo,iedo,jsdo,jedo,ncnsto,npzo,&
            Atm(n)%q,o3_idx,o3_ave,nsteps_per_reset,ucf1)
    call average_tracer_hy1(isco,ieco,jsco,jeco,isdo,iedo,jsdo,jedo,ncnsto,npzo,&
            Atm(n)%q,no_idx,no_ave,nsteps_per_reset,ucf1)
    call average_tracer_hy1(isco,ieco,jsco,jeco,isdo,iedo,jsdo,jedo,ncnsto,npzo,&
            Atm(n)%q,no2_idx,no2_ave,nsteps_per_reset,ucf1)
    call average_tracer_hy1(isco,ieco,jsco,jeco,isdo,iedo,jsdo,jedo,ncnsto,npzo,&
            Atm(n)%q,pm25_idx,pm25_ave,nsteps_per_reset,ucf2)
    kdtt1=kdtt1+1
   !else
   ! print *,'calculating hourly-averaegtd o3 or pm25'
   ! call mpp_error(FATAL, 'Missing hourly-averaged o3 or pm25 in diag_table')
   ! stop
   endif

   !allocate hailcast met field arrays
   if (do_hailcast) then
        call hailcast_compute(Atm(n),sphum,liq_wat,ice_wat,rainwat,snowwat,graupel, zvir, &
                isco,jsco,ieco,jeco,isdo,iedo,jsdo,jedo,npzo,           &
                Time_step_atmos,avg_max_length)
   endif

 end subroutine fv_nggps_tavg
!
 subroutine average_tracer_hy1(is,ie,js,je,isd,ied,jsd,jed, &
                 ncns,npz,tracer,tr_idx,tracer_ave,nstp,unitcf) 
   integer, intent(in):: is, ie, js, je, isd, ied, jsd, jed
   integer, intent(in):: ncns, npz, nstp, tr_idx
   real, intent(in) :: unitcf
   real, intent(in), dimension(isd:ied,jsd:jed,npz,ncns):: tracer 
   real, intent(inout), dimension(is:ie,js:je,npz):: tracer_ave
   integer i, j, k
!
   do k=1,npz
    do j=js,je
     do i=is,ie
        tracer_ave(i,j,k)=tracer_ave(i,j,k)+tracer(i,j,k,tr_idx)/nstp*unitcf
     enddo 
    enddo 
   enddo  

 end subroutine average_tracer_hy1

!
 subroutine store_data(id, work, Time, nstt, nend)
   integer, intent(in)         :: id
   integer, intent(in)         :: nstt, nend
   real, intent(in)            :: work(isco:ieco,jsco:jeco,nend-nstt+1)
   type(time_type), intent(in) :: Time
!
   integer k,j,i,kb
   logical :: used
!
   if( id > 0 ) then
     if( use_wrtgridcomp_output ) then
       do k=1,nend-nstt+1
         do j= jsco,jeco
           do i=isco,ieco
             kb = k + nstt - 1
             buffer_dyn(i,j,kb) = work(i,j,k)
           enddo
         enddo
       enddo
     else
       used = send_data(id, work, Time)
     endif
   endif

 end subroutine store_data

#ifdef use_WRTCOMP

 subroutine fv_dyn_bundle_setup(axes, dyn_bundle, fcst_grid, quilting, rc)
!
!-------------------------------------------------------------
!*** set esmf bundle for dyn output fields
!------------------------------------------------------------
!
   use esmf
   use diag_data_mod, ONLY:  diag_atttype
!
   integer, intent(in)         :: axes(:)
   type(ESMF_FieldBundle),intent(inout)        :: dyn_bundle
   type(ESMF_Grid),intent(inout)               :: fcst_grid
   logical,intent(in)                          :: quilting
   integer,intent(out)                         :: rc


!*** local variables
   integer i, j, k, n
   integer num_axes, id, axis_length, direction, edges
   integer num_attributes, num_field_dyn, axis_typ
   character(255) :: units, long_name, cart_name,axis_direct,edgesS
   character(128) :: output_name, output_file, output_file1, dynbdl_name, shydrostatic
   integer currdate(6), idx1
   logical l3Dvector
   type(domain1d) :: Domain
   type(domainuG) :: DomainU
   real,dimension(:),allocatable :: axis_data
   type(diag_atttype),dimension(:),allocatable :: attributes
   character(2) axis_id

   type(ESMF_Field)                            :: field
!
!jwtest
!   integer :: fieldcount
!   character(128) :: fld_outfilename
!   character(128),dimension(:),allocatable      :: fieldnamelist
!   type(ESMF_Field),dimension(:),allocatable    :: fieldlist
!
!------------------------------------------------------------

! initialize RC
   rc = ESMF_SUCCESS

!--- use wrte grid component for output
   use_wrtgridcomp_output = quilting

! data type
   if(.not. allocated(buffer_dyn))allocate(buffer_dyn(isco:ieco,jsco:jeco,nlevs))
   buffer_dyn=0.
   num_field_dyn = 0.
!
! set output files
   call ESMF_FieldBundleGet(dyn_bundle, name=dynbdl_name,rc=rc)
   if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
     line=__LINE__, &
     file=__FILE__)) &
     return  ! bail out
   idx1 = index(dynbdl_name,'_bilinear')
   if(idx1 > 0) then
     output_file = dynbdl_name(1:idx1-1)
   else
     output_file = 'dyn'
   endif
!
!------------------------------------------------------------
!*** add attributes to the bundle such as subdomain limtis,
!*** axes, output time, etc
!------------------------------------------------------------
!
!*** add attributes
   num_axes = size(axes)
   allocate(all_axes(num_axes))
   all_axes(1:num_axes) = axes(1:num_axes)
!   if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,num_axes=',num_axes, 'axes=',axes
!
!*** add global attributes in the field bundle:
   call ESMF_AttributeAdd(dyn_bundle, convention="NetCDF", purpose="FV3", &
     attrList=(/"hydrostatic", &
                "ncnsto     ", &
                "ak         ", &
                "bk         "/), rc=rc)
   if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
     line=__LINE__, &
     file=__FILE__)) &
     return  ! bail out
   if (hydrostatico ) then
     shydrostatic = 'hydrostatic'
   else
     shydrostatic = 'non-hydrostatic'
   endif
   call ESMF_AttributeSet(dyn_bundle, convention="NetCDF", purpose="FV3", &
     name="hydrostatic", value=trim(shydrostatic), rc=rc)
   if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
     line=__LINE__, &
     file=__FILE__)) &
     return  ! bail out
!
   call ESMF_AttributeSet(dyn_bundle, convention="NetCDF", purpose="FV3", &
     name="ncnsto", value=ncnsto, rc=rc)
   if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
     line=__LINE__, &
     file=__FILE__)) &
     return  ! bail out
!
   call ESMF_AttributeSet(dyn_bundle, convention="NetCDF", purpose="FV3", &
     name="ak", valueList=ak, rc=rc)
!    if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,after add ak, rc=',rc
   if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
     line=__LINE__, &
     file=__FILE__)) &
     return  ! bail out
!
   call ESMF_AttributeSet(dyn_bundle, convention="NetCDF", purpose="FV3", &
     name="bk", valueList=bk, rc=rc)
!    if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,after add bk, rc=',rc
   if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
     line=__LINE__, &
     file=__FILE__)) &
     return  ! bail out
!
!*** get axis names
   allocate(axis_name(num_axes))
   do id = 1,num_axes
     call get_diag_axis_name( axes(id), axis_name(id))
   enddo
   if( num_axes>2 ) then
     allocate(axis_name_vert(num_axes-2))
     do id=3,num_axes
       axis_name_vert(id-2) = axis_name(id)
     enddo
!     if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,axis_name_vert=',axis_name_vert
     call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
       attrList=(/"vertical_dim_labels"/), rc=rc)
     if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, &
       file=__FILE__)) &
       return  ! bail out
     call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
       name="vertical_dim_labels", valueList=axis_name_vert, rc=rc)
     if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, &
       file=__FILE__)) &
       return  ! bail out
     deallocate(axis_name_vert)
   endif

   do id = 1,num_axes
     axis_length =  get_axis_global_length(axes(id))
     allocate(axis_data(axis_length))
     call get_diag_axis( axes(id), axis_name(id), units, long_name, cart_name, &
                         direction, edges, Domain, DomainU, axis_data,         &
                         num_attributes=num_attributes,              &
                         attributes=attributes)
!
     edgesS=''
     do i = 1,num_axes
       if(axes(i) == edges) edgesS=axis_name(i)
     enddo

!     if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,id=',id,'edges=',edges,rc, &
!       'num_attributes=',num_attributes,'edgesS=',trim(edgesS)
!
! Add vertical dimension Attributes to Grid
     if( id>2 ) then
!      if(mpp_pe()==mpp_root_pe())print *,' in dyn add grid, axis_name=',     &
!         trim(axis_name(id)),'axis_data=',axis_data
!
! Previous definition using variable-length character arrays violates the Fortran standards.
! While this worked with Intel compilers, it caused the model to crash in different places
! with both GNU and PGI. Compilers should throw an error at compile time, but it seems that
! they can't handle the "trim(...) // ..." expressions.
! The Standard (Fortran 2003) way to do this correctly is to tell the array constructor
! how long to make the fixed array of characters:
!
!   call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3", &
!   attrList=(/ character(128) :: trim(axis_name(id)),trim(axis_name(id))//":long_name", &
!             trim(axis_name(id))//":units", trim(axis_name(id))//":cartesian_axis", &
!             trim(axis_name(id))//":positive", trim(axis_name(id))//":edges"/), rc=rc)
!
! However this fails for GNU and PGI, see https://gcc.gnu.org/bugzilla/show_bug.cgi?id=85547
! The easiest and safest way forward is to define the attributes one by one as it is done
! as it is done below in add_field_to_bundle.
!
      ! Add attributes one by one
      call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
        attrList=(/trim(axis_name(id))/), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
        attrList=(/trim(axis_name(id))//":long_name"/), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
        attrList=(/trim(axis_name(id))//":units"/), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
        attrList=(/trim(axis_name(id))//":cartesian_axis"/), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
        attrList=(/trim(axis_name(id))//":positive"/), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      if(trim(edgesS)/='') then
        call ESMF_AttributeAdd(fcst_grid, convention="NetCDF", purpose="FV3",  &
          attrList=(/trim(axis_name(id))//":edges"/), rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
          line=__LINE__, &
          file=__FILE__)) &
          return  ! bail out
      endif
      ! Set attributes
      call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
        name=trim(axis_name(id)), valueList=axis_data, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
        name=trim(axis_name(id))//":long_name", value=trim(long_name), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
        name=trim(axis_name(id))//":units", value=trim(units), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
        name=trim(axis_name(id))//":cartesian_axis", value=trim(cart_name), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      if(direction>0) then
          axis_direct="up"
      else
          axis_direct="down"
      endif
      call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
        name=trim(axis_name(id))//":positive", value=trim(axis_direct), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
        line=__LINE__, &
        file=__FILE__)) &
        return  ! bail out
      if(trim(edgesS)/='') then
        call ESMF_AttributeSet(fcst_grid, convention="NetCDF", purpose="FV3", &
          name=trim(axis_name(id))//":edges", value=trim(edgesS), rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
          line=__LINE__, &
          file=__FILE__)) &
          return  ! bail out
      endif

     endif

     deallocate(axis_data)
   enddo
!
!*** add esmf fields
   if(id_ua > 0) then
     call find_outputname(trim(file_name),'ucomp',output_name)
!     if(mpp_pe()==mpp_root_pe()) print *,'ucomp output name is ',trim(output_name)
     call add_field_to_bundle(trim(output_name),'zonal wind', 'm/sec', "time: point",   &
          axes(1:3), fcst_grid, kstt_ua,kend_ua, dyn_bundle, output_file, &
          range=vrange, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if(id_va > 0) then
     call find_outputname(trim(file_name),'vcomp',output_name)
     call add_field_to_bundle(trim(output_name),'meridional wind', 'm/sec', "time: point",   &
          axes(1:3), fcst_grid, kstt_va,kend_va, dyn_bundle, output_file, &
          range=vrange,rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
!*** create 3D vector from local u/v winds
   if(id_ua > 0 .and. id_va > 0) then
     output_name = "windvector"
     output_file1 = 'none'
     l3Dvector = .true.
     call add_field_to_bundle(trim(output_name),'3D cartisian wind vector', 'm/sec', "time: point",   &
          axes(1:3), fcst_grid, kstt_windvect,kend_windvect, dyn_bundle, output_file1, range=vrange,   &
          l3Dvector=l3Dvector,rcd=rc)
   endif
!
   if ( .not.hydrostatico ) then
     if( id_w>0  ) then
       call find_outputname(trim(file_name),'w',output_name)
       call add_field_to_bundle(trim(output_name),'vertical wind', 'm/sec', "time: point",   &
            axes(1:3), fcst_grid, kstt_w,kend_w, dyn_bundle, output_file, &
            range=wrange, rcd=rc)
       if(rc==0)  num_field_dyn=num_field_dyn+1
     endif
     if( id_pfnh>0  ) then
       call find_outputname(trim(file_name),'pfnh',output_name)
       call add_field_to_bundle(trim(output_name),'non-hydrostatic pressure', 'pa', "time: point",  &
            axes(1:3), fcst_grid, kstt_pfnh,kend_pfnh, dyn_bundle, output_file, rcd=rc)
       if(rc==0)  num_field_dyn=num_field_dyn+1
     endif
     if( id_delz>0  ) then
       call find_outputname(trim(file_name),'delz',output_name)
       call add_field_to_bundle(trim(output_name),'height thickness', 'm', "time: point",   &
            axes(1:3), fcst_grid, kstt_delz,kend_delz, dyn_bundle, output_file, rcd=rc)
       if(rc==0)  num_field_dyn=num_field_dyn+1
     endif
   else
     if( id_pfhy>0  ) then
       call find_outputname(trim(file_name),'pfhy',output_name)
       call add_field_to_bundle(trim(output_name),'hydrostatic pressure', 'pa', "time: point",   &
            axes(1:3), fcst_grid, kstt_pfhy,kend_pfhy, dyn_bundle, output_file, rcd=rc)
       if(rc==0)  num_field_dyn=num_field_dyn+1
     endif
   endif
!
   if( id_omga>0  ) then
     call find_outputname(trim(file_name),'omga',output_name)
     call add_field_to_bundle(trim(output_name),'Vertical pressure velocity', 'pa/sec', "time: point",   &
          axes(1:3), fcst_grid, kstt_omga,kend_omga, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if(id_pt > 0) then
     call find_outputname(trim(file_name),'temp',output_name)
     call add_field_to_bundle(trim(output_name),'temperature', 'K', "time: point",   &
          axes(1:3), fcst_grid, kstt_pt,kend_pt, dyn_bundle, output_file, &
          range=trange,rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if( id_delp > 0) then
     call find_outputname(trim(file_name),'delp',output_name)
     call add_field_to_bundle(trim(output_name),'pressure thickness', 'pa', "time: point",   &
          axes(1:3), fcst_grid, kstt_delp,kend_delp, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!------------------------   
! UFSWAM tides-daily mean
!
   if( id_tav > 0) then
     call find_outputname(trim(file_name),'t_daily',output_name)
     call add_field_to_bundle(trim(output_name),'tdaily_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_tav,kend_tav, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_uav > 0) then
     call find_outputname(trim(file_name),'u_daily',output_name)
     call add_field_to_bundle(trim(output_name),'udaily_zwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_uav,kend_uav, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif  
!===============
   if( id_t24s > 0) then   
     call find_outputname(trim(file_name),'td_t24s',output_name)
     call add_field_to_bundle(trim(output_name),'tide24s_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_t24s,kend_t24s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_t24c > 0) then   
     call find_outputname(trim(file_name),'td_t24c',output_name)
     call add_field_to_bundle(trim(output_name),'tide24c_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_t24c,kend_t24c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_t12s > 0) then   
     call find_outputname(trim(file_name),'td_t12s',output_name)
     call add_field_to_bundle(trim(output_name),'tide12s_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_t12s,kend_t12s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_t12c > 0) then   
     call find_outputname(trim(file_name),'td_t12c',output_name)
     call add_field_to_bundle(trim(output_name),'tide12c_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_t12c,kend_t12c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
    if( id_t08s > 0) then   
     call find_outputname(trim(file_name),'td_t08s',output_name)
     call add_field_to_bundle(trim(output_name),'tide08s_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_t08s,kend_t08s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_t08c > 0) then   
     call find_outputname(trim(file_name),'td_t08c',output_name)
     call add_field_to_bundle(trim(output_name),'tide08c_temp', 'K', "time: aver",   &
          axes(1:3), fcst_grid, kstt_t08c,kend_t08c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif  
!================
   if( id_v24s > 0) then   
     call find_outputname(trim(file_name),'td_v24s',output_name)
     call add_field_to_bundle(trim(output_name),'tide24s_nswind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_v24s,kend_v24s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_v24c > 0) then   
     call find_outputname(trim(file_name),'td_v24c',output_name)
     call add_field_to_bundle(trim(output_name),'tide24c_nswind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_v24c,kend_v24c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_v12s > 0) then   
     call find_outputname(trim(file_name),'td_v12s',output_name)
     call add_field_to_bundle(trim(output_name),'tide12s_nswind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_v12s,kend_v12s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_v12c > 0) then   
     call find_outputname(trim(file_name),'td_v12c',output_name)
     call add_field_to_bundle(trim(output_name),'tide12c_nswind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_v12c,kend_v12c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_v08s > 0) then   
     call find_outputname(trim(file_name),'td_v08s',output_name)
     call add_field_to_bundle(trim(output_name),'tide08s_nswind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_v08s,kend_v08s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_v08c > 0) then   
     call find_outputname(trim(file_name),'td_v08c',output_name)
     call add_field_to_bundle(trim(output_name),'tide08c_nswind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_v08c,kend_v08c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif       
!========   
   
   if( id_u24s > 0) then   
     call find_outputname(trim(file_name),'td_u24s',output_name)
     call add_field_to_bundle(trim(output_name),'tide24s_ewwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_u24s,kend_u24s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_u24c > 0) then   
     call find_outputname(trim(file_name),'td_u24c',output_name)
     call add_field_to_bundle(trim(output_name),'tide24c_ewwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_u24c,kend_u24c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_u12s > 0) then   
     call find_outputname(trim(file_name),'td_u12s',output_name)
     call add_field_to_bundle(trim(output_name),'tide12s_ewwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_u12s,kend_u12s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_u12c > 0) then   
     call find_outputname(trim(file_name),'td_u12c',output_name)
     call add_field_to_bundle(trim(output_name),'tide12c_ewwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_u12c,kend_u12c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_u08s > 0) then   
     call find_outputname(trim(file_name),'td_u08s',output_name)
     call add_field_to_bundle(trim(output_name),'tide08s_ewwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_u08s,kend_u08s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_u08c > 0) then   
     call find_outputname(trim(file_name),'td_u08c',output_name)
     call add_field_to_bundle(trim(output_name),'tide08c_ewwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_u08c,kend_u08c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif       
!========   
   if( id_w24s > 0) then   
     call find_outputname(trim(file_name),'td_w24s',output_name)
     call add_field_to_bundle(trim(output_name),'tide24s_wzwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_w24s,kend_w24s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_w24c > 0) then   
     call find_outputname(trim(file_name),'td_w24c',output_name)
     call add_field_to_bundle(trim(output_name),'tide24c_wzwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_w24c,kend_w24c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_w12s > 0) then   
     call find_outputname(trim(file_name),'td_w12s',output_name)
     call add_field_to_bundle(trim(output_name),'tide12s_wzwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_w12s,kend_w12s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_w12c > 0) then   
     call find_outputname(trim(file_name),'td_w12c',output_name)
     call add_field_to_bundle(trim(output_name),'tide12c_wzwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_w12c,kend_w12c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_w08s > 0) then   
     call find_outputname(trim(file_name),'td_w08s',output_name)
     call add_field_to_bundle(trim(output_name),'tide08s_wzwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_w08s,kend_w08s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_w08c > 0) then   
     call find_outputname(trim(file_name),'td_w08c',output_name)
     call add_field_to_bundle(trim(output_name),'tide08c_wzwind', 'm/s', "time: aver",   &
          axes(1:3), fcst_grid, kstt_w08c,kend_w08c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif       
!========         
   if( id_ps24s > 0) then   
     call find_outputname(trim(file_name),'td_ps24s',output_name)
     call add_field_to_bundle(trim(output_name),'tide24s_press', 'Pa', "time: aver",   &
          axes(1:3), fcst_grid, kstt_ps24s,kend_ps24s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_ps24c > 0) then   
     call find_outputname(trim(file_name),'td_ps24c',output_name)
     call add_field_to_bundle(trim(output_name),'tide24c_press', 'Pa', "time: aver",   &
          axes(1:3), fcst_grid, kstt_ps24c,kend_ps24c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_ps12s > 0) then   
     call find_outputname(trim(file_name),'td_ps12s',output_name)
     call add_field_to_bundle(trim(output_name),'tide12s_press', 'Pa', "time: aver",   &
          axes(1:3), fcst_grid, kstt_ps12s,kend_ps12s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_ps12c > 0) then   
     call find_outputname(trim(file_name),'td_ps12c',output_name)
     call add_field_to_bundle(trim(output_name),'tide12c_press', 'Pa', "time: aver",   &
          axes(1:3), fcst_grid, kstt_ps12c,kend_ps12c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif 
   if( id_ps08s > 0) then   
     call find_outputname(trim(file_name),'td_ps08s',output_name)
     call add_field_to_bundle(trim(output_name),'tide08s_press', 'Pa', "time: aver",   &
          axes(1:3), fcst_grid, kstt_ps08s,kend_ps08s, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( id_ps08c > 0) then   
     call find_outputname(trim(file_name),'td_ps08c',output_name)
     call add_field_to_bundle(trim(output_name),'tide08c_press', 'Pa', "time: aver",   &
          axes(1:3), fcst_grid, kstt_ps08c,kend_ps08c, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif       
!========          
! ufswam_swa
    if( id_zhyd > 0) then
     call find_outputname(trim(file_name),'wzhyd',output_name)
     call add_field_to_bundle(trim(output_name),'hydro-height', 'm', "time: point",   &
          axes(1:3), fcst_grid, kstt_zhyd,kend_zhyd, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif  
!
   if( id_dhyd > 0) then
     call find_outputname(trim(file_name),'wdhyd',output_name)
     call add_field_to_bundle(trim(output_name),'air hyd-dens', 'kg/m3', "time: point",   &
          axes(1:3), fcst_grid, kstt_dens,kend_dens, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif  
!   
   if( id_dens > 0) then
     call find_outputname(trim(file_name),'wdens',output_name)
     call add_field_to_bundle(trim(output_name),'air density', 'kg/m3', "time: point",   &
          axes(1:3), fcst_grid, kstt_dens,kend_dens, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif        
!========   
! tracers
   do i=1, ncnsto
     call get_tracer_names ( MODEL_ATMOS, i, tname, tlongname, tunits )
     if (id_tracer(i)>0) then
       call find_outputname(trim(file_name),trim(tname),output_name)
       call add_field_to_bundle(trim(output_name),trim(tlongname), trim(tunits), "time: point",   &
            axes(1:3), fcst_grid, kstt_tracer(i),kend_tracer(i), dyn_bundle, output_file, rcd=rc)
       if(rc==0)  num_field_dyn=num_field_dyn+1
     endif
!     if(mpp_pe()==mpp_root_pe())print *,'in fv_dyn bundle,add trac,i=',i,'output_name=',trim(output_name),' rc=',rc
   enddo
!
!
   if ( id_o3_ave > 0 ) then
     call find_outputname(trim(file_name),'o3_ave',output_name)
     call add_field_to_bundle(trim(output_name),'hourly averaged o3', 'ppbv', "time: point",   &
          axes(1:3), fcst_grid, kstt_o3_ave,kend_o3_ave, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if ( id_no_ave > 0 ) then
     call find_outputname(trim(file_name),'no_ave',output_name)
     call add_field_to_bundle(trim(output_name),'hourly averaged no', 'ppbv', "time: point",   &
           axes(1:3), fcst_grid, kstt_no_ave,kend_no_ave, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if ( id_no2_ave > 0 ) then
     call find_outputname(trim(file_name),'no2_ave',output_name)
     call add_field_to_bundle(trim(output_name),'hourly averaged no2', 'ppbv', "time: point",   &
          axes(1:3), fcst_grid, kstt_no2_ave,kend_no2_ave, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if ( id_pm25_ave > 0 ) then
     call find_outputname(trim(file_name),'pm25_ave',output_name)
     call add_field_to_bundle(trim(output_name),'hourly averaged pm25', 'ug/m3', "time: point",   &
          axes(1:3), fcst_grid, kstt_pm25_ave,kend_pm25_ave, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if( id_ps > 0) then
     call find_outputname(trim(file_name),'ps',output_name)
     call add_field_to_bundle(trim(output_name),'surface pressure', 'pa', "time: point",   &
          axes(1:2), fcst_grid, kstt_ps,kend_ps, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if( id_hs > 0) then
     call find_outputname(trim(file_name),'hs',output_name)
     call add_field_to_bundle(trim(output_name),'surface geopotential height', 'gpm', "time: point",   &
          axes(1:2), fcst_grid, kstt_hs,kend_hs, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
!
   if(id_dbz > 0) then
     call find_outputname(trim(file_name),'reflectivity',output_name)
!     if(mpp_pe()==mpp_root_pe())print *,'reflectivity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Stoelinga simulated reflectivity', 'dBz', "time: point",   &
          axes(1:3), fcst_grid, kstt_dbz,kend_dbz, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if(id_ustm > 0 .and. id_vstm > 0 .and. id_srh01 > 0 .and. id_srh03 > 0) then
     call find_outputname(trim(file_name),'ustm',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'u comp. of storm motion, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'u comp of storm motion', 'm/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_ustm,kend_ustm, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1

     call find_outputname(trim(file_name),'vstm',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'v comp. of storm motion, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'v comp of storm motion', 'm/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_vstm,kend_vstm, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1

     call find_outputname(trim(file_name),'srh01',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'0-1km srh, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'0-1km srh', 'm/s**2', "time: point",   &
          axes(1:2), fcst_grid, kstt_srh01,kend_srh01, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1

     call find_outputname(trim(file_name),'srh03',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'0-3km srh, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'0-3km srh', 'm/s**2', "time: point",   &
          axes(1:2), fcst_grid, kstt_srh03,kend_srh03, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif


   if(id_maxvort01 > 0) then
     call find_outputname(trim(file_name),'maxvort01',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly 0-1km vert. vorticity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly 0-1km vert. vorticity', '1/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_maxvort01,kend_maxvort01, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if(id_maxvort02 > 0) then
     call find_outputname(trim(file_name),'maxvort02',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly 0-2km vert. vorticity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly 0-2km vert. vorticity', '1/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_maxvort02,kend_maxvort02, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if(id_maxvorthy1 > 0) then
     call find_outputname(trim(file_name),'maxvorthy1',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly lev 1 vert. vorticity output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly lev 1 vert vort.', '1/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_maxvorthy1,kend_maxvorthy1, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if(id_wmaxup > 0) then
     call find_outputname(trim(file_name),'wmaxup',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly updraft vel, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly updraft velocity', 'm/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_wup,kend_wup, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if(id_wmaxdn > 0) then
     call find_outputname(trim(file_name),'wmaxdn',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly downdraft vel, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly downdraft velocity', 'm/s', "time: point",   &
          axes(1:2), fcst_grid, kstt_wdn,kend_wdn, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( .not.hydrostatico .and. id_uhmax03 > 0 ) then
     call find_outputname(trim(file_name),'uhmax03',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly 0-3km updraft helicity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly 0-3km updraft helicity', 'm/s**2', "time: point",   &
          axes(1:2), fcst_grid, kstt_uhmax03,kend_uhmax03, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( .not.hydrostatico .and. id_uhmin03 > 0 ) then
     call find_outputname(trim(file_name),'uhmin03',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly 0-3km updraft helicity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly 0-3km updraft helicity', 'm/s**2', "time: point",   &
          axes(1:2), fcst_grid, kstt_uhmin03,kend_uhmin03, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( .not.hydrostatico .and. id_uhmax25 > 0 ) then
     call find_outputname(trim(file_name),'uhmax25',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly 2-5km updraft helicity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly 2-5km updraft helicity', 'm/s**2', "time: point",   &
          axes(1:2), fcst_grid, kstt_uhmax25,kend_uhmax25, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif
   if( .not.hydrostatico .and. id_uhmin25 > 0 ) then
     call find_outputname(trim(file_name),'uhmin25',output_name)
     if(mpp_pe()==mpp_root_pe())print *,'max hourly 2-5km updraft helicity, output name=',trim(output_name)
     call add_field_to_bundle(trim(output_name),'Max hourly 2-5km updraft helicity', 'm/s**2', "time: point",   &
          axes(1:2), fcst_grid, kstt_uhmin25,kend_uhmin25, dyn_bundle, output_file, rcd=rc)
     if(rc==0)  num_field_dyn=num_field_dyn+1
   endif

   if( .not.hydrostatico .and. do_hailcast) then
        if( id_hailcast_dhail > 0 ) then
            call find_outputname(trim(file_name),'hailcast_dhail_max',output_name)
            if(mpp_pe()==mpp_root_pe())print *,'max hourly hailcast hail diameter, output name=',trim(output_name)
            call add_field_to_bundle(trim(output_name),'Max hourly hailcast hail diameter', 'mm', "time: point",   &
                 axes(1:2), fcst_grid, kstt_hc,kend_hc, dyn_bundle, output_file, rcd=rc)
            if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_dhail1 > 0 ) then
          call find_outputname(trim(file_name),'hailcast_dhail1_max',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'max hourly hailcast hail diameter (embryo 1), output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Max hourly hailcast hail diameter (embryo 1)', 'mm', "time: point",   &
               axes(1:2), fcst_grid, kstt_hc1,kend_hc1, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_dhail2 > 0 ) then
          call find_outputname(trim(file_name),'hailcast_dhail2_max',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'max hourly hailcast hail diameter (embryo 2), output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Max hourly hailcast hail diameter (embryo 2)', 'mm', "time: point",   &
               axes(1:2), fcst_grid, kstt_hc2,kend_hc2, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_dhail3 > 0 ) then
          call find_outputname(trim(file_name),'hailcast_dhail3_max',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'max hourly hailcast hail diameter (embryo 3), output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Max hourly hailcast hail diameter (embryo 3)', 'mm', "time: point",   &
               axes(1:2), fcst_grid, kstt_hc3,kend_hc3, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_dhail4 > 0 ) then
          call find_outputname(trim(file_name),'hailcast_dhail4_max',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'max hourly hailcast hail diameter (embryo 4), output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Max hourly hailcast hail diameter (embryo 4)', 'mm', "time: point",   &
               axes(1:2), fcst_grid, kstt_hc4,kend_hc4, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_dhail5 > 0 ) then
          call find_outputname(trim(file_name),'hailcast_dhail5_max',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'max hourly hailcast hail diameter (embryo 5), output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Max hourly hailcast hail diameter (embryo 5)', 'mm', "time: point",   &
               axes(1:2), fcst_grid, kstt_hc5,kend_hc5, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_wdur > 0 ) then
          call find_outputname(trim(file_name),'hailcast_wdur',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'hailcast updraft duration, output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Hailcast updraft duration', 's', "time: point",   &
               axes(1:2), fcst_grid, kstt_hcd,kend_hcd, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif

        if( id_hailcast_wup_mask > 0 ) then
          call find_outputname(trim(file_name),'hailcast_wup_mask',output_name)
          if(mpp_pe()==mpp_root_pe())print *,'hailcast updraft mask, output name=',trim(output_name)
          call add_field_to_bundle(trim(output_name),'Hailcast updraft mask', '', "time: point",   &
               axes(1:2), fcst_grid, kstt_hcm,kend_hcm, dyn_bundle, output_file, rcd=rc)
          if(rc==0)  num_field_dyn=num_field_dyn+1
        endif
    endif

!jwtest:
!   call ESMF_FieldBundleGet(dyn_bundle, fieldCount=fieldCount, rc=rc)
!   print *,'in dyn_bundle_setup, fieldCount=',fieldCount
!   allocate(fieldnamelist(fieldCount),fieldlist(fieldCount))
!   call ESMF_FieldBundleGet(dyn_bundle, fieldlist=fieldlist,fieldnamelist=fieldnamelist, rc=rc)
!   do i=1,fieldCount
!     call ESMF_AttributeGet(fieldlist(i), convention="NetCDF", purpose="FV3", &
!                    name="output_file", value=fld_outfilename, rc=rc)
!     print *,'in dyn bundle setup, i=',i,' fieldname=',trim(fieldnamelist(i)),' out filename=',trim(fld_outfilename)
!   enddo
   deallocate(axis_name)
   deallocate(all_axes)

 end subroutine fv_dyn_bundle_setup

 subroutine add_field_to_bundle(var_name,long_name,units,cell_methods, axes,dyn_grid, &
                                kstt,kend,dyn_bundle,output_file, range, l3Dvector, rcd)
   use esmf
   implicit none

   character(*), intent(in)             :: var_name, long_name, units, cell_methods
   integer, intent(in)                  :: axes(:)
   type(esmf_grid), intent(in)          :: dyn_grid
   integer, intent(in)                  :: kstt,kend
   type(esmf_fieldbundle),intent(inout) :: dyn_bundle
   character(*), intent(in)             :: output_file
   real, intent(in), optional           :: range(2)
   logical, intent(in), optional        :: l3Dvector
   integer, intent(out), optional       :: rcd
!
!*** local variable
   type(ESMF_Field)         :: field
   type(ESMF_DataCopy_Flag) :: copyflag=ESMF_DATACOPY_REFERENCE
   integer rc, i, j, idx
   real(4),dimension(:,:,:,:),pointer :: temp_r4d
   real(4),dimension(:,:,:),  pointer :: temp_r3d
   real(4),dimension(:,:),    pointer :: temp_r2d
   logical, save :: first=.true.
!
!*** create esmf field
   if( present(l3Dvector) ) then
     temp_r4d => windvect(1:3,isco:ieco,jsco:jeco,kstt:kend)
     call ESMF_LogWrite('create winde vector esmf field', ESMF_LOGMSG_INFO, rc=rc)
     if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
      line=__LINE__, &
      file=__FILE__)) &
      return  ! bail out
!jw      field = ESMF_FieldCreate(dyn_grid, temp_r4d, datacopyflag=ESMF_DATACOPY_VALUE,
     field = ESMF_FieldCreate(dyn_grid, temp_r4d, datacopyflag=ESMF_DATACOPY_REFERENCE, &
                            gridToFieldMap=(/2,3/), ungriddedLBound=(/1,kstt/), ungriddedUBound=(/3,kend/), &
                            name="windvector", indexFlag=ESMF_INDEX_DELOCAL, rc=rc)
     if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
      line=__LINE__, &
      file=__FILE__)) &
      return  ! bail out
     call ESMF_LogWrite('create winde vector esmf field', ESMF_LOGMSG_INFO, rc=rc)
     if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
      line=__LINE__, &
      file=__FILE__)) &
      return  ! bail out

     call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"output_file"/), rc=rc)
     call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='output_file',value=trim(output_file),rc=rc)

     call ESMF_FieldBundleAdd(dyn_bundle,(/field/), rc=rc)
     if( present(rcd)) rcd=rc
     return
   else if( kend>kstt ) then
     temp_r3d => buffer_dyn(isco:ieco,jsco:jeco,kstt:kend)
     field = ESMF_FieldCreate(dyn_grid, temp_r3d, datacopyflag=copyflag, &
                            name=var_name, indexFlag=ESMF_INDEX_DELOCAL, rc=rc)
   else if(kend==kstt) then
     temp_r2d => buffer_dyn(isco:ieco,jsco:jeco,kstt)
     field = ESMF_FieldCreate(dyn_grid, temp_r2d, datacopyflag=copyflag, &
                            name=var_name, indexFlag=ESMF_INDEX_DELOCAL, rc=rc)
   endif
!
!*** add field attributes
   call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"long_name"/), rc=rc)
   call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='long_name',value=trim(long_name),rc=rc)

   call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"units"/), rc=rc)
   call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='units',value=trim(units),rc=rc)

   call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"missing_value"/), rc=rc)
   call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='missing_value',value=real(missing_value,kind=4),rc=rc)

   call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"_FillValue"/), rc=rc)
   call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='_FillValue',value=real(missing_value,kind=4),rc=rc)

   call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"cell_methods"/), rc=rc)
   call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='cell_methods',value=trim(cell_methods),rc=rc)

   call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
        attrList=(/"output_file"/), rc=rc)
   call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
        name='output_file',value=trim(output_file),rc=rc)
!
!*** add vertical coord attribute:
   if( size(axes) > 2) then
     do i=3,size(axes)
       idx=0
       do j=1,size(all_axes)
         if (axes(i)==all_axes(j)) then
           idx=j
           exit
         endif
       enddo
       if (idx>0) then
         call ESMF_AttributeAdd(field, convention="NetCDF", purpose="FV3", &
           attrList=(/"ESMF:ungridded_dim_labels"/), rc=rc)
         if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
           line=__LINE__, &
           file=__FILE__)) &
           return  ! bail out
         call ESMF_AttributeSet(field, convention="NetCDF", purpose="FV3", &
           name="ESMF:ungridded_dim_labels", valueList=(/trim(axis_name(idx))/), rc=rc)
!         if( first ) then
!             print *,'add axis_name to field,',trim(axis_name(idx))
!         endif
         if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
           line=__LINE__, &
           file=__FILE__)) &
           return  ! bail out
       endif
     enddo
     first=.false.
   endif

!*** add field into bundle
   call ESMF_FieldBundleAdd(dyn_bundle,(/field/), rc=rc)
   if( present(rcd)) rcd=rc
!
 end subroutine add_field_to_bundle
!-------------------------------------------------------------------------------------
 subroutine find_outputname(module_name, field_name, output_name)
   character(*), intent(in)     :: module_name
   character(*), intent(in)     :: field_name
   character(*), intent(out)    :: output_name
!
   integer i,j,in_num, out_num
   integer tile_count
!
   tile_count=1
   in_num = find_input_field(module_name, field_name, tile_count)
!
   output_name=''
   do i=1, max_output_fields
     if(output_fields(i)%input_field == in_num) then
       output_name=output_fields(i)%output_name
       exit
     endif
   enddo
   if(output_name=='') then
     print *,'Error, cant find out put name, field_name=',trim(field_name),'in_num=',in_num
   endif

 end subroutine find_outputname

#endif

end module fv_nggps_diags_mod
