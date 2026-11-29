#include <define.h>

MODULE MOD_Emissivity

!-----------------------------------------------------------------------
! !DESCRIPTION:
!  Read monthly climatology of satellite broadband surface emissivity
!  and map it to model patches.
!
!  The CAMEL data are stored in twelve monthly files:
!    CAM5K30BBECLIM_bbe_climatology_XXMonth_V003.nc
!  with the packed variable bbe_lw_clim_mean (scale_factor = 0.001).
!  The netCDF Fortran interface does not apply scale_factor/offset
!  automatically, so the packed values are converted explicitly.
!
!  Created by Hua Yuan, 11/2026
!-----------------------------------------------------------------------

   USE MOD_Precision
   USE MOD_Grid
   USE MOD_DataType
   USE MOD_SpatialMapping
   IMPLICIT NONE
   SAVE

! PUBLIC MEMBER FUNCTIONS:
   PUBLIC :: EmissivityInit
   PUBLIC :: EmissivityReadin
   PUBLIC :: EmissivityRebuildMapping

! PRIVATE MEMBER FUNCTIONS:

!-----------------------------------------------------------------------

   character(len=256) :: file_emissivity

   type(grid_type)             :: grid_emissivity
   type(block_data_real8_2d)   :: f_emiss
   type(spatial_mapping_type)  :: mg2p_emiss

   integer :: month_p = -1

CONTAINS

!-----------------------------------------------------------------------

   SUBROUTINE EmissivityInit ()

!-----------------------------------------------------------------------
! !DESCRIPTION:
!  Define the satellite emissivity grid and build the mapping from
!  grid cells to model patches.
!-----------------------------------------------------------------------

   USE MOD_Namelist
   USE MOD_NetCDFSerial
   USE MOD_NetCDFBlock
   USE MOD_LandPatch
   IMPLICIT NONE

   ! Local variables
   real(r8), allocatable :: lat(:), lon(:)
   character(len=2) :: cmonth

      write(cmonth,'(i2.2)') 1

      file_emissivity = trim(DEF_dir_runtime) // '/emissivity/' // &
         'CAM5K30BBECLIM_bbe_climatology_' // trim(cmonth) // 'Month_V003.nc'

      CALL ncio_read_bcast_serial (file_emissivity, 'latitude' , lat)
      CALL ncio_read_bcast_serial (file_emissivity, 'longitude', lon)

      CALL grid_emissivity%define_by_center (lat, lon)

      CALL allocate_block_data (grid_emissivity, f_emiss)

      CALL mg2p_emiss%build_arealweighted (grid_emissivity, landpatch)

      IF (allocated(lat)) deallocate(lat)
      IF (allocated(lon)) deallocate(lon)

      month_p = -1

   END SUBROUTINE EmissivityInit

!-----------------------------------------------------------------------

   SUBROUTINE EmissivityReadin (idate)

!-----------------------------------------------------------------------
! !DESCRIPTION:
!  Read the monthly satellite emissivity and map it to patches.
!-----------------------------------------------------------------------

   USE MOD_TimeManager
   USE MOD_NetCDFBlock
   USE MOD_Namelist
   USE MOD_SPMD_Task
   USE MOD_Block
   USE MOD_LandPatch, only: numpatch
   USE MOD_Vars_TimeInvariants, only: em_satellite
#ifdef RangeCheck
   USE MOD_RangeCheck
#endif
   IMPLICIT NONE

   integer, intent(in) :: idate(3)

   ! Local variables
   integer :: month, mday, iblkme, iblk, jblk
   character(len=2) :: cmonth

      CALL julian2monthday (idate(1), idate(2), month, mday)

      IF (month == month_p) RETURN
      month_p = month

      write(cmonth,'(i2.2)') month

      file_emissivity = trim(DEF_dir_runtime) // '/emissivity/' // &
         'CAM5K30BBECLIM_bbe_climatology_' // trim(cmonth) // 'Month_V003.nc'

      CALL ncio_read_block (file_emissivity, 'bbe_lw_clim_mean', &
                            grid_emissivity, f_emiss)

      IF (p_is_io) THEN

         ! The CAMEL variable is packed as unsigned short with
         ! scale_factor = 0.001 and _FillValue = 9999.  Water cells
         ! (camel_qflag = 0) are filled with 9999.  Replace invalid
         ! packed values by 960 (i.e., 0.96 after scaling) before the
         ! areal-weighted mapping, so that coastal patches are not
         ! contaminated by fill values.
         DO iblkme = 1, gblock%nblkme
            iblk = gblock%xblkme(iblkme)
            jblk = gblock%yblkme(iblkme)

            WHERE (f_emiss%blk(iblk,jblk)%val < 500._r8 .or. &
                   f_emiss%blk(iblk,jblk)%val > 1000._r8)
               f_emiss%blk(iblk,jblk)%val = 960._r8
            END WHERE
         ENDDO

         ! netCDF Fortran does not apply scale_factor automatically.
         CALL block_data_linear_transform (f_emiss, scl = 0.001_r8)

      ENDIF

      CALL mg2p_emiss%grid2pset (f_emiss, em_satellite)

      IF (p_is_worker .and. numpatch > 0) THEN

         WHERE (em_satellite < 0.5_r8 .or. em_satellite > 1.0_r8)
            em_satellite = 0.96_r8
         END WHERE

#ifdef RangeCheck
         CALL check_vector_data ('satellite emissivity [-]', em_satellite, &
                                 limits = (/0.5_r8, 1.0_r8/))
#endif

      ENDIF

   END SUBROUTINE EmissivityReadin

!-----------------------------------------------------------------------

   SUBROUTINE EmissivityRebuildMapping ()

!-----------------------------------------------------------------------
! !DESCRIPTION:
!  Rebuild the grid-to-patch mapping after LULCC has reloaded
!  landpatch.
!-----------------------------------------------------------------------

   USE MOD_LandPatch
   IMPLICIT NONE

      CALL mg2p_emiss%forc_free_mem ()

      CALL mg2p_emiss%build_arealweighted (grid_emissivity, landpatch)

      month_p = -1

   END SUBROUTINE EmissivityRebuildMapping

!-----------------------------------------------------------------------

END MODULE MOD_Emissivity
! ---------- EOP ------------
