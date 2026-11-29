#include <define.h>

#ifdef LULCC
MODULE MOD_Lulcc_Reinit

!-----------------------------------------------------------------------
! !DESCRIPTION:
!  Re-initialize modules that cache grids, mappings, or patch-sized
!  data after LULCC has reloaded the land patch set.
!
!  This module is intended to be the single entry point for all
!  post-LULCC rebuilds.  Modules are added one by one as their
!  LULCC support is implemented.
!
!  Created by Hua Yuan, 11/2026
!-----------------------------------------------------------------------

   USE MOD_Precision
   IMPLICIT NONE
   SAVE

! PUBLIC MEMBER FUNCTIONS:
   PUBLIC :: LulccReinit

! PRIVATE MEMBER FUNCTIONS:

!-----------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------

   SUBROUTINE LulccReinit (jdate, month, itstamp, n_spinupcycle)

!-----------------------------------------------------------------------
! !DESCRIPTION:
!  Rebuild module states after LULCC.
!-----------------------------------------------------------------------

   USE MOD_Namelist, only: DEF_USE_SatelliteEmissivity, DEF_Aerosol_Readin, &
                           DEF_USE_OZONEDATA, DEF_USE_NITRIF, &
                           DEF_NDEP_FREQUENCY, DEF_USE_FIRE, &
                           DEF_CheckEquilibrium
   USE MOD_ParameterOptimization, only: ParaOptLulccReinit
   USE MOD_Aerosol, only: AerosolDepInit, AerosolDepReadin
   USE MOD_Ozone, only: init_ozone_data
   USE MOD_CheckEquilibrium, only: CheckEqb_init
#ifdef BGC
   USE MOD_NitrifData, only: init_nitrif_data
   USE MOD_NdepData, only: init_ndep_data_annually, init_ndep_data_monthly
   USE MOD_FireData, only: init_fire_data
   USE MOD_LightningData, only: init_lightning_data
#endif
#ifdef CROP
   USE MOD_CropReadin, only: CROP_readin
#endif
   USE MOD_Emissivity, only: EmissivityRebuildMapping, EmissivityReadin
   USE MOD_TimeManager, only: timestamp
   IMPLICIT NONE

   integer,         intent(in) :: jdate(3)
   integer,         intent(in) :: month
   type(timestamp), intent(in) :: itstamp
   integer,         intent(in) :: n_spinupcycle

      ! month, itstamp and n_spinupcycle are used by modules that need
      ! the current month/time or the spin-up cycle count.

      ! Baseflow scaling parameter
      CALL ParaOptLulccReinit ()

      ! Aerosol deposition
      IF (DEF_Aerosol_Readin) THEN
         CALL AerosolDepInit (lulcc_call=.true.)
         CALL AerosolDepReadin (jdate)
      ENDIF

      ! Ozone forcing
      IF (DEF_USE_OZONEDATA) THEN
         CALL init_ozone_data (jdate, lulcc_call=.true.)
      ENDIF

#ifdef BGC
      ! Nitrification
      IF (DEF_USE_NITRIF) THEN
         CALL init_nitrif_data (itstamp, lulcc_call=.true.)
      ENDIF

      ! Nitrogen deposition
      IF (DEF_NDEP_FREQUENCY == 1) THEN
         CALL init_ndep_data_annually (jdate(1), lulcc_call=.true.)
      ELSEIF (DEF_NDEP_FREQUENCY == 2) THEN
         CALL init_ndep_data_monthly (jdate(1), month, lulcc_call=.true.)
      ENDIF

      ! Fire and lightning
      IF (DEF_USE_FIRE) THEN
         CALL init_fire_data (jdate(1), lulcc_call=.true.)
         CALL init_lightning_data (jdate, lulcc_call=.true.)
      ENDIF
#endif

#ifdef CROP
      ! Crop static inputs
      CALL CROP_readin ()
#endif

      ! Equilibrium diagnostics
      IF (DEF_CheckEquilibrium) THEN
         CALL CheckEqb_init (n_spinupcycle, jdate(1), lulcc_call=.true.)
      ENDIF

      ! Satellite surface emissivity
      IF (DEF_USE_SatelliteEmissivity) THEN
         CALL EmissivityRebuildMapping ()
         CALL EmissivityReadin (jdate)
      ENDIF

      ! Add other modules here as their LULCC re-initialization
      ! support is implemented.

   END SUBROUTINE LulccReinit

!-----------------------------------------------------------------------

END MODULE MOD_Lulcc_Reinit
#endif
! ---------- EOP ------------
