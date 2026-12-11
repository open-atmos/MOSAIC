
      subroutine mosaic_allocate_memory( initialize_flag )
!
! allocate arrays whose dimensions are set at run time
!
! initialize them to zero when initialize_flag > 0 (or is not present)
!

      use module_data_mosaic_main
      use module_data_mosaic_boxmod
      use module_data_mosaic_aero
      use module_data_mosaic_asecthp, only: &
          ibin_of_isize_itype, isize_of_ibin, itype_of_ibin, &
          itype_of_itype_md1md2, itype_md1_of_itype, itype_md2_of_itype, &
          lptr_bc_aer, lptr_ca_aer, lptr_cl_aer, lptr_co3_aer, &
          lptr_msa_aer, lptr_na_aer, lptr_nh4_aer, lptr_no3_aer, &
          lptr_oc_aer, lptr_oin_aer, lptr_so4_aer, &
          mastercompptr_aer, mprognum_aer, &
          maxd_acomp, maxd_aphase, maxd_asize, maxd_atype, maxd_atype_md1, maxd_atype_md2, &
          ncomp_aer, ncomp_plustracer_aer, &
          nsize_aer, &
          hyswptr_aer, massptr_aer, numptr_aer, waterptr_aer, &
          name_aer, &
          dens_aer, &
          dcen_sect, dcut_sect, dhi_sect, dlo_sect, &
          hygro_aer, mw_aer, &
          sigmag_aer, &
          volumcen_sect, volumcut_sect, volumhi_sect, volumlo_sect, &
          xcut_atype_md1, xcut_atype_md2

      implicit none

      integer, intent(in), optional :: initialize_flag


      allocate( lun_aer(naerbin) )
      allocate( lun_aer_status(naerbin) )

      allocate( aer_output(naerbin) )

      allocate( species(ntot_max) )

      allocate( cnn(ntot_max) )

      allocate( emission(ntot_max), emit(ntot_max) )

      !allocate( jaerosolstate(nbin_a_max) )
      !allocate( jaerosolstate_bgn(nbin_a_max) )
      !allocate( jphase(nbin_a_max) )
      !allocate( jhyst_leg(nbin_a_max) )

      !allocate( num_a(nbin_a_max) )
      !allocate( Dpgn_a(nbin_a_max) )
      !allocate( Dp_dry_a(nbin_a_max) )
      !allocate( Dp_wet_a(nbin_a_max) )
      !allocate( Dp_core_a(nbin_a_max) )
      !allocate( area_dry_a(nbin_a_max) )
      !allocate( area_wet_a(nbin_a_max) )
      !allocate( mass_dry_salt(nbin_a_max) )
      !allocate( mass_dry_a_bgn(nbin_a_max) )
      !allocate( mass_dry_a(nbin_a_max) )
      !allocate( mass_wet_a(nbin_a_max) )
      !allocate( mass_soluble_a(nbin_a_max) )
      !allocate( vol_dry_a(nbin_a_max) )
      !allocate( vol_wet_a(nbin_a_max) )
      !allocate( dens_dry_a_bgn(nbin_a_max) )
      !allocate( dens_dry_a(nbin_a_max) )
      !allocate( dens_wet_a(nbin_a_max) )
      !allocate( sigmag_a(nbin_a_max) )
      !allocate( water_a(nbin_a_max) )
      !allocate( water_a_hyst(nbin_a_max) )
      !allocate( water_a_up(nbin_a_max) )
      !allocate( pH(nbin_a_max) )
      !allocate( aer(naer,3,nbin_a_max) )
      !allocate( aer_sum(3,nbin_a_max) )
      !allocate( aer_percent(naer,3,nbin_a_max) )
      !allocate( electrolyte(nelectrolyte,3,nbin_a_max) )
      !allocate( electrolyte_sum(3,nbin_a_max) )
      !allocate( epercent(nelectrolyte,3,nbin_a_max) )
      !allocate( aH2O_a(nbin_a_max) )
      !allocate( DpmV(nbin_a_max) )
      !allocate( volume_a(nbin_a_max) )
      !allocate( volume_bin(nbin_a_max) )
      !allocate( kelvin(nbin_a_max) )
      !allocate( kel(ngas_volatile,nbin_a_max) )
      !allocate( ext_cross(nbin_a_max) )
      !allocate( scat_cross(nbin_a_max) )
      !allocate( asym_particle(nbin_a_max) )

      !allocate( idry_case3a(nbin_a_max) )
      !allocate( ieqblm_bin(nbin_a_max) )
      !allocate( integrate(ngas_volatile,3,nbin_a_max) )

      !allocate( Heff(ngas_volatile,nbin_a_max) )
      !allocate( kg(ngas_volatile,nbin_a_max) )
      !allocate( df_gas_s(ngas_volatile,nbin_a_max) )
      !allocate( df_gas_l(ngas_volatile,nbin_a_max) )
      !allocate( df_gas_o(ngas_volatile,nbin_a_max) )
      !allocate( df_gas(ngas_volatile,nbin_a_max) )
      !allocate( flux_s(ngas_volatile,nbin_a_max) )
      !allocate( flux_l(ngas_volatile,nbin_a_max) )
      !allocate( flux_o(ngas_volatile,nbin_a_max) )
      !allocate( flux(ngas_volatile,nbin_a_max) )
      !allocate( delta_nh3_max(nbin_a_max) )
      !allocate( delta_hno3_max(nbin_a_max) )
      !allocate( delta_hcl_max(nbin_a_max) )
      !allocate( volatile_s(ngas_volatile,nbin_a_max) )
      !allocate( phi_volatile_s(ngas_volatile,nbin_a_max) )
      !allocate( phi_volatile_l(ngas_volatile,nbin_a_max) )
      !allocate( phi_volatile_o(ngas_volatile,nbin_a_max) )
      !allocate( h_s_i_m(ngas_volatile,nbin_a_max) )

      !allocate( iter_MESA(nbin_a_max) )

      !allocate( growth_factor(nbin_a_max) )
      !allocate( MDRH(nbin_a_max) )
      !allocate( sigma_soln(nbin_a_max) )

      !allocate( ri_avg_a(nbin_a_max) )
      !allocate( ri_shell_a(nbin_a_max) )
      !allocate( ri_core_a(nbin_a_max) )

      !allocate( mc(Ncation,nbin_a_max) )
      !allocate( ma(Nanion,nbin_a_max) )
      !allocate( gam(nelectrolyte,nbin_a_max) )
      !allocate( gam_ratio(nbin_a_max) )
      !allocate( activity(nelectrolyte,nbin_a_max) )


      if (m_partmc_mosaic <= 0) then
! following only used for mosaic box-model (not for partmc-mosaic)

         allocate( nsize_aer( maxd_atype ) )
         allocate( ncomp_aer( maxd_atype ) )
         allocate( ncomp_plustracer_aer( maxd_atype ) )
         allocate( mastercompptr_aer(maxd_acomp, maxd_atype) )
         allocate( massptr_aer( maxd_acomp, maxd_asize, maxd_atype, maxd_aphase ) )
         
         allocate( waterptr_aer( maxd_asize, maxd_atype ) )
         allocate( hyswptr_aer( maxd_asize, maxd_atype ) )
         allocate( numptr_aer( maxd_asize, maxd_atype, maxd_aphase ) )
         
         allocate( mprognum_aer(maxd_asize,maxd_atype,maxd_aphase) )
         
         allocate( ibin_of_isize_itype( maxd_asize, maxd_atype ) )
         allocate( isize_of_ibin( nbin_a_max ) )
         allocate( itype_of_ibin( nbin_a_max ) )
         allocate( itype_of_itype_md1md2(maxd_atype_md1,maxd_atype_md2) )
         allocate( itype_md1_of_itype(maxd_atype) )
         allocate( itype_md2_of_itype(maxd_atype) )
         
         allocate( dens_aer( maxd_acomp, maxd_atype ) )
         allocate( mw_aer( maxd_acomp, maxd_atype ) )
         allocate( hygro_aer( maxd_acomp, maxd_atype ) )
         
         allocate( volumcut_sect( 0:maxd_asize, maxd_atype ) )
         allocate( volumcen_sect(   maxd_asize, maxd_atype ) )
         allocate( volumlo_sect(    maxd_asize, maxd_atype ) )
         allocate( volumhi_sect(    maxd_asize, maxd_atype ) )
         allocate( dcut_sect( 0:maxd_asize, maxd_atype ) )
         allocate( dcen_sect(   maxd_asize, maxd_atype ) )
         allocate( dlo_sect(    maxd_asize, maxd_atype ) )
         allocate( dhi_sect(    maxd_asize, maxd_atype ) )
         allocate( sigmag_aer(maxd_asize, maxd_atype) )
         
         allocate( xcut_atype_md1( 0:maxd_atype_md1 ) )
         allocate( xcut_atype_md2( 0:maxd_atype_md2 ) )
         
         allocate( name_aer( maxd_acomp, maxd_atype ) )
         
         allocate( lptr_so4_aer(maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_msa_aer(maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_no3_aer(maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_cl_aer( maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_co3_aer(maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_nh4_aer(maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_na_aer( maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_ca_aer( maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_oin_aer(maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_oc_aer( maxd_asize, maxd_atype, maxd_aphase) )
         allocate( lptr_bc_aer( maxd_asize, maxd_atype, maxd_aphase) )
         
      end if
      
      
      if ( present( initialize_flag ) ) then
         if (initialize_flag <= 0) return
      end if
      ! initialize the allocated arrays
      
      lun_aer = 0
      lun_aer_status = 0
      
      aer_output = '???'

      species = '???'

      cnn = 0.0

      emission = 0.0

      !jaerosolstate = 0
      !jaerosolstate_bgn = 0
      !jphase = 0
      !jhyst_leg = 0

      !num_a = 0.0
      !Dpgn_a = 0.0
      !Dp_dry_a = 0.0
      !Dp_wet_a = 0.0
      !Dp_core_a = 0.0
      !area_dry_a = 0.0
      !area_wet_a = 0.0
      !mass_dry_salt = 0.0
      !mass_dry_a_bgn = 0.0
      !mass_dry_a = 0.0
      !mass_wet_a = 0.0
      !mass_soluble_a = 0.0
      !vol_dry_a = 0.0
      !vol_wet_a = 0.0
      !dens_dry_a_bgn = 0.0
      !dens_dry_a = 0.0
      !dens_wet_a = 0.0
      !sigmag_a = 0.0
      !water_a = 0.0
      !water_a_hyst = 0.0
      !water_a_up = 0.0
      !pH = 0.0
      !aer = 0.0
      !aer_sum = 0.0
      !aer_percent = 0.0
      !electrolyte = 0.0
      !electrolyte_sum = 0.0
      !epercent = 0.0
      !aH2O_a = 0.0
      !DpmV = 0.0
      !volume_a = 0.0
      !volume_bin = 0.0
      !kelvin = 0.0
      !kel = 0.0
      !ext_cross = 0.0
      !scat_cross = 0.0
      !asym_particle = 0.0

      !idry_case3a = 0
      !ieqblm_bin = 0
      !integrate = 0

      !Heff = 0.0
      !kg = 0.0
      !df_gas_s = 0.0
      !df_gas_l = 0.0
      !df_gas_o = 0.0
      !df_gas = 0.0
      !flux_s = 0.0
      !flux_l = 0.0
      !flux_o = 0.0
      !flux = 0.0
      !delta_nh3_max = 0.0
      !delta_hno3_max = 0.0
      !delta_hcl_max = 0.0
      !volatile_s = 0.0
      !phi_volatile_s = 0.0
      !phi_volatile_l = 0.0
      !phi_volatile_o = 0.0
      !h_s_i_m = 0.0

      !iter_MESA = 0

      !growth_factor = 0.0
      !MDRH = 0.0
      !sigma_soln = 0.0

      !ri_avg_a = ( 0.0, 0.0 )
      !ri_shell_a = ( 0.0, 0.0 )
      !ri_core_a = ( 0.0, 0.0 )

      !mc = 0.0
      !ma = 0.0
      !gam = 0.0
      !gam_ratio = 0.0
      !activity = 0.0


      if (m_partmc_mosaic <= 0) then
! following only used for mosaic box-model (not for partmc-mosaic)

      nsize_aer = 0
      ncomp_aer = 0
      ncomp_plustracer_aer = 0
      mastercompptr_aer = 0
      massptr_aer = 0

      waterptr_aer = 0
      hyswptr_aer = 0
      numptr_aer = 0

      mprognum_aer = 0

      ibin_of_isize_itype = 0
      isize_of_ibin = 0
      itype_of_ibin = 0
      itype_of_itype_md1md2 = 0
      itype_md1_of_itype = 0
      itype_md2_of_itype = 0

      dens_aer = 0.0
      mw_aer = 0.0
      hygro_aer = 0.0

      volumcut_sect = 0.0
      volumcen_sect = 0.0
      volumlo_sect = 0.0
      volumhi_sect = 0.0
      dcut_sect = 0.0
      dcen_sect = 0.0
      dlo_sect = 0.0
      dhi_sect = 0.0
      sigmag_aer = 0.0

      xcut_atype_md1 = 0.0
      xcut_atype_md2 = 0.0

      name_aer = '???'

      lptr_so4_aer = 0
      lptr_msa_aer = 0
      lptr_no3_aer = 0
      lptr_cl_aer = 0
      lptr_co3_aer = 0
      lptr_nh4_aer = 0
      lptr_na_aer = 0
      lptr_ca_aer = 0
      lptr_oin_aer = 0
      lptr_oc_aer = 0
      lptr_bc_aer = 0

      end if


      return
      end subroutine mosaic_allocate_memory


      subroutine mosaic_deallocate_memory()
!
! deallocate the arrays that mosaic_allocate_memory allocates, so that a host
! model can free them, or call mosaic_allocate_memory again with larger
! dimensions, without listing MOSAIC's arrays itself
!
      use module_data_mosaic_main
      use module_data_mosaic_boxmod
      use module_data_mosaic_aero
      use module_data_mosaic_asecthp, only: &
          ibin_of_isize_itype, isize_of_ibin, itype_of_ibin, &
          itype_of_itype_md1md2, itype_md1_of_itype, itype_md2_of_itype, &
          lptr_bc_aer, lptr_ca_aer, lptr_cl_aer, lptr_co3_aer, &
          lptr_msa_aer, lptr_na_aer, lptr_nh4_aer, lptr_no3_aer, &
          lptr_oc_aer, lptr_oin_aer, lptr_so4_aer, &
          mastercompptr_aer, mprognum_aer, &
          maxd_acomp, maxd_aphase, maxd_asize, maxd_atype, maxd_atype_md1, maxd_atype_md2, &
          ncomp_aer, ncomp_plustracer_aer, &
          nsize_aer, &
          hyswptr_aer, massptr_aer, numptr_aer, waterptr_aer, &
          name_aer, &
          dens_aer, &
          dcen_sect, dcut_sect, dhi_sect, dlo_sect, &
          hygro_aer, mw_aer, &
          sigmag_aer, &
          volumcen_sect, volumcut_sect, volumhi_sect, volumlo_sect, &
          xcut_atype_md1, xcut_atype_md2

      implicit none

      if (allocated(lun_aer)) deallocate(lun_aer)
      if (allocated(lun_aer_status)) deallocate(lun_aer_status)
      if (allocated(aer_output)) deallocate(aer_output)
      if (allocated(species)) deallocate(species)
      if (allocated(cnn)) deallocate(cnn)
      if (allocated(emission)) deallocate(emission)
      if (allocated(emit)) deallocate(emit)
      if (allocated(nsize_aer)) deallocate(nsize_aer)
      if (allocated(ncomp_aer)) deallocate(ncomp_aer)
      if (allocated(ncomp_plustracer_aer)) deallocate(ncomp_plustracer_aer)
      if (allocated(mastercompptr_aer)) deallocate(mastercompptr_aer)
      if (allocated(massptr_aer)) deallocate(massptr_aer)
      if (allocated(waterptr_aer)) deallocate(waterptr_aer)
      if (allocated(hyswptr_aer)) deallocate(hyswptr_aer)
      if (allocated(numptr_aer)) deallocate(numptr_aer)
      if (allocated(mprognum_aer)) deallocate(mprognum_aer)
      if (allocated(ibin_of_isize_itype)) deallocate(ibin_of_isize_itype)
      if (allocated(isize_of_ibin)) deallocate(isize_of_ibin)
      if (allocated(itype_of_ibin)) deallocate(itype_of_ibin)
      if (allocated(itype_of_itype_md1md2)) deallocate(itype_of_itype_md1md2)
      if (allocated(itype_md1_of_itype)) deallocate(itype_md1_of_itype)
      if (allocated(itype_md2_of_itype)) deallocate(itype_md2_of_itype)
      if (allocated(dens_aer)) deallocate(dens_aer)
      if (allocated(mw_aer)) deallocate(mw_aer)
      if (allocated(hygro_aer)) deallocate(hygro_aer)
      if (allocated(volumcut_sect)) deallocate(volumcut_sect)
      if (allocated(volumcen_sect)) deallocate(volumcen_sect)
      if (allocated(volumlo_sect)) deallocate(volumlo_sect)
      if (allocated(volumhi_sect)) deallocate(volumhi_sect)
      if (allocated(dcut_sect)) deallocate(dcut_sect)
      if (allocated(dcen_sect)) deallocate(dcen_sect)
      if (allocated(dlo_sect)) deallocate(dlo_sect)
      if (allocated(dhi_sect)) deallocate(dhi_sect)
      if (allocated(sigmag_aer)) deallocate(sigmag_aer)
      if (allocated(xcut_atype_md1)) deallocate(xcut_atype_md1)
      if (allocated(xcut_atype_md2)) deallocate(xcut_atype_md2)
      if (allocated(name_aer)) deallocate(name_aer)
      if (allocated(lptr_so4_aer)) deallocate(lptr_so4_aer)
      if (allocated(lptr_msa_aer)) deallocate(lptr_msa_aer)
      if (allocated(lptr_no3_aer)) deallocate(lptr_no3_aer)
      if (allocated(lptr_cl_aer)) deallocate(lptr_cl_aer)
      if (allocated(lptr_co3_aer)) deallocate(lptr_co3_aer)
      if (allocated(lptr_nh4_aer)) deallocate(lptr_nh4_aer)
      if (allocated(lptr_na_aer)) deallocate(lptr_na_aer)
      if (allocated(lptr_ca_aer)) deallocate(lptr_ca_aer)
      if (allocated(lptr_oin_aer)) deallocate(lptr_oin_aer)
      if (allocated(lptr_oc_aer)) deallocate(lptr_oc_aer)
      if (allocated(lptr_bc_aer)) deallocate(lptr_bc_aer)

      return
      end subroutine mosaic_deallocate_memory
