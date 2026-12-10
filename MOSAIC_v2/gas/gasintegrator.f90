      subroutine GasIntegrator(ntot,stot,t_in,t_out)
      use module_data_mosaic_main
      use module_data_mosaic_boxmod
      use module_data_mosaic_gas
      use module_data_mosaic_aero, only: ndiag_gas_dlsodes_fail,   &
                                         ndiag_gas_fail,           &
                                         mosaic_box_err_gas_fail
      use module_mosaic_support, only: mosaic_diag_mess, mosaic_flag_box

      implicit none

      integer ntot
      real(r8) :: stot(ngas_max), t_in, t_out
      character(len=100) :: tmp_str

! lsodes parameters
      integer itoler, itask, iopt, mf,   &
              nnz, lwm, nrdim, nidim
      parameter(itoler = 2, itask = 1, iopt = 1, mf = 222)
      parameter(nnz = ngas_max*ngas_max)
      parameter(lwm = 3*ngas_max*ngas_max + 12*ngas_max)
      parameter(nrdim = 20 + 9*ngas_max + lwm)
      parameter(nidim = 31 + ngas_max + ngas_max*ngas_max)

      real(r8) :: rwork(nrdim), atol(ngas_max)
      integer iwork(nidim), istate

!      dimension rwork(nrdim),iwork(nidim), atol(ngas_max)
      real(r8) :: rtol, t0, t1
      integer i, iflag
      external ode_gas,jac

! set LSODE parameters...
! relative tolerance
      rtol=1.e-6
!
! absolute tolerances for gas-phase species
      do i=1,ngas_max
        atol(i)=1.e+1	! [molec/cc]
      enddo

      rwork = 0d0
      iwork = 0

      iwork(6) = 1000
      iwork(7) = 1
      istate   = 1
      rwork(6) = dt_sec

      iflag = 0
      if(iflag .eq. 0)then
      call xsetf(iflag)
      endif

      t0 = 0.0
      t1 = dt_sec

      call DLSODES(ode_gas,ntot,stot,t0,t1,itoler,   &
       rtol,atol,itask,istate,iopt,rwork,nrdim,iwork,nidim,jac,mf)

!
! error message from LSODES...
      if(istate.lt.0)then
        write(tmp_str,'(a,i4,a)')'DLSODES failed, istate =',istate,   &
          ': calling DLSODE to solve this gas integration step'
        call mosaic_diag_mess( ndiag_gas_dlsodes_fail, trim(tmp_str) )
!
! reset time
        t0 = 0.0
        t1 = dt_sec
        istate = 1
!
        call MapGasSpecies(stot,0)	! map cnn into stot

        call DLSODE(ode_gas,ntot,stot,t0,t1,itoler,   &
        rtol,atol,itask,istate,iopt,rwork,nrdim,iwork,nidim,jac,22)

! error message from LSODE...
        if(istate.lt.0)then
! this used to stop the program. The gas-phase species are left as
! they were at the start of the step and the event is counted, so that
! one grid cell cannot end a host-model run.
        write(tmp_str,'(a,i4,a)')'DLSODE failed too, istate =',istate,   &
          ': gas-phase chemistry skipped for this step'
        call mosaic_diag_mess( ndiag_gas_fail, trim(tmp_str) )
        call mosaic_flag_box( mosaic_box_err_gas_fail )
        call MapGasSpecies(stot,0)	! map cnn into stot
        endif
!
      else
!        write(6,*)'successful solution from DLSODES'
      endif
!
! successful solution...
      if(istate.eq.2)then
        do i=1,ntot
        stot(i)=max(0.0d0,stot(i))
        enddo
      endif

      return
      end subroutine GasIntegrator
