#define MOSAIC_BOX
module module_mosaic_support
  !Purpose: This module contains subroutines which have codes which depend upon 
  !         the host code (CAM, WRF etc.). #defines are used to seprate codes
  !         which depends on the host code

#ifdef CAM
  use cam_logfile,           only: iulog
  use abortutils,            only: endrun
#endif
#ifdef MOSAIC_BOX
  use module_data_mosaic_asecthp, only: lunerr
  use module_peg_util, only: peg_error_fatal, peg_message
#endif

  implicit none
  private

  public:: mosaic_warn_mess
  public:: mosaic_err_mess
  public:: mosaic_diag_mess
  
  
contains

!----------------------------------------------------------------------
  subroutine mosaic_warn_mess(message)
    !Purpose: Print out warning messages from Mosaic code

    character(len=*), intent(in) :: message

    !Local variables
    character(len=16), parameter :: warn_str = 'MOSAIC WARNING: ' 
    character(len=500) :: str_to_prnt 

    str_to_prnt = warn_str // message

#ifdef CAM
   !write(iulog,*) trim(str_to_prnt) !BALLI -comment out to avoid exxcessive warning messages
#endif    
#ifdef MOSAIC_BOX
    call peg_message( lunerr, trim(str_to_prnt) )
#endif    
    
  end subroutine mosaic_warn_mess


!----------------------------------------------------------------------
  subroutine mosaic_diag_mess(counter, message)
    !Purpose: Count an event that MOSAIC recovers from, and print a warning
    !         for the first ndiag_print_max events of that kind only, so that
    !         a long host-model run is not flooded with messages

    use module_data_mosaic_aero, only: i8_diag, ndiag_print_max

    integer(i8_diag), intent(inout) :: counter
    character(len=*), intent(in) :: message

    counter = counter + 1
    if (counter <= ndiag_print_max) then
       call mosaic_warn_mess(message)
       if (counter == ndiag_print_max) &
            call mosaic_warn_mess('(no more messages of this kind will be printed)')
    end if

  end subroutine mosaic_diag_mess


!----------------------------------------------------------------------
  subroutine mosaic_err_mess(message)
    !Purpose: Print out fatal error messages from Mosaic code then abort

    character(len=*), intent(in) :: message

    !Local variables
    character(len=14), parameter :: err_str = 'MOSAIC ERROR: ' 
    character(len=500) :: str_to_prnt 

    str_to_prnt = err_str // message
    
#ifdef CAM
    call endrun( trim(adjustl(str_to_prnt)) )
#endif    
#ifdef MOSAIC_BOX
    call peg_error_fatal( lunerr, trim(str_to_prnt) )
#endif    

  end subroutine mosaic_err_mess


!----------------------------------------------------------------------
end module module_mosaic_support
