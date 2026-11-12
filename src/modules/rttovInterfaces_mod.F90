
module rttovInterfaces_mod
  ! MODULE rttovInterfaces_mod (prefix='' category='9. Global interfaces')
  !
  ! :Purpose: To *include* all of the needed files containing the interfaces
  !           for the rttov library subroutines. This allows all other 
  !           files in MIDAS to be of the *f90* type (instead of *ftn90*),
  !           thus avoiding a pass through the pre-processor.
  !
implicit none
public

#include "rttov_coeffname.interface"

#include "rttov_alloc_transmission.interface"
#include "rttov_alloc_profiles.interface"
#include "rttov_alloc_radiance.interface"
#include "rttov_alloc_emis_refl.interface"
#include "rttov_alloc_direct.interface"
#include "rttov_alloc_tl.interface"
#include "rttov_alloc_ad.interface"
#include "rttov_alloc_k.interface"
#include "rttov_calc_emis_ir.interface"
#include "rttov_print_profile.interface"
#include "rttov_print_opts.interface"
#include "rttov_get_emis.interface"
#include "rttov_setup_emis_atlas.interface"
#include "rttov_read_coefs.interface"
#include "rttov_dealloc_coefs.interface"
#include "rttov_parallel_direct.interface"
#include "rttov_parallel_k.interface"
#include "rttov_direct.interface"
#include "rttov_tl.interface"
#include "rttov_ad.interface"
#include "rttov_user_check_options.interface"
#include "rttov_init_transmission.interface"
#include "rttov_init_profiles.interface"
#include "rttov_init_radiance.interface"

end module rttovInterfaces_mod
