module yaeos__equilibria_flash_status
   !! # Flash termination status
   !! Codes that tell how a two-phase flash ended.
   !!
   !! # Description
   !! A flash can end with two phases in equilibrium, or without them for
   !! different reasons: the iteration converged to something that is not a
   !! split, it did not converge, or it produced NaN. [[EquilibriumState]]
   !! stores one of these codes in its `status` component, so callers do not
   !! have to infer the reason from `kind`, `P` or `beta`. The values are
   !! `bind(c)` enumerators and are mirrored in the Python
   !! `yaeos.FlashStatus` enumeration.
   !!
   !! `flash_trivial` and `flash_no_split` are the usual results for a feed
   !! with a single phase, but they do not prove that the feed is stable:
   !! another initialization can find a split. Only a stability analysis
   !! ([[min_tpd]]) tests it.
   !!
   !! # Examples
   !! ```fortran
   !! result = flash(model, z, T, p_spec=P)
   !! if (result%status == flash_not_converged) print *, "try another k0"
   !! print *, flash_status_name(result%status)
   !! ```
   implicit none

   private

   public :: flash_not_set
   public :: flash_split
   public :: flash_trivial
   public :: flash_no_split
   public :: flash_not_converged
   public :: flash_numerical_error
   public :: flash_status_name

   enum, bind(c)
      enumerator :: flash_not_set = 0
      !! No flash was calculated (initial value). It is the value in
      !! saturation points, and after a call with invalid specifications.
      enumerator :: flash_split = 1
      !! Two phases that fulfill the isofugacity criterion, with
      !! \(0 < \beta < 1\).
      enumerator :: flash_trivial = 2
      !! The iteration converged to two equal phases (\(K_i = 1\)).
      enumerator :: flash_no_split = 3
      !! The iteration converged, but there is no solution of the
      !! Rachford-Rice equation in \(0 < \beta < 1\) with its K-factors. In
      !! the second-order flash: the amount of one phase went to zero.
      enumerator :: flash_not_converged = 4
      !! The iterations ran out, there was no acceptable step, or the
      !! pressure of a flash at specified volume was not found.
      enumerator :: flash_numerical_error = 5
      !! The K-factors (or the gradient, in the second-order flash) are NaN.
   end enum

contains

   function flash_status_name(status) result(name)
      !! # flash_status_name
      !! Short lower-case name of a flash termination status.
      !!
      !! # Description
      !! Returns the name of the enumerator without the `flash_` prefix, or
      !! `"unknown"` for a value outside the enumeration.
      !!
      !! # Examples
      !! ```fortran
      !! print *, flash_status_name(flash_trivial) ! "trivial"
      !! ```
      integer, intent(in) :: status !! Termination status code.
      character(len=:), allocatable :: name !! Name of the status.

      select case(status)
       case(flash_not_set)
         name = "not_set"
       case(flash_split)
         name = "split"
       case(flash_trivial)
         name = "trivial"
       case(flash_no_split)
         name = "no_split"
       case(flash_not_converged)
         name = "not_converged"
       case(flash_numerical_error)
         name = "numerical_error"
       case default
         name = "unknown"
      end select
   end function flash_status_name
end module yaeos__equilibria_flash_status
