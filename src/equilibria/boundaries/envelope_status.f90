module yaeos__equilibria_boundaries_status
   !! # Phase-boundary termination status
   !! Codes that tell why the continuation of a phase boundary ended.
   !!
   !! # Description
   !! A continuation can end because it reached a physical limit of the
   !! line (a critical point, the boundary of the composition range, the
   !! pressure limit) or because the numerical method could not continue
   !! (the first point did not converge, every reduced step was rejected,
   !! the step vanished). Envelope types store one of these codes in their
   !! `status` component, so callers do not have to infer the end from the
   !! last points. The values are `bind(c)` enumerators and are mirrored
   !! in the Python `yaeos.envelopes.EnvelopeStatus` enumeration.
   !!
   !! # Examples
   !! ```fortran
   !! env = px_envelope(model, z0, zi, 1, T, x_l0, w0, [1._pr], P0, a0, &
   !!                   ns0, dS0, 0._pr)
   !! if (env%status == envelope_critical) print *, "ended at a critical point"
   !! print *, envelope_status_name(env%status)
   !! ```
   implicit none

   private

   public :: envelope_running
   public :: envelope_critical
   public :: envelope_composition_limit
   public :: envelope_max_pressure
   public :: envelope_max_points
   public :: envelope_not_converged
   public :: envelope_step_rejected
   public :: envelope_stalled
   public :: envelope_user_stop
   public :: envelope_min_pressure
   public :: envelope_min_temperature
   public :: envelope_phase_fraction_limit
   public :: envelope_discontinuity
   public :: envelope_status_name

   enum, bind(c)
      enumerator :: envelope_running = 0
      !! The calculation has not finished (initial value).
      enumerator :: envelope_critical = 1
      !! The line ended at a critical point (binary Px lines).
      enumerator :: envelope_composition_limit = 2
      !! The feed reached the boundary of the composition range
      !! (a pure component in a binary system).
      enumerator :: envelope_max_pressure = 3
      !! The next point would exceed the maximum pressure.
      enumerator :: envelope_max_points = 4
      !! The maximum number of points was computed.
      enumerator :: envelope_not_converged = 5
      !! The first point did not converge or converged to the trivial
      !! solution; the line is empty.
      enumerator :: envelope_step_rejected = 6
      !! No reduced step gave an acceptable point (non-convergence, jump to
      !! another solution, or the trivial solution).
      enumerator :: envelope_stalled = 7
      !! The continuation step vanished.
      enumerator :: envelope_user_stop = 8
      !! A user-provided stop condition ended the line.
      enumerator :: envelope_min_pressure = 9
      !! The pressure fell below the lower limit.
      enumerator :: envelope_min_temperature = 10
      !! The line went to low temperatures with decreasing pressure.
      enumerator :: envelope_phase_fraction_limit = 11
      !! A phase fraction left the \([0, 1]\) range.
      enumerator :: envelope_discontinuity = 12
      !! The residuals are discontinuous just ahead (with `"stable"` root
      !! kinds, where the stable root of a phase switches): the steps shrank
      !! towards the discontinuity and the line ends at the last point
      !! before it. A solution on the other side belongs to another line.
   end enum

contains

   function envelope_status_name(status) result(name)
      !! # envelope_status_name
      !! Short lower-case name of a termination status.
      !!
      !! # Description
      !! Returns the name of the enumerator without the `envelope_` prefix,
      !! or `"unknown"` for a value outside the enumeration.
      !!
      !! # Examples
      !! ```fortran
      !! print *, envelope_status_name(envelope_critical) ! "critical"
      !! ```
      integer, intent(in) :: status !! Termination status code.
      character(len=:), allocatable :: name !! Name of the status.

      select case(status)
       case(envelope_running)
         name = "running"
       case(envelope_critical)
         name = "critical"
       case(envelope_composition_limit)
         name = "composition_limit"
       case(envelope_max_pressure)
         name = "max_pressure"
       case(envelope_max_points)
         name = "max_points"
       case(envelope_not_converged)
         name = "not_converged"
       case(envelope_step_rejected)
         name = "step_rejected"
       case(envelope_stalled)
         name = "stalled"
       case(envelope_user_stop)
         name = "user_stop"
       case(envelope_min_pressure)
         name = "min_pressure"
       case(envelope_min_temperature)
         name = "min_temperature"
       case(envelope_phase_fraction_limit)
         name = "phase_fraction_limit"
       case(envelope_discontinuity)
         name = "discontinuity"
       case default
         name = "unknown"
      end select
   end function envelope_status_name
end module yaeos__equilibria_boundaries_status
