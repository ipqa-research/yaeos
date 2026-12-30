module yaeos__math_linalg
   !! # Linear algebra helpers
   !! Dense linear solves, eigenproblems, and cubic-polynomial root utilities.
   !!
   !! # Description
   !! The module wraps LAPACK for linear systems and symmetric eigenproblems,
   !! and provides cubic-root solvers used by EOS implementations. `solve_system`
   !! solves \(Ax=b\); `eigen` computes eigenpairs of a real symmetric matrix.
   !!
   !! # Examples
   !! ```fortran
   !! x = solve_system(A, b)
   !! call eigen(A, values, vectors)
   !! ```
   use yaeos__constants, only: pr
   implicit none

contains
   function solve_system(a, b) result(x)
      !! Solve the dense linear system \(A x=b\) by LU factorization with
      !! partial pivoting.
      !!
      !! Systems up to order `max_unblocked_order` use `lu_solve`, an
      !! unblocked LU that follows the operation order of the reference
      !! LAPACK `dgesv`: for the small Newton systems of the phase-equilibria
      !! solvers the recursive reference `dgetrf2` costs about 1.3 to 2.6
      !! times more. Larger systems use LAPACK `dgesv`, which an optimized
      !! BLAS makes faster there.
      !!
      !! A singular matrix (an exactly zero pivot) returns `x = b`, as the
      !! previous `dgesv`-only version did; LAPACK's status is not returned
      !! to the caller.
      real(pr), intent(in) :: b(:) !! Right-hand-side vector.
      real(pr), intent(in) :: a(size(b), size(b)) !! Square coefficient matrix.
      integer, parameter :: dp = selected_real_kind(15)

      integer, parameter :: max_unblocked_order = 64
      !! Largest order solved with `lu_solve`. With the reference LAPACK
      !! `lu_solve` is faster at every order measured (n = 10 to 150); with
      !! OpenBLAS `dgesv` is faster from n ~ 40 on (single-threaded).

      real(pr) :: x(size(b))

      real(dp) :: a_lapack(size(b), size(b))
      real(dp) :: b_lapack(size(b))
      integer :: n
      integer :: nrhs
      integer :: lda
      integer :: ipiv(size(b))
      integer :: ldb
      integer :: info !! Solver status code.

      interface
         subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            !! # dgesv
            !!
            !! # Description
            !! LAPACK interface for dense linear solves using LU factorization.
            import dp
            integer :: n !! Order of the square coefficient matrix.
            integer :: nrhs !! Number of right-hand sides.
            real(dp) :: a(n, n) !! Coefficient matrix; overwritten by LU factors.
            integer :: lda !! Leading dimension of `a`.
            integer :: ipiv(n) !! Pivot indices from the factorization.
            real(dp) :: b(n) !! Right-hand side; overwritten by the solution.
            integer :: ldb !! Leading dimension of `b`.
            integer :: info !! LAPACK status code.
         end subroutine dgesv
      end interface

      n = size(a, dim=1)

      if (n <= max_unblocked_order) then
         x = lu_solve(a, b)
         return
      end if

      nrhs = 1
      lda = n
      ldb = n

      a_lapack = a
      b_lapack = b
      call dgesv(n, nrhs, a_lapack, lda, ipiv, b_lapack, ldb, info)

      x = b_lapack
   end function solve_system

   subroutine solve_system_columns(a, rhs)
      !! # solve_system_columns
      !! Solve \(A X = B\) for several right-hand sides sharing the same matrix.
      !!
      !! # Description
      !! LAPACK DGESV factors \(A\) once using LU with partial pivoting. For each
      !! column \(j\), it solves \(A x_j = b_j\) using those factors. Both arrays
      !! are overwritten. Pass copies if the original coefficients or right-hand
      !! sides are needed later, for instance to check the residual.
      !!
      !! The caller must supply a nonsingular square matrix and matching row
      !! counts. The wrapper keeps LAPACK's status local, so a singular matrix
      !! can leave the caller without a valid solution or a failure indication.
      !!
      !! # Examples
      !! Solve for two columns and check both against the original system:
      !! ```fortran
      !! program two_columns
      !!    use yaeos__constants, only: pr
      !!    use yaeos__math_linalg, only: solve_system_columns
      !!    implicit none
      !!    real(pr) :: a(2,2), b(2,2), factors(2,2), x(2,2)
      !!
      !!    a(:,1) = [3._pr, 1._pr]
      !!    a(:,2) = [1._pr, 2._pr]
      !!    b(:,1) = [5._pr, 5._pr]
      !!    b(:,2) = [5._pr, 0._pr]
      !!    factors = a
      !!    x = b
      !!    call solve_system_columns(factors, x)
      !!    if (maxval(abs(matmul(a,x) - b)) > 1.e-12_pr) error stop "Residual too large"
      !! end program two_columns
      !! ```
      real(pr), intent(inout) :: a(:,:)
      !! Shape (n,n). On return, stores the packed LU factors.
      real(pr), intent(inout) :: rhs(:,:)
      !! Shape (n,nrhs). Column j enters as b_j and returns as x_j on success.
      integer :: pivots(size(a,1))
      integer :: info

      interface
         subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            !! # dgesv
            !!
            !! # Description
            !! LAPACK interface for dense linear solves using LU factorization.
            import pr
            integer :: n !! Order of the square coefficient matrix.
            integer :: nrhs !! Number of right-hand sides.
            integer :: lda !! Leading dimension of `a`.
            integer :: ipiv(n) !! Pivot indices from the factorization.
            integer :: ldb !! Leading dimension of `b`.
            real(pr) :: a(lda, *) !! Coefficient matrix; overwritten by LU factors.
            real(pr) :: b(ldb, *) !! Right-hand sides; overwritten by the solution.
            integer :: info !! LAPACK status code.
         end subroutine dgesv
      end interface

      call dgesv(size(a,1), size(rhs,2), a, size(a,1), pivots, rhs, size(rhs,1), info)
   end subroutine solve_system_columns
   pure function lu_solve(a, b) result(x)
      !! Solve \(A x=b\) by unblocked LU factorization with partial
      !! (row) pivoting.
      !!
      !! The pivot is the first entry of largest magnitude in the column,
      !! the column below it is scaled by the reciprocal of the pivot unless
      !! the pivot is below `tiny`, and the triangular solves skip zero
      !! entries, as in the reference LAPACK `dgetrf2`, `dgetrs` and
      !! `dtrsm`. An exactly zero pivot (singular matrix) returns `x = b`.
      !!
      !! Reference: Golub and Van Loan, Matrix Computations, 4th ed.,
      !! algorithm 3.4.1 (Gaussian elimination with partial pivoting).
      real(pr), intent(in) :: b(:) !! Right-hand side, shape (n).
      real(pr), intent(in) :: a(size(b), size(b)) !! Matrix, shape (n, n).
      real(pr) :: x(size(b)) !! Solution, shape (n).

      real(pr) :: lu(size(b), size(b)) !! LU factors (L unit lower).
      real(pr) :: row(size(b)) !! Row buffer for the pivot swap.
      real(pr) :: amax !! Largest magnitude in the pivot column.
      real(pr) :: t !! Scalar buffer.
      integer :: n !! Order of the system.
      integer :: i, j, k !! Row and column indices.
      integer :: p !! Pivot row.

      n = size(b)
      lu = a
      x = b

      do j=1,n
         p = j
         amax = abs(lu(j, j))
         do i=j+1,n
            if (abs(lu(i, j)) > amax) then
               p = i
               amax = abs(lu(i, j))
            end if
         end do
         if (lu(p, j) == 0) then
            x = b
            return
         end if
         if (p /= j) then
            row = lu(j, :)
            lu(j, :) = lu(p, :)
            lu(p, :) = row
            t = x(j)
            x(j) = x(p)
            x(p) = t
         end if

         if (abs(lu(j, j)) >= tiny(1._pr)) then
            lu(j+1:n, j) = lu(j+1:n, j)*(1/lu(j, j))
         else
            lu(j+1:n, j) = lu(j+1:n, j)/lu(j, j)
         end if
         do k=j+1,n
            if (lu(j, k) /= 0) &
               lu(j+1:n, k) = lu(j+1:n, k) - lu(j, k)*lu(j+1:n, j)
         end do
      end do

      ! Forward substitution with the unit lower factor.
      do k=1,n
         if (x(k) /= 0) x(k+1:n) = x(k+1:n) - x(k)*lu(k+1:n, k)
      end do
      ! Back substitution with the upper factor.
      do k=n,1,-1
         if (x(k) /= 0) then
            x(k) = x(k)/lu(k, k)
            x(:k-1) = x(:k-1) - x(k)*lu(:k-1, k)
         end if
      end do
   end function lu_solve

   subroutine cubic_roots(parameters, real_roots, complex_roots, flag)
      !! # cubic_roots
      !!
      !! # Description
      !! Solve a real cubic polynomial with coefficients \((a,b,c,d)\).
      !!
      !! Uses the discriminant to distinguish three real roots, repeated real
      !! roots, and one real root with a complex-conjugate pair. Unused slots in
      !! the output arrays are set to NaN.
      use yaeos__auxiliar, only: sort
      real(pr), parameter :: pi=atan(1.0_pr) * 4.0_pr
      real(pr), intent(in) :: parameters(4) !! Polynomial coefficients \((a,b,c,d)\) in \(ax^3+bx^2+cx+d=0\).
      real(pr), intent(out) :: real_roots(3) !! Real roots; unused entries are NaN.
      complex(pr), intent(out) :: complex_roots(3) !! Reserved complex-root output; this solver currently leaves NaN sentinels.
      integer, intent(out) :: flag !! Root case: `0` repeated real roots, `1` one real plus conjugate pair, `-1` three distinct real roots.

      real(pr) :: p
      real(pr) :: q
      real(pr) :: u
      real(pr) :: v
      real(pr) :: nan
      real(pr) :: disc
      real(pr) :: theta

      nan = 0
      nan = nan/nan

      associate(&
         a => parameters(1), b => parameters(2), &
         c => parameters(3), d => parameters(4)&
         )

         p = c/a - b**2/(3*a**2)
         q = d/a - b*c/(3*a**2) + 2*b**3/(27*a**3)

         disc = q**2 + 4 * p**3 / 27
         real_roots = nan
         complex_roots = nan

         if (abs(disc) < 1e-15) then
            flag = 0
            real_roots(1) = 3*q/p
            real_roots(2) = -3*q/(2*p)
            real_roots(3) = real_roots(2)
         elseif (disc < 0) then
            flag = -1
            theta = acos(0.5_pr * 3 * q / p * sqrt(-3/p))
            real_roots(1) = 2 * sqrt(-p/3) * cos(theta/3)
            real_roots(2) = 2 * sqrt(-p/3) * cos((theta + 2*pi)/3)
            real_roots(3) = 2 * sqrt(-p/3) * cos((theta + 4*pi)/3)
            call sort(real_roots)
         elseif (disc > 0) then
            flag = 1
            u = ((-q + sqrt(disc))/2)
            v = ((-q - sqrt(disc))/2)

            u = sign(abs(u)**(1.0_pr/3.0_pr), u)
            v = sign(abs(v)**(1.0_pr/3.0_pr), v)
            real_roots(1) = u + v
         endif
         real_roots = real_roots - b/(3*a)
      end associate
   end subroutine cubic_roots

   subroutine cubic_roots_rosendo(parameters, real_roots, complex_roots, flag)
      !! # cubic_roots_rosendo
      !!
      !! # Description
      !! Solve a cubic polynomial using the trigonometric/Cardano formulation.
      !! This alternate implementation evaluates intermediate values in
      !! extended precision and returns real roots plus a root-case flag.
      use yaeos__auxiliar, only: sort
      real(pr), parameter :: pi=atan(1.0_pr) * 4.0_pr
      real(pr), intent(in) :: parameters(4) !! Coefficients \((a,b,c,d)\) of \(ax^3+bx^2+cx+d=0\).
      real(pr), intent(out) :: real_roots(3) !! Real roots; unused entries are not populated by this routine.
      complex(pr), intent(out) :: complex_roots(3) !! Present for interface compatibility; not assigned here.
      integer, intent(out) :: flag !! `-1` for three real roots, `1` for one real root.

      real(16) :: d1
      real(16) :: d2
      real(16) :: d3
      real(16) :: Q
      real(16) :: R !! Cardano intermediate \(R=(2d_1^3-9d_1d_2+27d_3)/54\) (not the gas constant).
      real(16) :: A
      real(16) :: B
      real(16) :: theta
      real(16) :: alp
      real(16) :: bet
      real(16) :: gam
      integer :: i !! Loop/index variable.

      d1 = parameters(2) / parameters(1)
      d2 = parameters(3) / parameters(1)
      d3 = parameters(4) / parameters(1)

      Q = (d1**2 - 3*d2) / 9.0_16
      R = (2*d1**3 - 9*d1*d2 + 27*d3) / 54.0_16

      if (R**2 <= Q**3) then
         theta = acos(R / sqrt(Q**3))

         real_roots(1) = -2 * sqrt(Q) * cos(theta / 3.0_16) - d1 / 3.0_16
         real_roots(2) = -2 * sqrt(Q) * cos((theta + 2 * pi) / 3.0_16) - d1 / 3.0_16
         real_roots(3) = -2 * sqrt(Q) * cos((theta - 2 * pi) / 3.0_16) - d1 / 3.0_16

         ! Correction??
         ! do i=1,100
         !    real_roots(1) = -d1 - (real_roots(2) + real_roots(3))
         !    real_roots(2) = (d2 - real_roots(1) * real_roots(3)) / (real_roots(1) + real_roots(3))
         !    real_roots(3) = -d3 / (real_roots(1) * real_roots(2))
         ! end do

         call sort(real_roots)
         flag = -1
      else
         A = - sign((abs(R) + sqrt(R**2 - Q**3))**(1.0_16/3.0_16), R)

         if (abs(A) < 1e-6) then
            A = 0.0_16
            B = 0.0_16
         else
            B = Q / A
         end if

         real_roots = (A + B) - d1 / 3.0_16
         flag = 1
      end if
   end subroutine

   subroutine eigen(A, eigenvalues, eigenvectors)
      !! # eigen
      !!
      !! # Description
      !! Calculate the eigenvalues and eigenvectors of a real symmetric matrix
      !! `A` using LAPACK's `dsyev`. The eigenvectors are stored in the columns
      !! of `eigenvectors`. The eigenvalues are stored in `eigenvalues`.
      !!
      !! # Examples
      !! ```fortran
      !! call eigen(A, lambda, vectors)
      !! ```
      !!
      !! # Notes
      !! The current implementation requests eigenvectors from LAPACK and
      !! assigns them to `eigenvectors`; provide this optional argument.

      ! use stdlib_linalg, only: eigh, linalg_state_type
      ! type(linalg_state_type) :: stat
      real(pr), intent(in out) :: A(:, :) !! Symmetric matrix; overwritten by LAPACK work data.
      real(pr), intent(out) :: eigenvalues(:) !! Eigenvalues in ascending order.
      real(pr), optional, intent(out) :: eigenvectors(:, :) !! Eigenvectors stored as columns.
      
      interface
         subroutine dsyev(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, INFO)
            !! LAPACK interface for a real symmetric eigenproblem.
            character(1) :: JOBZ !! Whether eigenvectors are computed.
            character(1) :: UPLO !! Triangle of the input matrix that is referenced.
            integer :: N !! Matrix order.
            double precision :: A(lda, *) !! Matrix/work array.
            integer :: lda !! Leading dimension of `A`.
            double precision :: W(*) !! Eigenvalues.
            double precision :: WORK(*) !! Workspace array.
            integer :: LWORK !! Workspace length.
            integer :: INFO !! LAPACK status code.
         end subroutine
      end interface
      integer :: istat
      real(pr) :: work(size(A, 1)*10) !! Numerical workspace.
      real(pr) :: Ain(size(A, 1), size(A, 1))
      integer :: n

      n = size(A, 1)
      Ain = A

      call dsyev(jobz='V', uplo='U', n=n, A=Ain, lda=n, w=eigenvalues, &
         work=work, lwork=size(work, 1), info=istat &
      )
      if (present(eigenvectors)) eigenvectors = Ain

      ! call eigh(&
      !    A=A, lambda=eigenvalues, vectors=eigenvectors, err=stat  &
      ! )
      
      ! if (.not. stat%ok()) then
      !    write(*, *) stat%print_msg()
      ! end if
   end subroutine

end module yaeos__math_linalg
