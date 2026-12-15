program test_linalg_solve
   !! `solve_system` against LAPACK `dgesv`: random systems of every order
   !! from 1 to 70 (both the unblocked LU, up to order 64, and the `dgesv`
   !! branch), ties in the pivot column, and singular matrices, which must
   !! return the right-hand side unchanged as `dgesv` does.
   use yaeos__constants, only: pr
   use yaeos__math_linalg, only: solve_system
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: max_order = 70
   real(pr), parameter :: rel_tol = 1e-12_pr
   !! Agreement with `dgesv`. The test matrices are diagonally dominant
   !! (condition number of order 10), so two backward-stable solves agree
   !! to a few ulps; with the reference LAPACK they agree bitwise.

   real(pr), allocatable :: A(:, :), b(:), x(:), x_ref(:)
   real(pr) :: worst
   integer :: n, i

   write(*, *) test_title("solve_system")

   call random_seed(put=[(12345 + i, i=1,64)])
   worst = 0
   do n=1,max_order
      allocate(A(n, n), b(n))
      call random_number(A)
      call random_number(b)
      A = A - 0.5_pr
      do i=1,n
         A(i, i) = A(i, i) + n
      end do
      x = solve_system(A, b)
      x_ref = lapack_solve(A, b)
      worst = max(worst, maxval(abs(x - x_ref))/maxval(abs(x_ref)))
      deallocate(A, b)
   end do
   call assert(worst < rel_tol, "random systems agree with dgesv")

   ! Pivoting with ties in magnitude takes the first row, as dgesv.
   A = reshape([1._pr, -1._pr, 2._pr, 3._pr, 1._pr, 1._pr, 4._pr, 2._pr, &
      2._pr], [3, 3])
   b = [1._pr, 2._pr, 3._pr]
   x = solve_system(A, b)
   x_ref = lapack_solve(A, b)
   call assert(all(x == x_ref), "pivot ties: same solution as dgesv")

   ! The 2x2 systems of `intersects`: known solution (-4, 4.5).
   A = reshape([1._pr, 3._pr, 2._pr, 4._pr], [2, 2])
   x = solve_system(A, [5._pr, 6._pr])
   call assert(maxval(abs(x - [-4._pr, 4.5_pr])) < 1e-14_pr, "2x2 system")

   ! Singular matrices: a zero column, and an exact zero pivot after one
   ! elimination step. dgesv leaves b unchanged; so must solve_system.
   A = reshape([0._pr, 0._pr, 1._pr, 2._pr], [2, 2])
   b = [7._pr, 8._pr]
   call assert(all(solve_system(A, b) == b), "zero column returns b")
   call assert(all(lapack_solve(A, b) == b), "dgesv: zero column returns b")
   A = reshape([1._pr, 2._pr, 2._pr, 4._pr], [2, 2])
   call assert(all(solve_system(A, b) == b), "zero pivot returns b")
   call assert(all(lapack_solve(A, b) == b), "dgesv: zero pivot returns b")

contains

   function lapack_solve(A, b) result(x)
      !! Solution of A x = b by LAPACK dgesv (b if A is singular).
      real(pr), intent(in) :: A(:, :) !! Matrix, shape (n, n).
      real(pr), intent(in) :: b(:) !! Right-hand side, shape (n).
      real(pr) :: x(size(b))
      real(pr) :: lu(size(b), size(b))
      integer :: ipiv(size(b)), info
      interface
         subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import pr
            integer :: n, nrhs, lda, ldb, info
            real(pr) :: a(lda, n), b(ldb, nrhs)
            integer :: ipiv(n)
         end subroutine dgesv
      end interface
      lu = A
      x = b
      call dgesv(size(b), 1, lu, size(b), ipiv, x, size(b), info)
   end function lapack_solve
end program test_linalg_solve
