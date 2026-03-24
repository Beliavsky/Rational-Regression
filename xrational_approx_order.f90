! fit rational polynomial models to data where the order of the numerator polynomial varies
! and the denominator order is fixed at 2
module kind_mod
implicit none
integer, parameter :: dp = kind(1.0d0)
end module kind_mod

module util_mod
use kind_mod, only: dp
implicit none
contains

subroutine set_seed(seed)
! initialize the Fortran random number generator from an integer seed
integer, intent(in) :: seed
integer :: nseed, i
integer, allocatable :: seedv(:)

call random_seed(size=nseed)
allocate(seedv(nseed))
do i = 1, nseed
   seedv(i) = mod(seed + 104729*i, huge(1) - 1)
   if (seedv(i) <= 0) seedv(i) = i
end do
call random_seed(put=seedv)
end subroutine set_seed

real(kind=dp) function normal_rand()
! return one N(0,1) random draw using the Box-Muller method
real(kind=dp) :: u1, u2, pi

pi = acos(-1.0_dp)
call random_number(u1)
call random_number(u2)
if (u1 < 1.0e-12_dp) u1 = 1.0e-12_dp
normal_rand = sqrt(-2.0_dp*log(u1))*cos(2.0_dp*pi*u2)
end function normal_rand

pure real(kind=dp) function rmse(yhat, y)
! compute root mean squared error between two vectors
real(kind=dp), intent(in) :: yhat(:), y(:)

rmse = sqrt(sum((yhat - y)**2)/real(size(y), dp))
end function rmse

pure real(kind=dp) function cubic_pos(x)
! return max(x,0)^3 for spline basis construction
real(kind=dp), intent(in) :: x

if (x > 0.0_dp) then
   cubic_pos = x**3
else
   cubic_pos = 0.0_dp
end if
end function cubic_pos

subroutine solve_linear(a_in, b_in, x, info)
! solve a square linear system by Gaussian elimination with partial pivoting
real(kind=dp), intent(in) :: a_in(:,:), b_in(:)
real(kind=dp), intent(out) :: x(:)
integer, intent(out) :: info

integer :: n, i, k, piv
real(kind=dp) :: a(size(a_in,1), size(a_in,2))
real(kind=dp) :: b(size(b_in))
real(kind=dp) :: factor, tmp
real(kind=dp) :: rowtmp(size(a_in,2))

n = size(b_in)
if (size(a_in,1) /= n .or. size(a_in,2) /= n .or. size(x) /= n) then
   info = -1
   return
end if

a = a_in
b = b_in
info = 0

do k = 1, n - 1
   piv = k
   do i = k + 1, n
      if (abs(a(i,k)) > abs(a(piv,k))) piv = i
   end do

   if (abs(a(piv,k)) < 1.0e-14_dp) then
      info = k
      return
   end if

   if (piv /= k) then
      rowtmp = a(k,:)
      a(k,:) = a(piv,:)
      a(piv,:) = rowtmp

      tmp = b(k)
      b(k) = b(piv)
      b(piv) = tmp
   end if

   do i = k + 1, n
      factor = a(i,k)/a(k,k)
      a(i,k:n) = a(i,k:n) - factor*a(k,k:n)
      b(i) = b(i) - factor*b(k)
   end do
end do

if (abs(a(n,n)) < 1.0e-14_dp) then
   info = n
   return
end if

x(n) = b(n)/a(n,n)
do i = n - 1, 1, -1
   x(i) = (b(i) - dot_product(a(i,i+1:n), x(i+1:n)))/a(i,i)
end do
end subroutine solve_linear

subroutine solve_least_squares(a, y, coef, lambda_diag)
! solve penalized least squares through the normal equations
real(kind=dp), intent(in) :: a(:,:), y(:)
real(kind=dp), intent(out) :: coef(:)
real(kind=dp), intent(in), optional :: lambda_diag(:)

integer :: m, i, info
real(kind=dp) :: ata(size(coef), size(coef))
real(kind=dp) :: aty(size(coef))

m = size(coef)
if (size(a,1) /= size(y) .or. size(a,2) /= m) then
   error stop 'solve_least_squares: dimension mismatch'
end if

ata = matmul(transpose(a), a)
aty = matmul(transpose(a), y)

if (present(lambda_diag)) then
   if (size(lambda_diag) /= m) then
      error stop 'solve_least_squares: bad lambda_diag size'
   end if
   do i = 1, m
      ata(i,i) = ata(i,i) + lambda_diag(i)
   end do
end if

call solve_linear(ata, aty, coef, info)
if (info /= 0) then
   error stop 'solve_least_squares: singular normal equations'
end if
end subroutine solve_least_squares

end module util_mod

module true_func_mod
use kind_mod, only: dp
implicit none
contains

real(kind=dp) function true_func_scalar(x, true_name, k, lam, c_lin, a_log, b_log)
! evaluate the selected noiseless true function at one x value
real(kind=dp), intent(in) :: x, k, lam, c_lin, a_log, b_log
character(len=*), intent(in) :: true_name
real(kind=dp) :: u

select case (trim(true_name))
case ('sin')
   true_func_scalar = sin(k*x)
case ('cos')
   true_func_scalar = cos(k*x)
case ('sinc')
   u = k*x
   if (abs(u) < 1.0e-12_dp) then
      true_func_scalar = 1.0_dp
   else
      true_func_scalar = sin(u)/u
   end if
case ('exp_decay_sin')
   true_func_scalar = exp(-lam*abs(x))*sin(k*x)
case ('linear_plus_sin')
   true_func_scalar = c_lin*x + sin(k*x)
case ('logistic')
   true_func_scalar = 1.0_dp/(1.0_dp + exp(-a_log*(x - b_log)))
case default
   error stop 'true_func_scalar: unknown true_name'
end select
end function true_func_scalar

subroutine fill_true_values(x, y, true_name, k, lam, c_lin, a_log, b_log)
! fill a vector with the noiseless true function values
real(kind=dp), intent(in) :: x(:), k, lam, c_lin, a_log, b_log
real(kind=dp), intent(out) :: y(size(x))
character(len=*), intent(in) :: true_name
integer :: i

do i = 1, size(x)
   y(i) = true_func_scalar(x(i), true_name, k, lam, c_lin, a_log, b_log)
end do
end subroutine fill_true_values

end module true_func_mod

module fit_mod
use kind_mod, only: dp
use util_mod, only: cubic_pos, solve_least_squares, solve_linear
implicit none
contains

subroutine scale_x(x, z)
! scale x affinely onto the interval [-1,1]
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(out) :: z(size(x))
real(kind=dp) :: xmin, xmax

xmin = minval(x)
xmax = maxval(x)
if (xmax <= xmin) then
   error stop 'scale_x: xmax <= xmin'
end if
z = 2.0_dp*(x - xmin)/(xmax - xmin) - 1.0_dp
end subroutine scale_x

subroutine fit_poly(z, y, deg, coef)
! fit a polynomial of degree deg to data by least squares
real(kind=dp), intent(in) :: z(:), y(:)
integer, intent(in) :: deg
real(kind=dp), intent(out) :: coef(deg + 1)

integer :: j
real(kind=dp) :: a(size(z), deg + 1)

do j = 0, deg
   a(:,j+1) = z**j
end do

call solve_least_squares(a, y, coef)
end subroutine fit_poly

subroutine eval_poly(z, coef, yhat)
! evaluate a polynomial fit on a vector of z values
real(kind=dp), intent(in) :: z(:), coef(:)
real(kind=dp), intent(out) :: yhat(size(z))

integer :: j, deg

deg = size(coef) - 1
yhat = 0.0_dp
do j = 0, deg
   yhat = yhat + coef(j+1)*z**j
end do
end subroutine eval_poly

subroutine rational_n2(z, theta, num_order, yhat, den)
! evaluate a rational model with numerator degree num_order and quadratic denominator
real(kind=dp), intent(in) :: z(:), theta(:)
integer, intent(in) :: num_order
real(kind=dp), intent(out) :: yhat(size(z)), den(size(z))

integer :: j
real(kind=dp) :: num(size(z)), den_safe(size(z))

if (size(theta) /= num_order + 3) then
   error stop 'rational_n2: bad theta size'
end if

num = 0.0_dp
do j = 0, num_order
   num = num + theta(j+1)*z**j
end do

den = 1.0_dp + theta(num_order+2)*z + theta(num_order+3)*z**2
den_safe = sign(max(abs(den), 1.0e-12_dp), den)

yhat = num/den_safe
end subroutine rational_n2

subroutine rational_residuals(z, y, theta, num_order, den_floor, penalty_weight, r)
! form residuals for rational fitting including a soft pole-avoidance penalty
real(kind=dp), intent(in) :: z(:), y(:), theta(:), den_floor, penalty_weight
integer, intent(in) :: num_order
real(kind=dp), intent(out) :: r(2*size(z))

integer :: n, i
real(kind=dp) :: yhat(size(z)), den(size(z))

n = size(z)
call rational_n2(z, theta, num_order, yhat, den)

r(1:n) = y - yhat
do i = 1, n
   r(n+i) = penalty_weight*max(0.0_dp, den_floor - abs(den(i)))
end do
end subroutine rational_residuals

subroutine rational_jacobian(z, y, theta, num_order, den_floor, penalty_weight, r, jac)
! approximate the Jacobian of the rational residual vector by finite differences
real(kind=dp), intent(in) :: z(:), y(:), theta(:), den_floor, penalty_weight
integer, intent(in) :: num_order
real(kind=dp), intent(in) :: r(:)
real(kind=dp), intent(out) :: jac(size(r), size(theta))

integer :: j
real(kind=dp) :: h
real(kind=dp) :: theta1(size(theta)), r1(size(r))

do j = 1, size(theta)
   theta1 = theta
   h = 1.0e-6_dp*(1.0_dp + abs(theta(j)))
   theta1(j) = theta1(j) + h
   call rational_residuals(z, y, theta1, num_order, den_floor, penalty_weight, r1)
   jac(:,j) = (r1 - r)/h
end do
end subroutine rational_jacobian

subroutine fit_rational_n2(z, y, num_order, theta0, den_floor, penalty_weight, theta, obj, iter_used)
! fit the rational model with a damped Gauss-Newton or Levenberg-Marquardt style iteration
real(kind=dp), intent(in) :: z(:), y(:), theta0(:), den_floor, penalty_weight
integer, intent(in) :: num_order
real(kind=dp), intent(out) :: theta(size(theta0)), obj
integer, intent(out) :: iter_used

integer, parameter :: max_iter = 200
integer :: iter, j, info, npar
real(kind=dp), parameter :: tol = 1.0e-10_dp
real(kind=dp) :: lambda, obj_new, step_norm
real(kind=dp), allocatable :: r(:), r_new(:), jac(:,:), a(:,:), g(:), rhs(:), delta(:), theta_new(:)

npar = size(theta0)
if (npar /= num_order + 3) then
   error stop 'fit_rational_n2: bad theta0 size'
end if

allocate(r(2*size(z)))
allocate(r_new(2*size(z)))
allocate(jac(2*size(z), npar))
allocate(a(npar, npar))
allocate(g(npar))
allocate(rhs(npar))
allocate(delta(npar))
allocate(theta_new(npar))

theta = theta0
lambda = 1.0e-3_dp

call rational_residuals(z, y, theta, num_order, den_floor, penalty_weight, r)
obj = dot_product(r, r)
iter_used = 0

do iter = 1, max_iter
   iter_used = iter

   call rational_jacobian(z, y, theta, num_order, den_floor, penalty_weight, r, jac)

   a = matmul(transpose(jac), jac)
   g = matmul(transpose(jac), r)
   do j = 1, npar
      a(j,j) = a(j,j) + lambda
   end do

   rhs = -g
   call solve_linear(a, rhs, delta, info)
   if (info /= 0) then
      lambda = min(lambda*10.0_dp, 1.0e12_dp)
      cycle
   end if

   step_norm = sqrt(sum(delta*delta))
   if (step_norm < tol*(1.0_dp + sqrt(sum(theta*theta)))) exit

   theta_new = theta + delta
   call rational_residuals(z, y, theta_new, num_order, den_floor, penalty_weight, r_new)
   obj_new = dot_product(r_new, r_new)

   if (obj_new < obj) then
      if (abs(obj - obj_new) < tol*(1.0_dp + obj)) then
         theta = theta_new
         obj = obj_new
         exit
      end if
      theta = theta_new
      r = r_new
      obj = obj_new
      lambda = max(lambda*0.3_dp, 1.0e-12_dp)
   else
      lambda = min(lambda*10.0_dp, 1.0e12_dp)
   end if
end do
end subroutine fit_rational_n2

subroutine make_knots(nknots, knots)
! create evenly spaced interior knots on [-1,1] for the spline basis
integer, intent(in) :: nknots
real(kind=dp), intent(out) :: knots(nknots)
integer :: j

do j = 1, nknots
   knots(j) = -1.0_dp + 2.0_dp*real(j, dp)/real(nknots + 1, dp)
end do
end subroutine make_knots

subroutine spline_basis(z, knots, b)
! build the cubic truncated-power spline design matrix
real(kind=dp), intent(in) :: z(:), knots(:)
real(kind=dp), intent(out) :: b(size(z), 4 + size(knots))
integer :: i, j, n, nknots

n = size(z)
nknots = size(knots)

b(:,1) = 1.0_dp
b(:,2) = z
b(:,3) = z**2
b(:,4) = z**3

do j = 1, nknots
   do i = 1, n
      b(i,4+j) = cubic_pos(z(i) - knots(j))
   end do
end do
end subroutine spline_basis

subroutine fit_penalized_cubic_spline(z, y, nknots, lambda, knots, coef)
! fit a penalized cubic regression spline with a ridge penalty on knot coefficients
real(kind=dp), intent(in) :: z(:), y(:), lambda
integer, intent(in) :: nknots
real(kind=dp), intent(out) :: knots(nknots), coef(4 + nknots)

real(kind=dp) :: b(size(z), 4 + nknots)
real(kind=dp) :: lambda_diag(4 + nknots)

call make_knots(nknots, knots)
call spline_basis(z, knots, b)

lambda_diag = 0.0_dp
if (nknots > 0) lambda_diag(5:4+nknots) = lambda

call solve_least_squares(b, y, coef, lambda_diag)
end subroutine fit_penalized_cubic_spline

subroutine eval_penalized_cubic_spline(z, knots, coef, yhat)
! evaluate the penalized cubic spline fit on a vector of z values
real(kind=dp), intent(in) :: z(:), knots(:), coef(4 + size(knots))
real(kind=dp), intent(out) :: yhat(size(z))

real(kind=dp) :: b(size(z), 4 + size(knots))

call spline_basis(z, knots, b)
yhat = matmul(b, coef)
end subroutine eval_penalized_cubic_spline

end module fit_mod

program main
use kind_mod, only: dp
use util_mod, only: set_seed, normal_rand, rmse
use true_func_mod, only: fill_true_values
use fit_mod, only: scale_x, fit_poly, eval_poly, rational_n2, fit_rational_n2, &
                   fit_penalized_cubic_spline, eval_penalized_cubic_spline
implicit none

integer, parameter :: n = 300
integer, parameter :: seed = 123
integer, parameter :: nknots = 10

integer, parameter :: min_num_order = 1
integer, parameter :: max_num_order = 12

real(kind=dp), parameter :: x_min = -4.0_dp
real(kind=dp), parameter :: x_max = 4.0_dp
real(kind=dp), parameter :: noise_sd = 0.15_dp

character(len=*), parameter :: true_name = 'sin'
real(kind=dp), parameter :: xk = 1.0_dp
real(kind=dp), parameter :: lam_true = 0.4_dp
real(kind=dp), parameter :: c_lin = 0.25_dp
real(kind=dp), parameter :: a_log = 1.0_dp
real(kind=dp), parameter :: b_log = 0.0_dp

real(kind=dp), parameter :: den_floor = 0.15_dp
real(kind=dp), parameter :: penalty_weight = 10.0_dp

real(kind=dp), parameter :: spline_lambda = 1.0e-3_dp

integer :: i, p, iter_rat, ifit, nfits
real(kind=dp) :: obj_rat, min_abs_den

real(kind=dp) :: x(n), z(n), y_true(n), y(n), y_spline(n)
real(kind=dp) :: knots(nknots), coef_spline(4 + nknots)

real(kind=dp), allocatable :: theta0(:), theta_rat(:), coef_poly(:)
real(kind=dp), allocatable :: y_rat(:), y_poly(:), den(:), rmse_mat(:,:)
integer, allocatable :: pvec(:)
call set_seed(seed)

do i = 1, n
   x(i) = x_min + (x_max - x_min)*real(i - 1, dp)/real(n - 1, dp)
end do

call fill_true_values(x, y_true, true_name, xk, lam_true, c_lin, a_log, b_log)

do i = 1, n
   y(i) = y_true(i) + noise_sd*normal_rand()
end do

call scale_x(x, z)

call fit_penalized_cubic_spline(z, y, nknots, spline_lambda, knots, coef_spline)
call eval_penalized_cubic_spline(z, knots, coef_spline, y_spline)

print *
print *, 'true function name: ', trim(true_name)
print *, 'xk             = ', xk
print *, 'lam_true       = ', lam_true
print *, 'c_lin          = ', c_lin
print *, 'a_log          = ', a_log
print *, 'b_log          = ', b_log
print *, 'noise_sd       = ', noise_sd
print *, 'min_num_order  = ', min_num_order
print *, 'max_num_order  = ', max_num_order
print *, 'denominator order fixed at 2'
print *

print *, 'fixed spline reference:'
print *, 'nknots             = ', nknots
print *, 'spline_lambda      = ', spline_lambda
print *, 'rmse vs true       = ', rmse(y_spline, y_true)
print *, 'rmse vs noisy data = ', rmse(y_spline, y)
print *

ifit = 0
nfits = max_num_order - min_num_order + 1
allocate (rmse_mat(nfits, 2), pvec(nfits))
do p = min_num_order, max_num_order
   ifit = ifit + 1
   pvec(ifit) = p
   allocate(theta0(p + 3))
   allocate(theta_rat(p + 3))
   allocate(coef_poly(p + 1))
   allocate(y_rat(n))
   allocate(y_poly(n))
   allocate(den(n))

   theta0 = 0.0_dp
   theta0(2) = 1.0_dp

   call fit_rational_n2(z, y, p, theta0, den_floor, penalty_weight, theta_rat, obj_rat, iter_rat)
   call rational_n2(z, theta_rat, p, y_rat, den)

   call fit_poly(z, y, p, coef_poly)
   call eval_poly(z, coef_poly, y_poly)

   min_abs_den = minval(abs(den))

   print *, '----------------------------------------'
   print *, 'numerator order p = ', p
   print *
   print *, 'rational fit with quadratic denominator:'
   print *, 'iterations                 = ', iter_rat
   print *, 'objective                  = ', obj_rat
   print *, 'theta = '
   print *, theta_rat
   print *, 'rmse vs true               = ', rmse(y_rat, y_true)
   print *, 'rmse vs noisy data         = ', rmse(y_rat, y)
   print *, 'min(abs(denominator))      = ', min_abs_den
   print *
   print *, 'polynomial fit of degree p:'
   print *, 'coef = '
   print *, coef_poly
   print *, 'rmse vs true               = ', rmse(y_poly, y_true)
   print *, 'rmse vs noisy data         = ', rmse(y_poly, y)
   print *
   print *, 'spline reference:'
   print *, 'rmse vs true               = ', rmse(y_spline, y_true)
   print *, 'rmse vs noisy data         = ', rmse(y_spline, y)
   rmse_mat(ifit, :) = [rmse(y_poly, y_true), rmse(y_poly, y)]
   print *
   deallocate (theta0, theta_rat, coef_poly, y_rat, y_poly, den)
end do
write (*,"(/,'RMSE',/,*(a14))") "order", "poly_true", "poly_data"
do ifit=1,nfits
   write (*,"(i14, *(f14.4))") pvec(ifit), rmse_mat(ifit, :)
end do
end program main
