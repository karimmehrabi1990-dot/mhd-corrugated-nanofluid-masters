! Steady 2D Laminar MHD Natural Convection of Al2O3-Water Nanofluid
! in a Corrugated Isosceles Triangular Enclosure (Body-Fitted psi-omega-theta Solver)
! Usage: ./build/mhd_triangular_solver [Ra] [Ha] [phi] [amp_A] [waves_lambda] [out_field_file]
program mhd_triangular_solver
  implicit none
  integer, parameter :: nx = 61, ny = 35
  double precision, parameter :: pi = 3.14159265358979323846d0
  integer :: i, j, iter, max_iter, nargs, u_out
  double precision :: ra, ha, phi, amp, waves, pr, dxi, deta
  double precision :: rho_r, cp_r, beta_r, mu_r, k_r, alpha_r, sig_r
  double precision :: omega_rel, err_t, err_p, nu_avg, psi_max
  double precision :: xi(nx), eta(ny), x(nx, ny), y(nx, ny)
  double precision :: jac(nx, ny), am(nx, ny), bm(nx, ny), gm(nx, ny), y_xi(nx, ny), y_eta(nx, ny)
  double precision :: psi(nx, ny), omg(nx, ny), th(nx, ny), th_old(nx, ny), psi_old(nx, ny)
  double precision :: uvel(nx, ny), vvel(nx, ny)
  character(len=128) :: arg, field_file

  ra = 1.0d5
  ha = 25.0d0
  phi = 0.04d0
  amp = 0.06d0
  waves = 3.0d0
  pr = 6.2d0
  max_iter = 4500
  omega_rel = 0.35d0
  field_file = ''

  nargs = command_argument_count()
  if (nargs >= 1) then
    call get_command_argument(1, arg); read(arg, *) ra
  end if
  if (nargs >= 2) then
    call get_command_argument(2, arg); read(arg, *) ha
  end if
  if (nargs >= 3) then
    call get_command_argument(3, arg); read(arg, *) phi
  end if
  if (nargs >= 4) then
    call get_command_argument(4, arg); read(arg, *) amp
  end if
  if (nargs >= 5) then
    call get_command_argument(5, arg); read(arg, *) waves
  end if
  if (nargs >= 6) then
    call get_command_argument(6, field_file)
  end if

  ! Al2O3-water effective property ratios
  rho_r = (1.0d0 - phi) + phi * (3970.0d0 / 997.1d0)
  cp_r  = (1.0d0 - phi) + phi * ((3970.0d0 * 765.0d0) / (997.1d0 * 4179.0d0))
  beta_r = ((1.0d0 - phi) + phi * ((3970.0d0 * 0.85d-5) / (997.1d0 * 2.1d-4))) / rho_r
  mu_r = 1.0d0 / ((1.0d0 - phi) ** 2.5d0)
  k_r = (40.0d0 + 2.0d0 * 0.613d0 - 2.0d0 * phi * (0.613d0 - 40.0d0)) / &
        (40.0d0 + 2.0d0 * 0.613d0 + phi * (0.613d0 - 40.0d0))
  alpha_r = k_r / cp_r
  sig_r = 1.0d0 - 1.5d0 * phi

  ! Build body-fitted algebraic grid for corrugated isosceles triangle
  dxi = 1.0d0 / dble(nx - 1)
  deta = 1.0d0 / dble(ny - 1)
  do i = 1, nx
    xi(i) = dble(i - 1) * dxi
  end do
  do j = 1, ny
    eta(j) = dble(j - 1) * deta
  end do

  do j = 1, ny
    do i = 1, nx
      x(i, j) = xi(i)
      y(i, j) = amp * (sin(pi * xi(i)) ** 2) * sin(2.0d0 * pi * waves * xi(i)) + &
                eta(j) * (0.5d0 * (1.0d0 - 2.0d0 * abs(xi(i) - 0.5d0)) + 0.02d0 - &
                          amp * (sin(pi * xi(i)) ** 2) * sin(2.0d0 * pi * waves * xi(i)))
    end do
  end do

  ! Compute metric coefficients (x_xi = 1, x_eta = 0)
  do j = 1, ny
    do i = 1, nx
      if (i == 1) then
        y_xi(i, j) = (y(2, j) - y(1, j)) / dxi
      else if (i == nx) then
        y_xi(i, j) = (y(nx, j) - y(nx - 1, j)) / dxi
      else
        y_xi(i, j) = (y(i + 1, j) - y(i - 1, j)) / (2.0d0 * dxi)
      end if
      if (j == 1) then
        y_eta(i, j) = (y(i, 2) - y(i, 1)) / deta
      else if (j == ny) then
        y_eta(i, j) = (y(i, ny) - y(i, ny - 1)) / deta
      else
        y_eta(i, j) = (y(i, j + 1) - y(i, j - 1)) / (2.0d0 * deta)
      end if
      jac(i, j) = max(y_eta(i, j), 1.0d-4)
      am(i, j) = y_eta(i, j) ** 2
      bm(i, j) = y_xi(i, j) * y_eta(i, j)
      gm(i, j) = 1.0d0 + y_xi(i, j) ** 2
    end do
  end do

  psi = 0.0d0
  omg = 0.0d0
  do j = 1, ny
    do i = 1, nx
      th(i, j) = 1.0d0 - eta(j)
    end do
  end do
  th(:, 1) = 1.0d0
  th(:, ny) = 0.0d0
  th(1, :) = 0.0d0
  th(nx, :) = 0.0d0

  ! Iterative coupled SOR solution of transformed (psi, omega, theta) equations
  do iter = 1, max_iter
    psi_old = psi
    th_old = th

    ! 1. Streamfunction Poisson equation
    do j = 2, ny - 1
      do i = 2, nx - 1
        call sor_poisson_cell(nx, ny, i, j, dxi, deta, am, bm, gm, jac, psi, omg(i, j), 1.2d0)
      end do
    end do
    psi(:, 1) = 0.0d0; psi(:, ny) = 0.0d0; psi(1, :) = 0.0d0; psi(nx, :) = 0.0d0

    ! 2. Velocity components u = d(psi)/dy, v = -d(psi)/dx
    do j = 2, ny - 1
      do i = 2, nx - 1
        uvel(i, j) = (psi(i, j + 1) - psi(i, j - 1)) / (2.0d0 * deta * jac(i, j))
        vvel(i, j) = -((psi(i + 1, j) - psi(i - 1, j)) / (2.0d0 * dxi) - &
                       (y_xi(i, j) / jac(i, j)) * (psi(i, j + 1) - psi(i, j - 1)) / (2.0d0 * deta))
      end do
    end do

    ! 3. Wall vorticity boundary conditions (Thom's formula)
    do i = 2, nx - 1
      omg(i, 1)  = -2.0d0 * gm(i, 1)  * psi(i, 2)      / ((jac(i, 1)  * deta) ** 2)
      omg(i, ny) = -2.0d0 * gm(i, ny) * psi(i, ny - 1) / ((jac(i, ny) * deta) ** 2)
    end do
    do j = 2, ny - 1
      omg(1, j)  = -2.0d0 * psi(2, j)      / (dxi * dxi)
      omg(nx, j) = -2.0d0 * psi(nx - 1, j) / (dxi * dxi)
    end do

    ! 4. Vorticity transport with buoyancy and horizontal Lorentz damping (-Ha^2 * Pr * d2(psi)/dx2)
    do j = 2, ny - 1
      do i = 2, nx - 1
        call update_vorticity_cell(nx, ny, i, j, dxi, deta, am, bm, gm, jac, y_xi, &
          uvel, vvel, psi, th, omg, pr * (mu_r / rho_r), ra * pr * beta_r, &
          (ha * ha) * pr * (sig_r / rho_r), omega_rel)
      end do
    end do

    ! 5. Energy equation
    do j = 2, ny - 1
      do i = 2, nx - 1
        call update_energy_cell(nx, ny, i, j, dxi, deta, am, bm, gm, jac, y_xi, &
          uvel, vvel, th, alpha_r, omega_rel)
      end do
    end do
    th(:, 1) = 1.0d0; th(:, ny) = 0.0d0; th(1, :) = 0.0d0; th(nx, :) = 0.0d0

    err_t = maxval(abs(th - th_old))
    err_p = maxval(abs(psi - psi_old))
    if (max(err_t, err_p) < 1.0d-6 .and. iter > 100) exit
  end do

  ! Compute average Nusselt number along heated wavy bottom wall
  nu_avg = 0.0d0
  do i = 2, nx - 1
    nu_avg = nu_avg + k_r * (-( -3.0d0 * th(i, 1) + 4.0d0 * th(i, 2) - th(i, 3)) / (2.0d0 * deta * jac(i, 1))) * &
             sqrt(1.0d0 + y_xi(i, 1) ** 2) * dxi
  end do
  psi_max = maxval(abs(psi))

  write(*, '(A,ES10.2,A,F6.1,A,F5.3,A,F5.3,A,F4.1,A,I5,A,F10.5,A,ES12.4)') &
    'Ra=', ra, ' Ha=', ha, ' phi=', phi, ' A=', amp, ' lam=', waves, &
    ' iters=', iter, ' Nu_avg=', nu_avg, ' psi_max=', psi_max

  if (len_trim(field_file) > 0) then
    u_out = 31
    open(unit=u_out, file=trim(field_file), status='replace', action='write')
    write(u_out, '(A)') '# x, y, psi, omega, theta'
    do i = 1, nx
      do j = 1, ny
        write(u_out, '(5(ES15.6,1X))') x(i, j), y(i, j), psi(i, j), omg(i, j), th(i, j)
      end do
      write(u_out, *)
    end do
    close(u_out)
  end if

contains

  subroutine sor_poisson_cell(mx, my, ii, jj, hx, hy, a, b, g, jc, p, src, wrel)
    integer, intent(in) :: mx, my, ii, jj
    double precision, intent(in) :: hx, hy, src, wrel
    double precision, intent(in) :: a(mx, my), b(mx, my), g(mx, my), jc(mx, my)
    double precision, intent(inout) :: p(mx, my)
    double precision :: denom, cross_t, rhs_t, pnew
    denom = 2.0d0 * a(ii, jj) / (hx * hx) + 2.0d0 * g(ii, jj) / (hy * hy)
    cross_t = -2.0d0 * b(ii, jj) * (p(ii + 1, jj + 1) - p(ii + 1, jj - 1) - p(ii - 1, jj + 1) + p(ii - 1, jj - 1)) / (4.0d0 * hx * hy)
    rhs_t = a(ii, jj) * (p(ii + 1, jj) + p(ii - 1, jj)) / (hx * hx) + &
            g(ii, jj) * (p(ii, jj + 1) + p(ii, jj - 1)) / (hy * hy) + cross_t + (jc(ii, jj) ** 2) * src
    pnew = rhs_t / max(denom, 1.0d-12)
    p(ii, jj) = (1.0d0 - wrel) * p(ii, jj) + wrel * pnew
  end subroutine sor_poisson_cell

  subroutine update_vorticity_cell(mx, my, ii, jj, hx, hy, a, b, g, jc, yx, u, v, p, t, w, diff_w, buoy_c, mhd_c, wrel)
    integer, intent(in) :: mx, my, ii, jj
    double precision, intent(in) :: hx, hy, diff_w, buoy_c, mhd_c, wrel
    double precision, intent(in) :: a(mx, my), b(mx, my), g(mx, my), jc(mx, my), yx(mx, my)
    double precision, intent(in) :: u(mx, my), v(mx, my), p(mx, my), t(mx, my)
    double precision, intent(inout) :: w(mx, my)
    double precision :: j2, dtdx, d2pdx2, adv_w, diff_num, denom, wnew
    j2 = jc(ii, jj) ** 2
    dtdx = (t(ii + 1, jj) - t(ii - 1, jj)) / (2.0d0 * hx) - (yx(ii, jj) / jc(ii, jj)) * (t(ii, jj + 1) - t(ii, jj - 1)) / (2.0d0 * hy)
    d2pdx2 = (p(ii + 1, jj) - 2.0d0 * p(ii, jj) + p(ii - 1, jj)) / (hx * hx)
    adv_w = u(ii, jj) * (w(ii + 1, jj) - w(ii - 1, jj)) / (2.0d0 * hx) + &
            ((v(ii, jj) - u(ii, jj) * yx(ii, jj)) / jc(ii, jj)) * (w(ii, jj + 1) - w(ii, jj - 1)) / (2.0d0 * hy)
    denom = diff_w * (2.0d0 * a(ii, jj) / (hx * hx) + 2.0d0 * g(ii, jj) / (hy * hy)) / j2
    diff_num = diff_w * (a(ii, jj) * (w(ii + 1, jj) + w(ii - 1, jj)) / (hx * hx) + &
                         g(ii, jj) * (w(ii, jj + 1) + w(ii, jj - 1)) / (hy * hy)) / j2
    wnew = (diff_num - adv_w + buoy_c * dtdx - mhd_c * d2pdx2) / max(denom, 1.0d-12)
    w(ii, jj) = (1.0d0 - wrel) * w(ii, jj) + wrel * wnew
  end subroutine update_vorticity_cell

  subroutine update_energy_cell(mx, my, ii, jj, hx, hy, a, b, g, jc, yx, u, v, t, diff_t, wrel)
    integer, intent(in) :: mx, my, ii, jj
    double precision, intent(in) :: hx, hy, diff_t, wrel
    double precision, intent(in) :: a(mx, my), b(mx, my), g(mx, my), jc(mx, my), yx(mx, my)
    double precision, intent(in) :: u(mx, my), v(mx, my)
    double precision, intent(inout) :: t(mx, my)
    double precision :: j2, adv_t, diff_num, denom, tnew
    j2 = jc(ii, jj) ** 2
    adv_t = u(ii, jj) * (t(ii + 1, jj) - t(ii - 1, jj)) / (2.0d0 * hx) + &
            ((v(ii, jj) - u(ii, jj) * yx(ii, jj)) / jc(ii, jj)) * (t(ii, jj + 1) - t(ii, jj - 1)) / (2.0d0 * hy)
    denom = diff_t * (2.0d0 * a(ii, jj) / (hx * hx) + 2.0d0 * g(ii, jj) / (hy * hy)) / j2
    diff_num = diff_t * (a(ii, jj) * (t(ii + 1, jj) + t(ii - 1, jj)) / (hx * hx) + &
                         g(ii, jj) * (t(ii, jj + 1) + t(ii, jj - 1)) / (hy * hy)) / j2
    tnew = (diff_num - adv_t) / max(denom, 1.0d-12)
    t(ii, jj) = min(1.0d0, max(0.0d0, (1.0d0 - wrel) * t(ii, jj) + wrel * tnew))
  end subroutine update_energy_cell

end program mhd_triangular_solver
