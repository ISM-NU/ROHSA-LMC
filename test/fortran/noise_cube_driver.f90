! Checks of the noise-cube data term on a tiny cube, linked against the ROHSA-FITS objects that
! test/rohsa_noise_cube.jl builds. Prints "key value" lines; the Julia test asserts on them.
!   fd_*          cost and gradient against central finite differences, non-uniform sigma, one voxel with weight 0
!   const_*       a noise cube that repeats one noise map gives the cost, gradient and coarse weights of that map
!   zero_*, huge_*, inf_*  a voxel with sigma 0, 1e10 or +Inf does not move the cost or the gradient when its data change
program noise_cube_driver
  use, intrinsic :: ieee_arithmetic
  use mod_constants, only: xp
  use mod_array
  use mod_optimize
  use mod_functions
  implicit none

  integer, parameter :: nv = 24, ny = 4, nx = 4, ng = 2
  integer :: n_beta
  real(xp), dimension(:,:,:), allocatable :: cube, params, sigma, w_full
  real(xp), dimension(:,:), allocatable :: std_map, kernel
  real(xp), dimension(:), allocatable :: beta, g, g_ref
  real(xp) :: f, f_ref, u
  integer :: i, j, k, cm, seed_size
  integer, allocatable :: seed(:)

  call random_seed(size=seed_size)
  allocate(seed(seed_size))
  seed = 12345
  call random_seed(put=seed)

  allocate(kernel(3,3))
  kernel = 0._xp
  kernel(1,2) = -0.25_xp; kernel(2,1) = -0.25_xp; kernel(2,2) = 1._xp; kernel(2,3) = -0.25_xp; kernel(3,2) = -0.25_xp

  n_beta = 3*ng*ny*nx + ng
  allocate(cube(nv,ny,nx), params(3*ng,ny,nx), sigma(nv,ny,nx), std_map(ny,nx), beta(n_beta), g(n_beta), g_ref(n_beta))

  ! Broad lines (sigma >= 3.5 channels, centres 8..17): the +-5 sigma window covers every channel, so the
  ! cost is smooth under the small steps below.
  do j=1,nx
     do i=1,ny
        call random_number(u); params(1,i,j) = 3._xp + 2._xp*u
        call random_number(u); params(2,i,j) = 9._xp + 6._xp*u
        call random_number(u); params(3,i,j) = 3.6_xp + 1._xp*u
        call random_number(u); params(4,i,j) = 1._xp + 2._xp*u
        call random_number(u); params(5,i,j) = 10._xp + 6._xp*u
        call random_number(u); params(6,i,j) = 3.6_xp + 1._xp*u
     end do
  end do
  do j=1,nx
     do i=1,ny
        do k=1,nv
           call random_number(u)
           cube(k,i,j) = 4._xp*exp(-(real(k,xp)-12._xp)**2/(2._xp*16._xp)) + 0.3_xp*(u-0.5_xp)
           call random_number(u)
           sigma(k,i,j) = 0.5_xp + 1.5_xp*u
        end do
     end do
  end do
  sigma(7,2,3) = 0._xp
  call ravel_3D(params, beta, 3*ng, ny, nx)
  beta(n_beta-ng+1) = 4.0_xp
  beta(n_beta-ng+2) = 4.3_xp

  ! ---- finite differences, both cost routines
  do cm=1,2
     call weights_from(sigma)
     call cost(cm, beta, f, g)
     call fd_report(cm)
  end do

  ! ---- a constant noise cube equals the noise map it repeats
  do j=1,nx
     do i=1,ny
        call random_number(u)
        std_map(i,j) = 0.4_xp + u
        sigma(:,i,j) = std_map(i,j)
     end do
  end do
  do cm=1,2
     use_noise_cube = .false.
     call cost(cm, beta, f_ref, g_ref)
     call weights_from(sigma)
     call cost(cm, beta, f, g)
     write(*,'(A,I0,A,ES24.16)') "const_f_rel_", cm, " ", abs(f-f_ref)/abs(f_ref)
     write(*,'(A,I0,A,ES24.16)') "const_g_rel_", cm, " ", maxval(abs(g-g_ref))/maxval(abs(g_ref))
  end do
  call coarse_check()

  ! ---- voxels that carry no information
  call weights_from(sigma)
  call cost(2, beta, f_ref, g_ref)
  call zero_check("zero", 0._xp)
  call zero_check("huge", 1.e10_xp)
  call zero_check("inf", ieee_value(1._xp, ieee_positive_inf))

contains

  subroutine weights_from(s)
    real(xp), intent(in) :: s(:,:,:)
    real(xp), allocatable :: tmp(:,:,:)
    allocate(tmp(nv,ny,nx))
    tmp = s
    if (allocated(noise_w)) deallocate(noise_w)
    call noise_weights_full(tmp, noise_w)
    use_noise_cube = .true.
  end subroutine weights_from

  ! mode 1: f_g_cube_fast, mode 2: f_g_cube_fast_norm
  subroutine cost(mode, b, fv, gv)
    integer, intent(in) :: mode
    real(xp), intent(in) :: b(:)
    real(xp), intent(out) :: fv
    real(xp), intent(out) :: gv(:)
    real(xp), allocatable :: bb(:), gg(:)
    allocate(bb(n_beta), gg(n_beta))
    bb = b
    gg = 0._xp
    if (mode == 1) then
       call f_g_cube_fast(fv, gg, cube, bb, nv, ny, nx, ng, kernel, 1.3_xp, 0.7_xp, 1.1_xp, 0._xp, 0._xp, 20._xp, std_map)
    else
       call f_g_cube_fast_norm(fv, gg, cube, bb, nv, ny, nx, ng, kernel, 1.3_xp, 0.7_xp, 1.1_xp, 0._xp, 0._xp, 20._xp, std_map)
    end if
    gv = gg
  end subroutine cost

  subroutine fd_report(mode)
    integer, intent(in) :: mode
    real(xp), allocatable :: bp(:), bm(:), gfd(:)
    real(xp) :: fp, fm, h, dummy(n_beta)
    integer :: q
    allocate(bp(n_beta), bm(n_beta), gfd(n_beta))
    do q=1,n_beta
       h = 1.e-6_xp * max(1._xp, abs(beta(q)))
       bp = beta; bp(q) = bp(q) + h
       bm = beta; bm(q) = bm(q) - h
       call cost(mode, bp, fp, dummy)
       call cost(mode, bm, fm, dummy)
       gfd(q) = (fp - fm) / (2._xp*h)
    end do
    write(*,'(A,I0,A,ES24.16)') "fd_rel_", mode, " ", maxval(abs(gfd - g)) / maxval(abs(g))
    write(*,'(A,I0,A,ES24.16)') "fd_gmax_", mode, " ", maxval(abs(g))
  end subroutine fd_report

  ! Coarse-level weights of a cube that repeats a noise map, against the rule applied to the map:
  ! 1 / (sqrt(sum sigma^2) / N_children)^2 with N_children = (size / nside)^2.
  subroutine coarse_check()
    real(xp), allocatable :: wc(:,:,:)
    real(xp) :: acc, expect, worst
    integer :: n, p, a, b, y, x, kk
    worst = 0._xp
    do p=1,2
       n = ny / p
       allocate(wc(nv,p,p))
       call noise_weights_coarse(p, sigma, wc)
       do a=1,p
          do b=1,p
             acc = 0._xp
             do y=1,n
                do x=1,n
                   acc = acc + std_map(y+(a-1)*n, x+(b-1)*n)**2
                end do
             end do
             expect = 1._xp / (sqrt(acc)/real(n*n,xp))**2
             do kk=1,nv
                worst = max(worst, abs(wc(kk,a,b)-expect)/expect)
             end do
          end do
       end do
       deallocate(wc)
    end do
    write(*,'(A,ES24.16)') "const_coarse_rel ", worst
  end subroutine coarse_check

  ! Change the data of the voxel (5,3,2) by +40 where its sigma is s: the cost and gradient must not move.
  subroutine zero_check(label, s)
    character(len=*), intent(in) :: label
    real(xp), intent(in) :: s
    real(xp), allocatable :: s_cube(:,:,:)
    real(xp) :: f1
    real(xp), allocatable :: g1(:)
    allocate(s_cube(nv,ny,nx), g1(n_beta))
    s_cube = sigma
    s_cube(5,3,2) = s
    call weights_from(s_cube)
    call cost(2, beta, f_ref, g_ref)
    cube(5,3,2) = cube(5,3,2) + 40._xp
    call cost(2, beta, f1, g1)
    cube(5,3,2) = cube(5,3,2) - 40._xp
    write(*,'(A,A,ES24.16)') label, "_f_abs ", abs(f1-f_ref)
    write(*,'(A,A,ES24.16)') label, "_g_abs ", maxval(abs(g1-g_ref))
    ! the same shift on a voxel with an ordinary sigma must move the cost (the test can fail)
    call weights_from(sigma)
    call cost(2, beta, f_ref, g_ref)
    cube(5,3,2) = cube(5,3,2) + 40._xp
    call cost(2, beta, f1, g1)
    cube(5,3,2) = cube(5,3,2) - 40._xp
    write(*,'(A,A,ES24.16)') label, "_control_f_abs ", abs(f1-f_ref)
  end subroutine zero_check

end program noise_cube_driver
