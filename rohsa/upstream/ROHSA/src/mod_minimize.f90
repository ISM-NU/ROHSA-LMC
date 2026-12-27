!! This module contains optimization subroutine and parametric model
module mod_minimize
  !! This module contains optimization subroutine and parametric model
  use mod_constants
  use mod_array
  use mod_optimize
  use mod_optimize_lym

  implicit none
  
  private

  public :: minimize_spec, minimize
  
contains

  subroutine minimize_spec(n, m, x, lb, ub, line, dim_v, n_gauss, maxiter, iprint)
    !! Minimize algorithn for a specturm
    implicit none      

    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: dim_v
    integer, intent(in) :: n_gauss, maxiter
    integer, intent(in) :: iprint

    real(xp), intent(in), dimension(:), allocatable :: lb, ub
    real(xp), intent(in), dimension(dim_v) :: line

    real(xp), intent(in), dimension(:), allocatable :: x
    
    real(xp)               :: factr, pgtol
    
    character(len=60)      :: task, csave
    logical                :: lsave(4)
    integer                :: isave(44)
    real(xp)               :: f
    real(xp)               :: dsave(29)
    integer,  dimension(:), allocatable  :: nbd, iwa
    real(xp), dimension(:), allocatable  :: g, wa
    integer :: ios

    real(xp), dimension(:), allocatable  :: residual
    integer :: tu
    logical :: tracing, traced_start
    
    !     Allocate dynamic arrays
    allocate(nbd(n), g(n))
    allocate(iwa(3*n))
    allocate(wa(2_8*m*n + 5_8*n + 11*m*m + 8*m)) ! 64-bit size: 2*m*n can exceed 2**31

    allocate(residual(dim_v))
    residual = 0._xp

    factr = 1.0d+7
    pgtol = 1.0d-5
    if (strict_stop_spec) then
       factr = 0._xp
       pgtol = 0._xp
    end if

    tracing = .false.
    traced_start = .false.
    if (len_trim(trace_prefix) > 0) then
       spec_calls = spec_calls + 1
       open(newunit=tu, file=trim(trace_prefix)//"_spec.trace", access="stream", form="unformatted", &
            status="unknown", position="append", action="write", iostat=ios)
       tracing = (ios == 0)
    end if

    ! Init nbd
    nbd = 2
    
    !     We now define the starting point.
    !     We start the iteration by initializing task.
    task = 'START'
    
    !     The beginning of the loop
    do while(task(1:2).eq.'FG'.or. task.eq.'NEW_X' .or. task.eq.'START') 
       
       !     This is the call to the L-BFGS-B code.
       call setulb (n, m, x, lb, ub, nbd, f, g, factr, pgtol, wa, iwa, task, iprint, csave, lsave, isave, dsave)
       
       if (task(1:2) .eq. 'FG') then          
          !     Compute function f and gradient g for the sample problem.
          call myresidual(x, line, residual, n_gauss, dim_v)
          f = myfunc_spec(residual)          
          call mygrad_spec(n_gauss, g, residual, x, dim_v)
          if (tracing .and. .not. traced_start) then
             write(tu) int(spec_calls,8), int(n,8), 0_8, 1_8, f, -1._xp, x(1:n)
             traced_start = .true.
          end if
          
       elseif (task(1:5) .eq. 'NEW_X') then
          if (tracing) write(tu) int(spec_calls,8), int(n,8), int(isave(30),8), int(isave(34),8), f, dsave(13), x(1:n)
          !        1) Terminate if the total number of f and g evaluations
          !             exceeds maxiter.
          if (isave(34) .ge. maxiter) &
               task='STOP: TOTAL NO. of f AND g EVALUATIONS EXCEEDS LIMIT'
          
          !        2) Terminate if  |proj g|/(1+|f|) < 1.0d-10.            
          if (dsave(13) .le. 1.d-10*(1.0d0 + abs(f))) &
               task='STOP: THE PROJECTED GRADIENT IS SUFFICIENTLY SMALL'
       endif
    !     end of loop do while       
    end do

    ! How this fit ended. Without this line nothing is printed when maxiter stops the fit (setulb is
    ! not called again), so a budget stop cannot be told from convergence or a line-search failure.
    write(*,'(a,i0,a,i0,a,i0,a,es14.6,a,es10.3,2a)') " lbfgsb_stop n=", n, " iter=", isave(30), " evals=", isave(34), &
         " f=", f, " projg=", dsave(13), " task=", trim(task)
    if (tracing) close(tu)

    deallocate(nbd, g)
    deallocate(iwa)
    deallocate(wa)
    deallocate(residual)
  end subroutine minimize_spec

  ! Minimize algorithn for a cube with regularization
  subroutine minimize(n, m, x, lb, ub, cube, n_gauss, dim_v, dim_y, dim_x, lambda_amp, lambda_mu, lambda_sig, &
       lambda_var_amp, lambda_var_mu, lambda_var_sig, lambda_lym_sig, maxiter, kernel, iprint, std_map, lym, c_lym)
    implicit none      

    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: dim_v, dim_y, dim_x
    integer, intent(in) :: n_gauss, maxiter
    integer, intent(in) :: iprint
    
    real(xp), intent(in) :: c_lym
    real(xp), intent(in) :: lambda_amp, lambda_mu, lambda_sig
    real(xp), intent(in) :: lambda_var_amp, lambda_var_mu, lambda_var_sig
    real(xp), intent(in) :: lambda_lym_sig
    real(xp), intent(in), dimension(:), allocatable :: lb, ub
    real(xp), intent(in), dimension(:,:,:), allocatable :: cube
    real(xp), intent(in), dimension(:,:), allocatable :: kernel
    real(xp), intent(in), dimension(:,:), allocatable :: std_map

    real(xp), intent(in), dimension(:), allocatable :: x

    logical, intent(in) :: lym !! if true --> activate 2-Gaussian decomposition for Lyman alpha nebula emission
    
    real(xp)               :: factr, pgtol
    
    character(len=60)      :: task, csave
    logical                :: lsave(4)
    integer                :: isave(44)
    real(xp)               :: f
    real(xp)               :: dsave(29)
    integer,  dimension(:), allocatable  :: nbd, iwa
    real(xp), dimension(:), allocatable  :: g, wa
    logical :: ckpt_done(size(checkpoint_at))
    integer :: tu
    logical :: tracing, traced_start, logged_start
    
    !     Allocate dynamic arrays
    allocate(nbd(n), g(n))
    allocate(iwa(3*n))
    allocate(wa(2_8*m*n + 5_8*n + 11*m*m + 8*m)) ! 64-bit size: 2*m*n can exceed 2**31

    ckpt_done = .false.
    f = 0._xp
    g = 0._xp
    factr = 1.0d+7
    pgtol = 1.0d-5
    if (strict_stop) then
       factr = 0._xp
       pgtol = 0._xp
    end if
    tracing = .false.
    traced_start = .false.
    logged_start = .false.
    if (len_trim(trace_prefix) > 0) call trace_open(tu, tracing, n, n_gauss, dim_y, dim_x)

    ! Init nbd
    nbd = 2
    
    !     We now define the starting point.
    !     We start the iteration by initializing task.
    task = 'START'
    
    !     The beginning of the loop
    do while(task(1:2).eq.'FG'.or. task.eq.'NEW_X' .or. task.eq.'START') 
       
       !     This is the call to the L-BFGS-B code.
       call setulb (n, m, x, lb, ub, nbd, f, g, factr, pgtol, wa, iwa, task, iprint, csave, lsave, isave, dsave)
       
       if (task(1:2) .eq. 'FG') then          
          !     Compute function f and gradient g for the sample problem.
          if (lym .eqv. .true.) then
             call f_g_cube_fast_lym(f, g, cube, x, dim_v, dim_y, dim_x, n_gauss, kernel, lambda_amp, lambda_mu, lambda_sig, &
                  lambda_var_amp, lambda_var_mu, lambda_var_sig, lambda_lym_sig, std_map, c_lym)
          else
             call f_g_cube_fast(f, g, cube, x, dim_v, dim_y, dim_x, n_gauss, kernel, lambda_amp, lambda_mu, lambda_sig, &
                  lambda_var_amp, lambda_var_mu, lambda_var_sig, std_map)
          end if
          if (grad_log .and. .not. logged_start) then
             ! The start point, before any step (iter 0, evals 1).
             call grad_log_line(x, g, lb, ub, n, n_gauss, 0, 1, f)
             logged_start = .true.
          end if
          if (tracing .and. .not. traced_start) then
             ! The start point (the coarser level's solution, or the user's init), before any step.
             write(tu) 0_8, 1_8, 0_8, 0_8, 0_8, 0_8, f, -1._xp, 0._xp, x(1:n)
             traced_start = .true.
          end if
          
       elseif (task(1:5) .eq. 'NEW_X') then
          if (tracing) write(tu) int(isave(30),8), int(isave(34),8), int(isave(36),8), int(isave(38),8), &
               int(isave(39),8), int(isave(26),8), f, dsave(13), dsave(14), x(1:n)
          if (ckpt_level_active .and. len_trim(checkpoint_prefix) > 0) &
               call write_checkpoints(x, n, n_gauss, dim_y, dim_x, f, isave(30), isave(34), dsave(13), ckpt_done)
          if (grad_log) call grad_log_line(x, g, lb, ub, n, n_gauss, isave(30), isave(34), f)
          !        1) Terminate if the total number of f and g evaluations
          !             exceeds maxiter.
          if (isave(34) .ge. maxiter) &
               task='STOP: TOTAL NO. of f AND g EVALUATIONS EXCEEDS LIMIT'
          
          !        2) Terminate if  |proj g|/(1+|f|) < 1.0d-10.            
          if (dsave(13) .le. 1.d-10*(1.0d0 + abs(f))) &
               task='STOP: THE PROJECTED GRADIENT IS SUFFICIENTLY SMALL'
       endif
    !     end of loop do while       
    end do

    ! How this fit ended. Without this line nothing is printed when maxiter stops the fit (setulb is
    ! not called again), so a budget stop cannot be told from convergence or a line-search failure.
    write(*,'(a,i0,a,i0,a,i0,a,es14.6,a,es10.3,2a)') " lbfgsb_stop n=", n, " iter=", isave(30), " evals=", isave(34), &
         " f=", f, " projg=", dsave(13), " task=", trim(task)
    if (tracing) close(tu)

    deallocate(nbd, g)
    deallocate(iwa)
    deallocate(wa)
  end subroutine minimize

  ! Gradient log (mod_array grad_log): one line per accepted iterate. x is in update()'s ravel order (3*n_gauss
  ! fastest: amplitude, centre, width of each Gaussian; then y, then x; then the n_gauss b_params). Projected
  ! component as L-BFGS-B's projgr for bounded variables: a negative gradient is clipped to x - u, a positive one
  ! to x - l.
  subroutine grad_log_line(x, g, lb, ub, n, n_gauss, iter, evals, f)
    implicit none
    integer, intent(in) :: n, n_gauss, iter, evals
    real(xp), intent(in) :: x(:), g(:), lb(:), ub(:)
    real(xp), intent(in) :: f
    real(xp) :: s2(4), p2(4), pinf(4), gi
    integer :: i, k

    s2 = 0._xp
    p2 = 0._xp
    pinf = 0._xp
    do i = 1, n
       if (i > n - n_gauss) then
          k = 4
       else
          k = mod(i - 1, 3) + 1
       end if
       gi = g(i)
       if (gi < 0._xp) then
          gi = max(x(i) - ub(i), gi)
       else
          gi = min(x(i) - lb(i), gi)
       end if
       s2(k) = s2(k) + g(i)**2
       p2(k) = p2(k) + gi**2
       pinf(k) = max(pinf(k), abs(gi))
    end do
    write(*,'(a,i0,a,i0,a,es22.15,a,4es11.4,a,4es11.4,a,4es11.4)') " gradlog iter=", iter, " evals=", evals, &
         " f=", f, " g2=", sqrt(s2), " pg2=", sqrt(p2), " pginf=", pinf
  end subroutine grad_log_line

  ! Optimiser trace (mod_array trace_prefix). File layout (stream, native endian): header int64 n_gauss, dim_y,
  ! dim_x, n; then records of int64 iter, evals, line-search evals of this iterate, free variables, active
  ! bounds, skipped BFGS updates; float64 f, projected gradient (inf-norm), step length; float64 x(n) in
  ! update()'s ravel order. The first record is the start point (iter 0, projected gradient -1).
  subroutine trace_open(u, ok, n, n_gauss, dim_y, dim_x)
    implicit none
    integer, intent(out) :: u
    logical, intent(out) :: ok
    integer, intent(in) :: n, n_gauss, dim_y, dim_x
    integer :: ios
    character(len=600) :: path

    write(path,'(a,a,i0,a,i0,a)') trim(trace_prefix), "_y", dim_y, "x", dim_x, ".trace"
    open(newunit=u, file=trim(path), access="stream", form="unformatted", status="replace", action="write", iostat=ios)
    if (ios /= 0) then
       print*, "trace: cannot open ", trim(path)
       ok = .false.
       return
    end if
    ok = .true.
    write(u) int(n_gauss,8), int(dim_y,8), int(dim_x,8), int(n,8)
  end subroutine trace_open


  ! Budget study: one trajectory line per accepted iterate, and the parameters at the requested evaluation
  ! counts (mod_array checkpoint_at). File layout (stream, native endian): int64 n_gauss, dim_y, dim_x, evals,
  ! iter; float64 f, projg; float64 x(n) in update()'s ravel order (3*n_gauss fastest, then y, then x; then the
  ! n_gauss b_params). RohsaLMC.read_rohsa_checkpoint reads it.
  subroutine write_checkpoints(x, n, n_gauss, dim_y, dim_x, f, iter, evals, projg, done)
    implicit none
    integer, intent(in) :: n, n_gauss, dim_y, dim_x, iter, evals
    real(xp), intent(in) :: x(:)
    real(xp), intent(in) :: f, projg
    logical, intent(inout) :: done(:)
    integer :: k, u, ios
    character(len=600) :: path

    write(*,'(a,i0,a,i0,a,es22.15,a,es10.3)') " trajectory iter=", iter, " evals=", evals, " f=", f, " projg=", projg
    do k = 1, size(checkpoint_at)
       if (checkpoint_at(k) <= 0 .or. done(k)) cycle
       if (evals < checkpoint_at(k)) cycle
       done(k) = .true.
       write(path,'(a,a,i0,a)') trim(checkpoint_prefix), "_e", checkpoint_at(k), ".ckpt"
       open(newunit=u, file=trim(path), access="stream", form="unformatted", status="replace", action="write", iostat=ios)
       if (ios /= 0) then
          print*, "checkpoint: cannot open ", trim(path)
          cycle
       end if
       write(u) int(n_gauss,8), int(dim_y,8), int(dim_x,8), int(evals,8), int(iter,8), f, projg, x(1:n)
       close(u)
       write(*,'(a,i0,a,i0,2a)') " checkpoint at=", checkpoint_at(k), " evals=", evals, " file=", trim(path)
    end do
  end subroutine write_checkpoints

end module mod_minimize
