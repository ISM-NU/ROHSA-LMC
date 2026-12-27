!! This module contains tools (convolution/ravel) to manipulate 2D/3Darray 
module mod_array
  !! This module contains tools (convolution/ravel) to manipulate 2D/3Darray 
  use mod_constants
  implicit none

  private

  public :: convolution_2D_mirror, convolution_2D_mirror_adjoint, regul_gradient, ravel_2D, ravel_3D, unravel_3D, mean, std, std_2D, mean_2D, max_2D, ravel_3D_abs, unravel_3D_abs

  !! The smoothing term is 0.5*lambda*|D x|^2 with D = convolution_2D_mirror. Its gradient is
  !! lambda * D^T D x. The mirror padding makes D non-symmetric in the two outer rows and columns,
  !! so D D x (the original code) is wrong there (all pixels of a 4x4 level, 44% of a 16x16 one).
  !! .true. uses the exact adjoint; .false. keeps the original behaviour for comparison with old runs.
  logical, public :: regul_grad_adjoint = .false.

  !! Budget study switches (all off by default, so a run without them is unchanged).
  !! maxiter_last > 0: evaluation limit of the full-resolution level only; the coarser levels keep maxiter.
  !! checkpoint_at: evaluation counts of the full-resolution fit at which the parameters are written to
  !! <checkpoint_prefix>_e<evals>.ckpt (the first accepted iterate with at least that many evaluations,
  !! which is exactly the iterate a run with that limit would stop at). With checkpoint_prefix set, every
  !! accepted iterate of that level also prints one "trajectory" line (evaluations, cost, projected gradient).
  !! ckpt_level_active is set by mod_rohsa around the full-resolution update only.
  integer, public :: maxiter_last = 0
  integer, public :: checkpoint_at(64) = 0
  character(len=512), public :: checkpoint_prefix = ''
  logical, public :: ckpt_level_active = .false.

  !! Optimiser trace (opt-in, off unless trace_prefix is set; a run without it is unchanged). For a study of how
  !! two runs on nearly equal inputs move apart. Every regularised level (mod_minimize minimize) writes
  !! <trace_prefix>_y<dim_y>x<dim_x>.trace: a record at the start point and one per accepted iterate, each with
  !! the L-BFGS-B counters and the whole parameter vector in float64. Every spectrum fit (minimize_spec: the
  !! mean-spectrum initialisation and the level-0 fit) appends its start point and accepted iterates to
  !! <trace_prefix>_spec.trace, numbered by spec_calls. A 32 x 32 map with 16 Gaussians writes about 0.4 MB per
  !! iterate of its last level.
  character(len=512), public :: trace_prefix = ''
  integer, public :: spec_calls = 0
  !! strict_stop: the regularised levels (minimize) stop only on the evaluation limit, the driver's
  !! projected-gradient test, a failed line search, or a step that no longer lowers the cost at all (L-BFGS-B
  !! factr = 0, pgtol = 0 instead of 1e7 and 1e-5). For runs to a stationary point; off by default.
  logical, public :: strict_stop = .false.
  !! strict_stop_spec: the same for every spectrum fit (minimize_spec: the mean-spectrum initialisation and
  !! level 0), so the initialisation is fitted to a stationary point instead of stopping where the cost change
  !! first falls below factr * machine epsilon. Off by default.
  logical, public :: strict_stop_spec = .false.
  !! grad_log: every accepted iterate of a regularised level prints one line "gradlog iter= evals= f=" with the
  !! 2-norm of the raw gradient, the 2-norm and the largest component of the projected gradient (clipped to the
  !! distance to the bounds, as L-BFGS-B's projgr), each for the amplitude, centre and width blocks and for the
  !! shared mean widths (b_params). For studies of where a fit stops; off by default, output unchanged.
  logical, public :: grad_log = .false.

  !! Parameter upsampling between levels of the hierarchical descent (go_up_level in mod_functions). 'replicate'
  !! (default, the original behaviour) copies each parent pixel into its 2 x 2 children. 'bilinear' starts the next
  !! level from a cell-centred bilinear interpolation (go_up_level_bilinear). Any other value stops the run.
  character(len=16), public :: upsample = 'replicate'

  !! Live channel range (opt-in; off unless filename_range is set, and then a run without it is unchanged).
  !! In a mosaic whose pointings cover different channel ranges, the channels a pixel was not observed in hold a
  !! fill value (0), not a measurement. With a range file, the data term of pixel (y,x) uses only the channels
  !! range_lo(y,x)..range_hi(y,x) (1-based); range_lo > range_hi means the pixel has no data at all. Two integer
  !! maps instead of a weight cube: the observed channels of a pixel are contiguous in such mosaics.
  !! range_lo/range_hi hold the ranges of the level being fitted; mod_rohsa sets them before each update.
  character(len=512), public :: filename_range = ''
  logical, public :: use_range = .false.
  integer, public, dimension(:,:), allocatable :: range_lo, range_hi
  
  
contains

  subroutine convolution_2D_mirror(image, conv, dim_y, dim_x, kernel, dim_k)
    implicit none

    real(xp), intent(in), dimension(:,:), allocatable :: image
    real(xp), intent(inout), dimension(:,:), allocatable :: conv
    real(xp), intent(in), dimension(:,:), allocatable :: kernel
    integer, intent(in) :: dim_y, dim_x, dim_k

    integer :: i, j, m, n, kc
    real(xp) :: acc
    real(xp), dimension(:,:), allocatable :: extended

    ! Only the interior points are convolved: they are the only ones kept,
    ! and their neighbours are always inside the padded array, so no bounds
    ! test is needed. The terms are added in the same order as before.
    ! Columns are independent and run in parallel with OpenMP.
    allocate(extended(dim_y+4, dim_x+4))
    ! Zero fill and interior copy are full-size array passes: OpenMP over columns.
    !$omp parallel do schedule(static)
    do j=1, dim_x+4
       extended(:,j) = 0._xp
    end do
    !$omp end parallel do

    !$omp parallel do private(i) schedule(static)
    do j=1, dim_x
       do i=1, dim_y
          extended(2+i,2+j) = image(i,j)
       end do
    end do
    !$omp end parallel do

    do j=1, 2
       do i=1, dim_y
          extended(2+i,j) = image(i,j);
       end do
    end do
    
    do i=1, 2
       do j=1, dim_x
          extended(i,2+j) = image(i,j);
       end do
    end do

    do j=dim_x+1, dim_x+2
       do i=1, dim_y
          extended(2+i,2+j) = image(i,j-2)
       end do
    end do

    do j=1, dim_x
       do i=dim_y+1, dim_y+2
          extended(2+i,2+j) = image(i-2,j)
       end do
    end do
    
    kc = dim_k / 2 + 1

    !$omp parallel do private(i, m, n, acc) schedule(static)
    do j=1, dim_x
       do i=1, dim_y
          acc = 0._xp
          do m=1, dim_k
             do n=1, dim_k
                acc = acc + extended(2+i+(m-kc), 2+j+(n-kc)) * kernel(dim_k-m+1, dim_k-n+1)
             end do
          end do
          conv(i,j) = acc
       end do
    end do
    !$omp end parallel do

  end subroutine convolution_2D_mirror

  !! out = D^T u, the exact adjoint of convolution_2D_mirror (same padding, same kernel).
  subroutine convolution_2D_mirror_adjoint(u, out, dim_y, dim_x, kernel, dim_k)
    implicit none

    real(xp), intent(in), dimension(:,:), allocatable :: u
    real(xp), intent(inout), dimension(:,:), allocatable :: out
    real(xp), intent(in), dimension(:,:), allocatable :: kernel
    integer, intent(in) :: dim_y, dim_x, dim_k

    integer :: i, j, m, n, kc, p, q
    real(xp) :: acc
    real(xp), dimension(:,:), allocatable :: v

    kc = dim_k / 2 + 1
    ! v = C^T u on the padded grid: the forward pass reads extended(2+i+(m-kc), 2+j+(n-kc)) for output (i,j).
    allocate(v(dim_y+4, dim_x+4))
    !$omp parallel do private(p, q, m, n, i, j, acc) schedule(static)
    do q=1, dim_x+4
       do p=1, dim_y+4
          acc = 0._xp
          do m=1, dim_k
             do n=1, dim_k
                i = p - 2 - (m-kc)
                j = q - 2 - (n-kc)
                if (i >= 1 .and. i <= dim_y .and. j >= 1 .and. j <= dim_x) then
                   acc = acc + u(i,j) * kernel(dim_k-m+1, dim_k-n+1)
                end if
             end do
          end do
          v(p,q) = acc
       end do
    end do
    !$omp end parallel do

    ! P^T: fold every padded cell back onto the image pixel it copies (same loops as the padding in
    ! convolution_2D_mirror; the corner cells stay zero there and get no gradient).
    !$omp parallel do private(i) schedule(static)
    do j=1, dim_x
       do i=1, dim_y
          out(i,j) = v(2+i,2+j)
       end do
    end do
    !$omp end parallel do
    do j=1, 2
       do i=1, dim_y
          out(i,j) = out(i,j) + v(2+i,j)
       end do
    end do
    do i=1, 2
       do j=1, dim_x
          out(i,j) = out(i,j) + v(i,2+j)
       end do
    end do
    do j=dim_x+1, dim_x+2
       do i=1, dim_y
          out(i,j-2) = out(i,j-2) + v(2+i,2+j)
       end do
    end do
    do j=1, dim_x
       do i=dim_y+1, dim_y+2
          out(i-2,j) = out(i-2,j) + v(2+i,2+j)
       end do
    end do
    deallocate(v)
  end subroutine convolution_2D_mirror_adjoint

  !! Second pass of the smoothing-term gradient: D^T applied to conv = D x (exact) or, by default,
  !! D applied again (the original ROHSA code; see regul_grad_adjoint).
  subroutine regul_gradient(conv, out, dim_y, dim_x, kernel, dim_k)
    implicit none
    real(xp), intent(in), dimension(:,:), allocatable :: conv
    real(xp), intent(inout), dimension(:,:), allocatable :: out
    real(xp), intent(in), dimension(:,:), allocatable :: kernel
    integer, intent(in) :: dim_y, dim_x, dim_k
    if (regul_grad_adjoint) then
       call convolution_2D_mirror_adjoint(conv, out, dim_y, dim_x, kernel, dim_k)
    else
       call convolution_2D_mirror(conv, out, dim_y, dim_x, kernel, dim_k)
    end if
  end subroutine regul_gradient


  ! Return a contiguous flattened 1D array from a 2D array
  subroutine ravel_2D(map, vector, dim_y, dim_x)
    implicit none

    integer, intent(in) :: dim_y, dim_x
    real(xp), intent(in), dimension(:,:), allocatable :: map
    real(xp), intent(inout), dimension(:), allocatable :: vector

    integer :: j, k, i__

    i__ = 1
    
    do k=1, dim_x
       do j=1, dim_y
             vector(i__) = map(j,k)
             i__ = i__ + 1
       end do
    end do
  end subroutine ravel_2D

  
  ! Return a contiguous flattened 1D array from a 3D array
  subroutine ravel_3D(cube, vector, dim_v, dim_y, dim_x)
    implicit none

    integer, intent(in) :: dim_v, dim_y, dim_x
    real(xp), intent(in), dimension(:,:,:), allocatable :: cube
    real(xp), intent(inout), dimension(:), allocatable :: vector

    integer :: i, j, k, i__

    i__ = 1
    
    do k=1, dim_x
       do j=1, dim_y
          do i=1, dim_v
             vector(i__) = cube(i,j,k)
             i__ = i__ + 1
          end do
       end do
    end do
  end subroutine ravel_3D

  ! Return a 3D array from a contiguous flattened 1D array 
  subroutine unravel_3D(vector, cube, dim_v, dim_y, dim_x)
    implicit none

    integer, intent(in) :: dim_v, dim_y, dim_x
    real(xp), intent(in), dimension(:), allocatable :: vector
    real(xp), intent(inout), dimension(:,:,:), allocatable :: cube

    integer :: i, j, k, i__

    i__ = 1
    
    do k=1, dim_x
       do j=1, dim_y
          do i=1, dim_v
             cube(i,j,k) = vector(i__)
             i__ = i__ + 1
          end do
       end do
    end do
  end subroutine unravel_3D


  ! Return a contiguous flattened 1D array from a 3D array
  subroutine ravel_3D_abs(cube, cube_abs, vector, dim_v, dim_y, dim_x)
    implicit none

    integer, intent(in) :: dim_v, dim_y, dim_x
    real(xp), intent(in), dimension(:,:,:), allocatable :: cube, cube_abs
    real(xp), intent(inout), dimension(:), allocatable :: vector

    integer :: i, j, k, i__

    i__ = 1
    
    do k=1, dim_x
       do j=1, dim_y
          do i=1, dim_v
             vector(i__) = cube(i,j,k)
             i__ = i__ + 1
          end do
       end do
    end do

    do k=1, dim_x
       do j=1, dim_y
          do i=1, dim_v
             vector(i__) = cube_abs(i,j,k)
             i__ = i__ + 1
          end do
       end do
    end do

  end subroutine ravel_3D_abs


  ! Return a 3D array from a contiguous flattened 1D array 
  subroutine unravel_3D_abs(vector, cube, cube_abs, dim_v, dim_y, dim_x)
    implicit none

    integer, intent(in) :: dim_v, dim_y, dim_x
    real(xp), intent(in), dimension(:), allocatable :: vector
    real(xp), intent(inout), dimension(:,:,:), allocatable :: cube, cube_abs

    integer :: i, j, k, i__

    i__ = 1
    
    do k=1, dim_x
       do j=1, dim_y
          do i=1, dim_v
             cube(i,j,k) = vector(i__)
             i__ = i__ + 1
          end do
       end do
    end do

    do k=1, dim_x
       do j=1, dim_y
          do i=1, dim_v
             cube_abs(i,j,k) = vector(i__)
             i__ = i__ + 1
          end do
       end do
    end do

  end subroutine unravel_3D_abs


  pure function mean(array)
    !! Compute the mean of a 1D array
    implicit none

    real(xp), intent(in), dimension(:) :: array !! 1D array
    real(xp) :: mean

    mean = sum(array)/(max(1,size(array)))
    
    return
  end function mean    


  pure function std(array)
    !! Compute the STD of a 1D array
    implicit none

    real(xp), intent(in), dimension(:) :: array !! 1D array
    integer :: i
    integer :: n
    real(xp) :: std !! standard deviation 
    real(xp) :: mean
    real(xp) :: var

    mean = 0._xp; var = 0._xp
    std = 0._xp

    n = size(array)
    mean = sum(array) / n

    do i=1, n
       var = var + (array(i) - mean)**2._xp
    end do
    
    var = var / (n - 1)
    std = sqrt(var)
    
    return
  end function std


  function std_2D(map, dim_y, dim_x)
    !! Compute the STD of a 2D map
    implicit none

    integer, intent(in) :: dim_y !! dimension along spatial axis y
    integer, intent(in) :: dim_x !! dimension along spatial axis x
    real(xp), intent(in), dimension(:,:), allocatable :: map !! 2D array
    real(xp), dimension(:), allocatable :: vector !! 1D array 
    real(xp) :: std_2D

    allocate(vector(dim_y*dim_x))

    call ravel_2D(map, vector, dim_y, dim_x)
    std_2D = std(vector)

    deallocate(vector)

  end function std_2D


  function max_2D(map, dim_y, dim_x)
    !! Compute the MAX of a 2D map
    implicit none

    integer, intent(in) :: dim_y !! dimension along spatial axis y
    integer, intent(in) :: dim_x !! dimension along spatial axis x
    real(xp), intent(in), dimension(:,:), allocatable :: map !! 2D array
    real(xp), dimension(:), allocatable :: vector !! 1D array 
    real(xp) :: max_2D

    allocate(vector(dim_y*dim_x))

    call ravel_2D(map, vector, dim_y, dim_x)
    max_2D = maxval(vector)

    deallocate(vector)

  end function max_2D


  function mean_2D(map, dim_y, dim_x)
    !! Compute the MEAN of a 2D map
    implicit none

    integer, intent(in) :: dim_y !! dimension along spatial axis y
    integer, intent(in) :: dim_x !! dimension along spatial axis x
    real(xp), intent(in), dimension(:,:), allocatable :: map !! 2D array
    real(xp), dimension(:), allocatable :: vector !! 1D array 
    real(xp) :: mean_2D

    allocate(vector(dim_y*dim_x))

    call ravel_2D(map, vector, dim_y, dim_x)
    mean_2D = mean(vector)

    deallocate(vector)

  end function mean_2D


end module mod_array
