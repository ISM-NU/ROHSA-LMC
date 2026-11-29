!! This module contains tools (convolution/ravel) to manipulate 2D/3Darray 
module mod_array
  !! This module contains tools (convolution/ravel) to manipulate 2D/3Darray 
  use mod_constants
  implicit none

  private

  public :: convolution_2D_mirror, convolution_2D_mirror_adjoint, ravel_2D, ravel_3D, unravel_3D, mean, std, &
       std_2D, mean_2D, max_2D, ravel_3D_abs, unravel_3D_abs, maxiter_last, checkpoint_at, checkpoint_prefix, &
       ckpt_level_active, filename_range, use_range, range_lo, range_hi, filename_noise_cube, use_noise_cube, noise_w

  !! Budget study switches (local patch, all off by default: a run that sets none of them is unchanged).
  !! maxiter_last > 0: evaluation limit of the full-resolution level only; the coarser levels keep maxiter.
  !! checkpoint_prefix (non-empty) turns the checkpoint output on for the full-resolution fit: every accepted
  !! iterate prints one "trajectory" line (iterations, evaluations, cost, projected gradient), and for each
  !! evaluation count k in checkpoint_at the parameters are written to <checkpoint_prefix>_e<k>.ckpt at the first
  !! accepted iterate with at least k evaluations, which is the iterate a run with maxiter = k stops at.
  !! ckpt_level_active is set by mod_rohsa around the full-resolution update only.
  integer, save :: maxiter_last = 0
  integer, save :: checkpoint_at(64) = 0
  character(len=512), save :: checkpoint_prefix = ''
  logical, save :: ckpt_level_active = .false.

  !! Live channel range (local patch, opt-in; a run without filename_range is unchanged).
  !! In a mosaic whose pointings cover different channel ranges, the channels a pixel was not observed in hold a
  !! fill value (0), not a measurement. With a range file, the data term of pixel (y,x) uses only the channels
  !! range_lo(y,x)..range_hi(y,x) (1-based); range_lo > range_hi means the pixel has no data at all. Two integer
  !! maps instead of a weight cube: the observed channels of a pixel are contiguous in such mosaics.
  !! range_lo/range_hi hold the ranges of the level being fitted; mod_rohsa sets them before each update.
  character(len=512), save :: filename_range = ''
  logical, save :: use_range = .false.
  integer, save, dimension(:,:), allocatable :: range_lo, range_hi

  !! Noise cube (local patch, opt-in; a run without filename_noise_cube is unchanged).
  !! Instead of one noise level per pixel (std_map), every voxel has its own sigma(v,y,x). The data term is
  !! 0.5 * sum(residual**2 * noise_w) with noise_w = 1 / sigma**2, and the gradient uses the same weights; the
  !! regularisation terms do not change. A voxel whose sigma is NaN or <= 0 gets weight 0 at the full-resolution
  !! level (the cube version of a pixel with noise 0; at coarse levels it still counts as a child of noise 0, as
  !! in the noise map); sigma = +Inf is a voxel without information at every level. noise_w holds the weights of the level being fitted (dim_v, dim_y, dim_x
  !! as the cube of that level); mod_rohsa sets it before each update. With a noise cube std_map is not used.
  character(len=512), save :: filename_noise_cube = ''
  logical, save :: use_noise_cube = .false.
  real(xp), save, dimension(:,:,:), allocatable :: noise_w

  
contains

  subroutine convolution_2D_mirror(image, conv, dim_y, dim_x, kernel, dim_k)
    implicit none

    real(xp), intent(in), dimension(:,:), allocatable :: image
    real(xp), intent(inout), dimension(:,:), allocatable :: conv
    real(xp), intent(in), dimension(:,:), allocatable :: kernel
    integer, intent(in) :: dim_y, dim_x, dim_k

    integer :: i, j
    real(xp), dimension(:,:), allocatable :: extended

    ! Only the interior points are convolved: they are the only ones kept,
    ! and their neighbours are always inside the padded array, so no bounds
    ! test is needed. The terms are added in the same order as before.
    allocate(extended(dim_y+4, dim_x+4))
    extended = 0._xp

    do j=1, dim_x
       do i=1, dim_y
          extended(2+i,2+j) = image(i,j)
       end do
    end do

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

    ! Each output point is independent: columns run in parallel (OpenMP), in
    ! convolve_interior (explicit-shape arrays, so the compiler can optimise
    ! the loop inside the parallel region as it did when it was inlined).
    call convolve_interior(extended, kernel, conv, dim_y, dim_x, dim_k)

  end subroutine convolution_2D_mirror


  !! Interior points of the convolution of the padded image: conv(i,j) is the
  !! sum over the kernel of extended(i+m, j+n) * kernel(dim_k-m+1, dim_k-n+1)
  !! (centred: (i+2, j+2) in extended is pixel (i, j)), terms in the order
  !! m, then n. The 3x3 kernel has its own loop with constant bounds.
  subroutine convolve_interior(extended, kernel, conv, dim_y, dim_x, dim_k)
    implicit none

    integer, intent(in) :: dim_y, dim_x, dim_k
    real(xp), intent(in) :: extended(dim_y+4, dim_x+4), kernel(dim_k, dim_k)
    real(xp), intent(out) :: conv(dim_y, dim_x)

    integer :: i, j, m, n, kc
    real(xp) :: acc

    kc = dim_k / 2 + 1
    if (dim_k == 3) then
       !$omp parallel do private(i, m, n, acc) schedule(static)
       do j=1, dim_x
          do i=1, dim_y
             acc = 0._xp
             do m=1, 3
                do n=1, 3
                   acc = acc + extended(i+m, j+n) * kernel(4-m, 4-n)
                end do
             end do
             conv(i,j) = acc
          end do
       end do
       !$omp end parallel do
    else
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
    end if
  end subroutine convolve_interior


  !! out = D^T u, the exact adjoint of convolution_2D_mirror (same padding, same kernel):
  !! <D x, u> = <x, D^T u> for all x, u. The smoothing term is 0.5*lambda*|D x|^2, so its
  !! gradient is lambda * D^T D x. The mirror padding makes D non-symmetric in the two outer
  !! rows and columns, so D D x is wrong there, and on the coarse levels that is most pixels.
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
    ! v = C^T u on the padded grid, C being the convolution step of convolution_2D_mirror:
    ! output (i,j) reads extended(2+i+(m-kc), 2+j+(n-kc)) * kernel(dim_k-m+1, dim_k-n+1).
    allocate(v(dim_y+4, dim_x+4))
    ! Each v(p,q) is a sum over the kernel only, in a fixed order, so columns run in parallel (OpenMP)
    ! and the result is the same at any thread count.
    !$omp parallel do private(p, m, n, i, j, acc) schedule(static)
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

    ! P^T: add every padded cell back onto the image pixel it was copied from (same loops as the
    ! padding in convolution_2D_mirror; its corner cells are zero and carry no gradient).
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
