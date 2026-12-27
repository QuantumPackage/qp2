module biorthogonal_scaling_module

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  implicit none
  private

  integer, parameter, public :: scaling_success = 0
  integer, parameter, public :: scaling_bad_shape = 1
  integer, parameter, public :: scaling_bad_metric = 2
  integer, parameter, public :: scaling_bad_norm = 3
  integer, parameter, public :: scaling_bad_overlap = 4
  integer, parameter, public :: scaling_nonfinite = 5
  integer, parameter, public :: scaling_overlap_changed = 6
  integer, parameter, public :: scaling_partial = 7
  ! rounding errors: largest accepted growth of an off-diagonal overlap
  double precision, parameter :: noise_floor = 1.d-10
  integer, parameter :: wide_real = selected_real_kind(18)

  public :: balance_biorthogonal_pairs

contains

  pure subroutine balance_biorthogonal_pairs(left, right, metric, &
                                              left_balanced, right_balanced, &
                                              left_scale, info)

    ! left(:,i) -> alpha_i left(:,i), right(:,i) -> right(:,i) / alpha_i, with
    ! alpha_i such that both have the same norm.
    !
    ! An overlap <left_i|right_j> is multiplied by alpha_i / alpha_j. Each
    ! off-diagonal overlap is compared with its own initial value: it may not
    ! exceed it by more than noise_floor, which leaves room for the rounding
    ! errors. If a pair fails, only one of its two orbitals keeps its original
    ! scale (left_scale = 1) and info = scaling_partial. If no orbital can be
    ! scaled, info = scaling_overlap_changed.

    implicit none

    double precision, intent(in) :: left(:,:), right(:,:), metric(:,:)
    double precision, intent(out) :: left_balanced(:,:), right_balanced(:,:)
    double precision, intent(out) :: left_scale(:)
    integer, intent(out) :: info

    double precision, allocatable :: overlap_before(:,:), overlap_after(:,:)
    double precision, allocatable :: left_trial(:,:), right_trial(:,:)
    double precision, allocatable :: scale_trial(:)
    real(wide_real), allocatable :: metric_wide(:,:)
    real(wide_real), allocatable :: left_wide(:), right_wide(:)
    double precision :: left_norm_sq, right_norm_sq
    double precision :: left_norm, right_norm, alpha
    double precision :: metric_scale, metric_asymmetry
    double precision :: overlap_scale, overlap_tolerance
    double precision :: limit, worst
    logical, allocatable :: skipped(:)
    real(wide_real) :: overlap_before_diag, overlap_after_diag
    real(wide_real) :: overlap_tolerance_wide, overlap_scale_j
    integer :: i, j, k, n, m, i_worst, n_skipped

    info = scaling_bad_shape
    n = size(left, 1)
    m = size(left, 2)
    if((n < 1) .or. (m < 1)) return
    if((size(right,1) /= n) .or. (size(right,2) /= m)) return
    if((size(metric,1) /= n) .or. (size(metric,2) /= n)) return
    if((size(left_balanced,1) /= n) .or. &
       (size(left_balanced,2) /= m)) return
    if((size(right_balanced,1) /= n) .or. &
       (size(right_balanced,2) /= m)) return
    if(size(left_scale) /= m) return

    left_balanced = left
    right_balanced = right
    left_scale = 1.d0

    info = scaling_nonfinite
    if(.not. all(ieee_is_finite(left))) return
    if(.not. all(ieee_is_finite(right))) return
    if(.not. all(ieee_is_finite(metric))) return

    metric_scale = max(1.d0, maxval(abs(metric)))
    metric_asymmetry = maxval(abs(metric - transpose(metric)))
    info = scaling_bad_metric
    if(metric_asymmetry > 100.d0 * epsilon(1.d0) * metric_scale) return

    allocate(overlap_before(m,m), overlap_after(m,m))
    allocate(left_trial(n,m), right_trial(n,m))
    allocate(scale_trial(m))
    left_trial = left
    right_trial = right
    scale_trial = 1.d0
    overlap_before = matmul(transpose(left), matmul(metric, right))
    info = scaling_nonfinite
    if(.not. all(ieee_is_finite(overlap_before))) return

    info = scaling_bad_overlap
    do i = 1, m
      if(abs(overlap_before(i,i)) <= tiny(1.d0)) return
    enddo

    do i = 1, m
      left_norm_sq = dot_product(left(:,i), matmul(metric, left(:,i)))
      right_norm_sq = dot_product(right(:,i), matmul(metric, right(:,i)))
      info = scaling_nonfinite
      if(.not. ieee_is_finite(left_norm_sq)) return
      if(.not. ieee_is_finite(right_norm_sq)) return

      info = scaling_bad_norm
      if((left_norm_sq <= 0.d0) .or. (right_norm_sq <= 0.d0)) return

      left_norm = sqrt(left_norm_sq)
      right_norm = sqrt(right_norm_sq)
      alpha = sqrt(right_norm) / sqrt(left_norm)
      info = scaling_nonfinite
      if((.not. ieee_is_finite(alpha)) .or. (alpha <= 0.d0)) return

      left_trial(:,i) = alpha * left(:,i)
      right_trial(:,i) = right(:,i) / alpha
      scale_trial(i) = alpha
    enddo

    if(.not. all(ieee_is_finite(left_trial))) return
    if(.not. all(ieee_is_finite(right_trial))) return

    overlap_scale = max(1.d0, maxval(abs(overlap_before)))
    overlap_tolerance = 100.d0 * epsilon(1.d0) * overlap_scale
    overlap_tolerance_wide = real(overlap_tolerance, wide_real)

    allocate(metric_wide(n,n), left_wide(n), right_wide(n))
    do j = 1, n
      do i = 1, n
        metric_wide(i,j) = real(metric(i,j), wide_real)
      enddo
    enddo
    allocate(skipped(m))
    skipped = .false.
    n_skipped = 0

    ! Diagonal overlaps
    do j = 1, m
      ! The left and right scales cancel in this overlap. Wider sums keep
      ! rounding from making a valid rescaling look like a failure.
      left_wide = real(left(:,j), wide_real)
      right_wide = real(right(:,j), wide_real)
      overlap_before_diag = dot_product(left_wide, &
                              matmul(metric_wide, right_wide))
      left_wide = real(left_trial(:,j), wide_real)
      right_wide = real(right_trial(:,j), wide_real)
      overlap_after_diag = dot_product(left_wide, &
                             matmul(metric_wide, right_wide))
      if((.not. ieee_is_finite(overlap_before_diag)) .or. &
         (.not. ieee_is_finite(overlap_after_diag))) then
        info = scaling_nonfinite
        return
      endif
      ! the terms can be much larger than their sum
      overlap_scale_j = 0._wide_real
      do k = 1, n
        do i = 1, n
          overlap_scale_j = overlap_scale_j &
                          + abs(left_wide(i) * metric_wide(i,k) * right_wide(k))
        enddo
      enddo
      if(abs(overlap_after_diag - overlap_before_diag) > &
         max(1._wide_real, overlap_scale_j) * overlap_tolerance_wide) then
        skipped(j) = .true.
        n_skipped = n_skipped + 1
      endif
    enddo

    ! Off-diagonal overlaps: at most one orbital is given up at each pass
    do
      do i = 1, m
        if(.not. skipped(i)) cycle
        left_trial(:,i) = left(:,i)
        right_trial(:,i) = right(:,i)
        scale_trial(i) = 1.d0
      enddo
      if(n_skipped == m) exit

      overlap_after = matmul(transpose(left_trial), &
                             matmul(metric, right_trial))
      do j = 1, m
        do i = 1, m
          if(.not. ieee_is_finite(overlap_after(i,j))) then
            info = scaling_nonfinite
            return
          endif
        enddo
      enddo

      worst = 1.d0
      i_worst = 0
      do j = 1, m
        do i = 1, m
          if(i == j) cycle
          if(skipped(i) .and. skipped(j)) cycle
          limit = abs(overlap_before(i,j)) + noise_floor
          if(abs(overlap_after(i,j)) > worst * limit) then
            worst = abs(overlap_after(i,j)) / limit
            i_worst = i
            if(.not. skipped(j)) then
              if(skipped(i) .or. (abs(log(scale_trial(j))) > &
                                  abs(log(scale_trial(i))))) i_worst = j
            endif
          endif
        enddo
      enddo
      if(i_worst == 0) exit
      skipped(i_worst) = .true.
      n_skipped = n_skipped + 1
    enddo

    info = scaling_overlap_changed
    if(n_skipped == m) return

    info = scaling_success
    if(n_skipped > 0) info = scaling_partial
    left_balanced = left_trial
    right_balanced = right_trial
    left_scale = scale_trial

  end subroutine balance_biorthogonal_pairs

end module biorthogonal_scaling_module
