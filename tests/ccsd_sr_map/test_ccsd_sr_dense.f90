!! Standalone dense-boundary check for the SR map.
!! Usage: test_ccsd_sr_dense OUTPUT N M [PACKED_VECTOR]
program test_ccsd_sr_dense
  use ccsd_sr_map
  implicit none

  integer :: n, m
  integer :: nOa, nOb, nVa, nVb, ndim, ierr, i, j, a, b
  integer :: somo
  integer, allocatable :: occ_spin(:,:), vir_spin(:,:), closed(:), virt(:)
  type(sr_index_map) :: map
  type(sr_independent_blocks) :: tp, back, D
  type(sr_spin_orbital_blocks) :: built, extracted
  double precision, allocatable :: vec(:), vec2(:), dvec(:)
  double precision, allocatable :: t1(:,:), t2(:,:,:,:)
  double precision, allocatable :: f_o(:), f_v(:)
  character(len=4096) :: output_file, vector_file
  character(len=64) :: n_arg, m_arg
  integer :: unit, ios, vector_unit
  logical :: read_vector

  if (command_argument_count() < 3 .or. command_argument_count() > 4) then
    write(*,*) 'usage: test_ccsd_sr_dense OUTPUT N M [PACKED_VECTOR]'
    stop 1
  end if
  read_vector = command_argument_count() == 4
  call get_command_argument(1,output_file)
  call get_command_argument(2,n_arg)
  call get_command_argument(3,m_arg)
  if (read_vector) call get_command_argument(4,vector_file)
  read(n_arg,*,iostat=ios) n
  if (ios /= 0) call fail('invalid N')
  read(m_arg,*,iostat=ios) m
  if (ios /= 0) call fail('invalid M')

  nOa = n+1
  nOb = n
  nVa = m
  nVb = m+1
  ndim = sr_independent_size(n,m)
  allocate(occ_spin(n+1,2),vir_spin(m+1,2),closed(n),virt(m))
  allocate(vec(ndim),vec2(ndim),dvec(ndim))
  allocate(t1(2*n+1,2*m+1),t2(2*n+1,2*n+1,2*m+1,2*m+1))
  allocate(f_o(2*n+1),f_v(2*m+1))
  occ_spin = 0
  vir_spin = 0
  do i = 1, n+1
    occ_spin(i,1) = i
  end do
  do i = 1, n
    occ_spin(i,2) = i
    closed(i) = i
  end do
  do a = 1, m
    vir_spin(a,1) = n+1+a
    vir_spin(a+1,2) = n+1+a
    virt(a) = n+1+a
  end do
  vir_spin(1,2) = n+1
  somo = n+1
  do i = 1, 2*n+1
    f_o(i) = -0.5d0+0.07d0*i
  end do
  do a = 1, 2*m+1
    f_v(a) = 0.2d0+0.03d0*a
  end do

  call sr_index_map_build(n,m,nOa,nOb,nVa,nVb,occ_spin,vir_spin, &
       closed,somo,virt,map,ierr)
  if (ierr /= 0) call fail('index map')

  if (read_vector) then
    open(newunit=vector_unit,file=trim(vector_file),status='old', &
         action='read',iostat=ios)
    if (ios /= 0) call fail('packed vector open')
    read(vector_unit,*,iostat=ios) vec
    if (ios /= 0) call fail('packed vector read')
    close(vector_unit)
    call sr_unpack(vec,n,m,tp,ierr)
  else
    call sr_independent_allocate(n,m,tp,ierr)
    if (ierr /= 0) call fail('independent allocation')
  do a = 1, m
    tp%s(a) = 0.01d0*a-0.02d0
  end do
  do i = 1, n
    tp%u(i) = -0.03d0*i+0.01d0
    do a = 1, m
      tp%d1(i,a) = 0.1d0*i+0.01d0*a
      tp%d2(i,a) = -0.07d0*i+0.02d0*a
    end do
  end do
  do i = 1, n
    do a = 1, m
      do b = 1, m
        if (a < b) tp%e1(i,a,b) = 0.03d0*i+0.02d0*a-0.01d0*b
        if (a <= b) tp%e2(i,a,b) = -0.02d0*i+0.01d0*a+0.03d0*b
      end do
    end do
  end do
  do i = 1, n
    do j = 1, n
      do a = 1, m
        if (i < j) tp%f1(i,j,a) = 0.04d0*i-0.02d0*j+0.01d0*a
        if (i <= j) tp%f2(i,j,a) = -0.01d0*i+0.03d0*j-0.02d0*a
      end do
    end do
  end do
  do i = 1, n
    do j = 1, n
      do a = 1, m
        do b = 1, m
          if (i < j .and. a < b) then
            tp%g1(i,j,a,b) = 0.01d0*i+0.02d0*j-0.03d0*a+0.04d0*b
          end if
          if (i <= j .and. a <= b) then
            tp%g2(i,j,a,b) = -0.02d0*i+0.01d0*j+0.02d0*a-0.01d0*b
          end if
        end do
      end do
    end do
  end do

  end if

  call sr_build(tp,built,ierr)
  if (ierr /= 0) call fail('sr_build')
  call sr_dense_fill(built,map,t1,t2,ierr)
  if (ierr /= 0) call fail('sr_dense_fill')
  call sr_dense_extract(t1,t2,map,extracted,ierr)
  if (ierr /= 0) call fail('sr_dense_extract')
  call sr_pack(tp,vec,ierr)
  if (ierr /= 0) call fail('sr_pack')
  call sr_unpack(vec,n,m,back,ierr)
  if (ierr /= 0) call fail('sr_unpack')
  call sr_pack(back,vec2,ierr)
  if (ierr /= 0) call fail('sr_pack round trip')
  call sr_independent_denominators(map,f_o,f_v,D,ierr)
  if (ierr /= 0) call fail('denominators')
  call sr_pack(D,dvec,ierr)
  if (ierr /= 0) call fail('denominator packing')

  open(newunit=unit,file=trim(output_file),status='replace', &
       action='write',iostat=ios)
  if (ios /= 0) call fail('output open')
  write(unit,*) 'vec'
  write(unit,*) vec
  write(unit,*) 'vec2'
  write(unit,*) vec2
  write(unit,*) 't1'
  write(unit,*) t1
  write(unit,*) 't2'
  write(unit,*) t2
  call write_spin(unit,extracted)
  write(unit,*) 'dvec'
  write(unit,*) dvec
  close(unit)

contains

  subroutine fail(message)
    character(len=*), intent(in) :: message
    write(*,*) 'test_ccsd_sr_dense: ',trim(message)
    stop 1
  end subroutine fail

  subroutine write_spin(unit, r)
    integer, intent(in) :: unit
    type(sr_spin_orbital_blocks), intent(in) :: r
    write(unit,*) 'x_t1_t'
    write(unit,*) r%t1_t
    write(unit,*) 'x_t1_tb'
    write(unit,*) r%t1_tb
    write(unit,*) 'x_tA3'
    write(unit,*) r%tA3
    write(unit,*) 'x_tA1'
    write(unit,*) r%tA1
    write(unit,*) 'x_tA2'
    write(unit,*) r%tA2
    write(unit,*) 'x_tB1'
    write(unit,*) r%tB1
    write(unit,*) 'x_tB2'
    write(unit,*) r%tB2
    write(unit,*) 'x_tB3'
    write(unit,*) r%tB3
    write(unit,*) 'x_tC1'
    write(unit,*) r%tC1
    write(unit,*) 'x_tC2'
    write(unit,*) r%tC2
    write(unit,*) 'x_tC3'
    write(unit,*) r%tC3
    write(unit,*) 'x_tD1'
    write(unit,*) r%tD1
    write(unit,*) 'x_tD2'
    write(unit,*) r%tD2
    write(unit,*) 'x_tD3'
    write(unit,*) r%tD3
  end subroutine write_spin

end program test_ccsd_sr_dense
