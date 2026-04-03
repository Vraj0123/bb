program driver

implicit none
integer :: MAXDIM = 6000
integer :: N_THREADS = 10

character (len=8) :: carg1, carg2

call get_command_argument(1, carg1)
call get_command_argument(2, carg2)

read (carg1,'(i8)') MAXDIM
read (carg2,'(i8)') N_THREADS

call test_dot(MAXDIM,N_THREADS)

call test_vvm(MAXDIM,N_THREADS)

call test_mvv(MAXDIM,N_THREADS)

call test_mmm(MAXDIM,N_THREADS)

end program driver


subroutine test_dot(MAXDIM,N_THREADS)
        implicit none
        integer :: num_threads, N, i
        integer, intent(in) :: MAXDIM, N_THREADS
        real (kind = 8) , allocatable :: x(:), y(:)
        real (kind = 8) :: result, expected
        real (kind = 8) :: wall, cpu, mflops

        interface
                function dot(num_threads, N, vec1, vec2) result(r)
                        integer :: num_threads, N
                        real (kind = 8) :: vec1(*), vec2(*)
                        real (kind = 8) :: r
                end function dot
        end interface

        interface
                real(kind = 8) function cputime()
                end function cputime
        end interface

        interface
                real (kind = 8) function walltime()
                end function walltime
        end interface

        num_threads = N_THREADS
        N = MAXDIM

        allocate(x(N), y(N))

        do i = 1, N
                x(i) = real(i, kind = 8)
                y(i) = 2.0d0 * real(i, kind = 8)
        end do
        
        wall = walltime()
        cpu = cputime()

        result = dot(num_threads, N, x, y)

        cpu = cputime() - cpu
        wall = walltime() - wall
        
        mflops = (2.0d0 * dble(N)) / (wall) / 1.0d6

        expected = 0.0d0
        do i = 1, N
                expected = expected + 2.0d0 * real(i*i, kind = 8)
        end do

        print *, 'dot result'
        print *, '--MFLOPS-- ->', mflops  
        print *, '-- WALLTIME -> ', wall, ' seconds'        
        print *, ' '
        !print *, 'dot(x,y)   = ', result
        !print *, 'expected   = ', expected
        !print *, 'difference = ', result - expected

        deallocate(x, y)
end subroutine test_dot

subroutine test_vvm(MAXDIM,N_THREADS)
        implicit none
        integer :: num_threads, N, i, j
        integer, intent(in) :: MAXDIM, N_THREADS
        real (kind = 8), allocatable :: x(:), y(:), z(:,:)
        real (kind = 8) :: wall, cpu, mflops
        
        interface
                subroutine vvm(num_threads, N, vec1, vec2, rmat)
                        integer :: num_threads, N
                        real (kind = 8) :: vec1(*), vec2(*), rmat(*)
                end subroutine vvm
        end interface
        
        interface
                real(kind = 8) function cputime()
                end function cputime
        end interface

        interface
                real (kind = 8) function walltime()
                end function walltime
        end interface

        num_threads = N_THREADS
        N = MAXDIM

        allocate(x(N), y(N), z(N,N))
        
        do i = 1, N
                x(i) = real(i, kind = 8)
                y(i) = 2.0d0 * real(i, kind = 8)
        end do

        wall = walltime()
        cpu = cputime()

        call vvm(num_threads, N, x, y, z)

        cpu = cputime() - cpu
        wall = walltime() - wall

        mflops = (1.0d0 * dble(N)**2) / (wall) / 1.0d6
        
        print *, 'vvm result'
        print *, '--MFLOPS-- ->', mflops
        print *, '-- WALLTIME -> ', wall, ' seconds'
        print *, ' '

       ! do i = 1, N
       !         print '(4F10.1)',( z(i,j), j=1, N) 
       ! end do

        deallocate(x, y, z)

end subroutine test_vvm

subroutine test_mvv(MAXDIM,N_THREADS)
        implicit none
        integer :: num_threads, N, i, j
        integer, intent(in) :: MAXDIM, N_THREADS
        real (kind = 8), allocatable :: x(:,:), y(:), z(:)
        real (kind = 8) :: wall, cpu, mflops

        interface
                subroutine mvv(num_threads, N, mat, vec, vresult)
                        integer :: num_threads, N
                        real (kind = 8) :: mat(*), vec(*), vresult(*)
                end subroutine mvv
        end interface

        interface
                real(kind = 8) function cputime()
                end function cputime
        end interface

        interface
                real (kind = 8) function walltime()
                end function walltime
        end interface
        
        num_threads = N_THREADS
        N = MAXDIM

        allocate(x(N,N), y(N), z(N))

        do i = 1, N
                y(i) = real(i, kind = 8) ** 0.5
                do j = 1, N
                        x(i,j) = (2.0d0 *  real(i, kind = 8) +  real(j, kind = 8)) ** 0.5
                end do
        end do 

        wall = walltime()
        cpu = cputime()

        call mvv(num_threads, N, x, y, z)

        cpu = cputime() - cpu
        wall = walltime() - wall

        mflops = (2.0d0 * dble(N)**2) / (wall) / 1.0d6

        print *, ' mvv result'        
        print *, '--MFLOPS-- ->', mflops
        print *, '-- WALLTIME -> ', wall, ' seconds'
        print *, ' '

       ! print '(4F10.1)',(z(i), i=1, N)
     
        deallocate(x, y, z)

end subroutine test_mvv

subroutine test_mmm(MAXDIM,N_THREADS)
        implicit none
        integer :: num_threads, N, i, j
        integer, intent(in) :: MAXDIM, N_THREADS
        real (kind = 8), allocatable :: x(:,:), y(:,:), z(:,:)
        real (kind = 8) :: wall, cpu, mflops

        interface
                subroutine mmm(num_threads, N, mat1, mat2, rmat)
                        integer :: num_threads, N
                        real (kind = 8) :: mat1(*), mat2(*), rmat(*)
                end subroutine mmm
        end interface

        interface
                real(kind = 8) function cputime()
                end function cputime
        end interface

        interface
                real (kind = 8) function walltime()
                end function walltime
        end interface

        num_threads = N_THREADS
        N = MAXDIM

        allocate(x(N,N), y(N,N), z(N,N))

        do i = 1, N
                do j = 1, N
                        x(i,j) = (2.0d0 *  real(i, kind = 8) +  real(j, kind = 8)) ** 0.5
                        y(i,j) = (real(i, kind = 8) *  real(j, kind = 8)) ** 0.25
                end do
        end do
        
        wall = walltime()
        cpu = cputime()

        call mmm(num_threads, N, x, y, z)

        cpu = cputime() - cpu
        wall = walltime() - wall
        
        mflops = (2.0d0 * dble(N)**3) / (wall) / 1.0d6

        print *, ' mmm result'
        print *, '--MFLOPS-- ->', mflops
        print *, '-- WALLTIME -> ', wall, ' seconds'
        print *, ' '

       ! do i = 1, N
       !         print '(4F10.1)',( z(i,j), j=1, N)
       ! end do

        deallocate(x, y, z)

end subroutine test_mmm









