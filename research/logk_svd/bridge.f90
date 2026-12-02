! Experimental LP64 LAPACK bridge; not linked into the legacy library.
subroutine candidate_gelss(m,n,a,b,s,rcond,rank,info) bind(C)
  use iso_c_binding, only: c_int, c_double
  implicit none
  integer(c_int), value :: m,n
  real(c_double), intent(inout) :: a(m,n),b(max(m,n))
  real(c_double), intent(out) :: s(min(m,n))
  real(c_double), value :: rcond
  integer(c_int), intent(out) :: rank,info
  real(c_double) :: query(1)
  real(c_double), allocatable :: work(:)
  integer(c_int) :: lwork
  external dgelss
  call dgelss(m,n,1,a,m,b,max(m,n),s,rcond,rank,query,-1,info)
  if (info /= 0) return
  lwork = max(1,ceiling(query(1),kind=c_int))
  allocate(work(lwork))
  call dgelss(m,n,1,a,m,b,max(m,n),s,rcond,rank,work,lwork,info)
end subroutine
