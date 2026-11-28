!> Écriture JSON minimale (juste ce qu'il faut pour la page HTML).
!> On écrit « à la main » : une clé, puis une valeur (nombre, chaîne, tableau).
module m_json
  use m_util
  implicit none
  private
  public :: jkey, jstr, jnum, jarr, jarr_int, jmat

contains

  !> Échappe une chaîne pour JSON.
  function esc(s) result(r)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: r
    integer :: i
    r = ''
    do i = 1, len_trim(s)
      select case (s(i:i))
      case ('"')
        r = r//'\"'
      case ('\')
        r = r//'\\'
      case (achar(9))
        r = r//' '
      case default
        if (iachar(s(i:i)) >= 32) r = r//s(i:i)
      end select
    end do
  end function esc

  !> Écrit « "nom": » (précédé d'une virgule si first = .false.).
  subroutine jkey(u, name, first)
    integer, intent(in) :: u
    character(len=*), intent(in) :: name
    logical, intent(in), optional :: first
    logical :: f
    f = .false.
    if (present(first)) f = first
    if (.not. f) write(u, '(a)', advance='no') ','
    write(u, '(a)', advance='no') '"'//esc(name)//'":'
  end subroutine jkey

  subroutine jstr(u, s)
    integer, intent(in) :: u
    character(len=*), intent(in) :: s
    write(u, '(a)', advance='no') '"'//esc(s)//'"'
  end subroutine jstr

  subroutine jnum(u, x)
    integer, intent(in) :: u
    real(dp), intent(in) :: x
    write(u, '(a)', advance='no') rtoa(x, 6)
  end subroutine jnum

  !> Tableau de réels [x1,x2,...] (nd chiffres significatifs après la virgule).
  subroutine jarr(u, x, nd)
    integer, intent(in) :: u
    real(dp), intent(in) :: x(:)
    integer, intent(in), optional :: nd
    integer :: i, d
    d = 4
    if (present(nd)) d = nd
    write(u, '(a)', advance='no') '['
    do i = 1, size(x)
      if (i > 1) write(u, '(a)', advance='no') ','
      if (mod(i, 12) == 0) write(u, '(a)') ''
      write(u, '(a)', advance='no') rtoa(x(i), d)
    end do
    write(u, '(a)', advance='no') ']'
  end subroutine jarr

  subroutine jarr_int(u, x)
    integer, intent(in) :: u
    integer, intent(in) :: x(:)
    integer :: i
    write(u, '(a)', advance='no') '['
    do i = 1, size(x)
      if (i > 1) write(u, '(a)', advance='no') ','
      write(u, '(a)', advance='no') itoa(x(i))
    end do
    write(u, '(a)', advance='no') ']'
  end subroutine jarr_int

  !> Matrice m(n1, n2) écrite comme liste de n2 lignes de n1 valeurs : [[...],[...]].
  subroutine jmat(u, m, nd)
    integer, intent(in) :: u
    real(dp), intent(in) :: m(:,:)
    integer, intent(in), optional :: nd
    integer :: j
    write(u, '(a)', advance='no') '['
    do j = 1, size(m, 2)
      if (j > 1) write(u, '(a)') ','
      call jarr(u, m(:, j), nd)
    end do
    write(u, '(a)', advance='no') ']'
  end subroutine jmat

end module m_json
