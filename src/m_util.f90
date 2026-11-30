!> Outils de base : précision, constantes, chaînes de caractères, fichiers.
!> Tout le reste du programme s'appuie sur ce module.
module m_util
  implicit none
  private
  integer, parameter, public :: dp = kind(1.0d0)     ! double précision
  integer, parameter, public :: LL = 4096            ! longueur max d'une ligne lue
  real(dp), parameter, public :: pi = 3.14159265358979323846_dp
  real(dp), parameter, public :: twopi = 2.0_dp*pi

  public :: upper, startswith, is_comment, fatal, warn, itoa, rtoa
  public :: file_exists, split, to_real, to_int, is_int, read_all_lines
  public :: grow_real, inv3, read_line

contains

  !> Met une chaîne en majuscules (pour comparer les mots-clés de bind).
  pure function upper(s) result(r)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: r
    integer :: i, c
    r = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= iachar('a') .and. c <= iachar('z')) r(i:i) = achar(c - 32)
    end do
  end function upper

  !> Vrai si s (débarrassée de ses blancs initiaux) commence par p.
  pure logical function startswith(s, p)
    character(len=*), intent(in) :: s, p
    character(len=len(s)) :: t
    t = adjustl(s)
    startswith = .false.
    if (len_trim(p) == 0) return
    if (len(t) < len(p)) return
    startswith = (t(1:len(p)) == p)
  end function startswith

  !> Ligne vide ou commentaire bind (commence par ';').
  pure logical function is_comment(s)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: t
    is_comment = (len_trim(s) == 0)
    if (is_comment) return
    t = adjustl(s)
    is_comment = (t(1:1) == ';')
  end function is_comment

  subroutine fatal(msg)
    character(len=*), intent(in) :: msg
    write(0, '(a)') 'yargla-eht: ERREUR : '//trim(msg)
    error stop 1
  end subroutine fatal

  subroutine warn(msg)
    character(len=*), intent(in) :: msg
    write(0, '(a)') 'yargla-eht: attention : '//trim(msg)
  end subroutine warn

  function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=32) :: b
    write(b, '(i0)') i
    s = trim(b)
  end function itoa

  !> Réel -> texte compatible JSON (notation scientifique, jamais ".5").
  function rtoa(x, nd) result(s)
    real(dp), intent(in) :: x
    integer, intent(in), optional :: nd
    character(len=:), allocatable :: s
    character(len=40) :: b
    character(len=20) :: f
    integer :: d
    d = 5
    if (present(nd)) d = nd
    if (x /= x) then            ! NaN : interdit en JSON
      s = '0'
      return
    end if
    if (abs(x) < 1.0e-30_dp) then
      s = '0'
      return
    end if
    write(f, '(a,i0,a,i0,a)') '(es', d + 7, '.', d, ')'
    write(b, f) x
    s = trim(adjustl(b))
  end function rtoa

  logical function file_exists(f)
    character(len=*), intent(in) :: f
    inquire(file=trim(f), exist=file_exists)
  end function file_exists

  !> Découpe une ligne en mots (séparateurs : blancs, tabulations, virgules).
  subroutine split(s, tok, n)
    character(len=*), intent(in) :: s
    character(len=*), intent(out) :: tok(:)
    integer, intent(out) :: n
    integer :: i, i0
    logical :: inword
    character :: c
    n = 0
    inword = .false.
    i0 = 1
    do i = 1, len_trim(s) + 1
      if (i <= len_trim(s)) then
        c = s(i:i)
      else
        c = ' '
      end if
      if (c == ' ' .or. c == achar(9) .or. c == ',') then
        if (inword) then
          if (n < size(tok)) then
            n = n + 1
            tok(n) = s(i0:i-1)
          end if
          inword = .false.
        end if
      else if (.not. inword) then
        inword = .true.
        i0 = i
      end if
    end do
  end subroutine split

  !> Convertit un mot en réel ; ok = .false. si ce n'est pas un nombre.
  subroutine to_real(t, x, ok)
    character(len=*), intent(in) :: t
    real(dp), intent(out) :: x
    logical, intent(out) :: ok
    integer :: ios
    x = 0
    ok = .false.
    if (len_trim(t) == 0) return
    if (verify(trim(t), '0123456789+-.eEdD') /= 0) return
    read(t, *, iostat=ios) x
    ok = (ios == 0)
  end subroutine to_real

  integer function to_int(t)
    character(len=*), intent(in) :: t
    integer :: ios
    read(t, *, iostat=ios) to_int
    if (ios /= 0) to_int = -huge(1)
  end function to_int

  logical function is_int(t)
    character(len=*), intent(in) :: t
    is_int = (len_trim(t) > 0 .and. verify(trim(t), '0123456789-+') == 0)
  end function is_int

  !> Lit tout un fichier texte en mémoire (une ligne par élément).
  subroutine read_all_lines(fname, lines, n)
    character(len=*), intent(in) :: fname
    character(len=LL), allocatable, intent(out) :: lines(:)
    integer, intent(out) :: n
    integer :: u, ios
    character(len=LL) :: buf
    character(len=LL), allocatable :: tmp(:)
    open(newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
    if (ios /= 0) call fatal('impossible d''ouvrir '//trim(fname))
    allocate(lines(1024))
    n = 0
    do
      read(u, '(a)', iostat=ios) buf
      if (ios /= 0) exit
      if (n == size(lines)) then
        allocate(tmp(2*n))
        tmp(1:n) = lines(1:n)
        call move_alloc(tmp, lines)
      end if
      n = n + 1
      lines(n) = buf
    end do
    close(u)
  end subroutine read_all_lines

  !> Lit une ligne de longueur quelconque (lecture non avancée par morceaux).
  subroutine read_line(u, line, ios)
    integer, intent(in) :: u
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out) :: ios
    character(len=1024) :: chunk
    integer :: n
    line = ''
    do
      read(u, '(a)', advance='no', iostat=ios, size=n) chunk
      line = line//chunk(1:n)
      if (ios /= 0) exit
    end do
    if (is_iostat_eor(ios)) ios = 0
  end subroutine read_line

  !> Ajoute x au tableau a (taille logique n), en l'agrandissant si besoin.
  subroutine grow_real(a, n, x)
    real(dp), allocatable, intent(inout) :: a(:)
    integer, intent(inout) :: n
    real(dp), intent(in) :: x
    real(dp), allocatable :: t(:)
    if (.not. allocated(a)) allocate(a(256))
    if (n == size(a)) then
      allocate(t(2*n))
      t(1:n) = a(1:n)
      call move_alloc(t, a)
    end if
    n = n + 1
    a(n) = x
  end subroutine grow_real

  !> Inverse d'une matrice 3x3 (pour le réseau réciproque).
  function inv3(a) result(b)
    real(dp), intent(in) :: a(3,3)
    real(dp) :: b(3,3), det
    b(1,1) = a(2,2)*a(3,3) - a(2,3)*a(3,2)
    b(1,2) = a(1,3)*a(3,2) - a(1,2)*a(3,3)
    b(1,3) = a(1,2)*a(2,3) - a(1,3)*a(2,2)
    b(2,1) = a(2,3)*a(3,1) - a(2,1)*a(3,3)
    b(2,2) = a(1,1)*a(3,3) - a(1,3)*a(3,1)
    b(2,3) = a(1,3)*a(2,1) - a(1,1)*a(2,3)
    b(3,1) = a(2,1)*a(3,2) - a(2,2)*a(3,1)
    b(3,2) = a(1,2)*a(3,1) - a(1,1)*a(3,2)
    b(3,3) = a(1,1)*a(2,2) - a(1,2)*a(2,1)
    det = a(1,1)*b(1,1) + a(1,2)*b(2,1) + a(1,3)*b(3,1)
    if (abs(det) < 1.0e-12_dp) call fatal('maille dégénérée (déterminant nul)')
    b = b/det
  end function inv3

end module m_util
