!> Lecture d'un fichier COHPCAR.lobster, COOPCAR.lobster ou COBICAR.lobster de LOBSTER.
!>
!> Format (le même pour les trois ; vérifié sur des fichiers LOBSTER réels et sur
!> le lecteur Cohpcar de pymatgen) :
!>   ligne 1 : commentaire
!>   ligne 2 : ncol  nspin  nE  Emin  Emax  E_F      (ncol inclut la courbe « Average »)
!>   ncol lignes d'étiquettes : « Average », « No.1:Na1->Sb2(3.286) »,
!>              « No.1:Na1[3s]->Sb2[5s](3.286) » (résolu en orbitales), ...
!>   nE lignes : E  puis, pour chaque colonne, (valeur, intégrale) ; énergies déjà
!>              décalées pour que E_F = 0. Spin polarisé (nspin = 2) : toutes les
!>              colonnes du spin 1, puis toutes celles du spin 2 ; on additionne.
!> COBI à plusieurs centres (cobiBetween avec 3 atomes ou plus) : pas de colonne
!> « Average », étiquettes « No.1:Ga1[0 0 0]->Ga2[1 0 0]->Ga3[0 0 0] », les
!> crochets donnant la maille de chaque atome (format de pymatgen, NON VÉRIFIÉ
!> sur un fichier réel).
!> Seules les courbes « Average » et celles par liaison entière (sans orbitale
!> entre crochets) sont lues. On en garde au plus MAXC : la moyenne, puis les
!> liaisons de plus grande |intégrale à E_F|, une seule par paire d'éléments et
!> par distance (les liaisons équivalentes ont la même courbe).
module m_lobster
  use m_util
  implicit none
  private

  type, public :: lobster_data
    character(len=512) :: file = ''
    integer :: ne = 0, nc = 0, nspin = 1
    real(dp) :: efermi = 0
    real(dp), allocatable :: e(:)            ! (ne) E - E_F
    real(dp), allocatable :: y(:,:)          ! (ne, nc) COHP (ou COOP)
    real(dp), allocatable :: yint(:,:)       ! intégrale (ICOHP)
    character(len=96), allocatable :: label(:)
  end type lobster_data

  public :: read_lobster
  integer, parameter :: MAXC = 8

contains

  !> Vrai si l'étiquette est résolue en orbitales : un crochet qui contient une
  !> lettre (« [3s] », « [2p_x] »), et non une maille (« [0 0 -1] »).
  logical function orbital_label(lab)
    character(len=*), intent(in) :: lab
    integer :: i, j, k
    orbital_label = .false.
    i = 1
    do
      j = index(lab(i:), '[')
      if (j == 0) return
      j = i + j - 1
      k = index(lab(j:), ']')
      if (k == 0) return
      k = j + k - 1
      if (verify(lab(j+1:k-1), '0123456789 -+') > 0) then
        orbital_label = .true.
        return
      end if
      i = k + 1
    end do
  end function orbital_label

  !> Clé d'une liaison pour reconnaître les liaisons équivalentes : éléments
  !> (triés pour deux centres) et distance arrondie au mÅ.
  !> « No.3:Na1->Cl2(2.8203) » -> « Cl-Na@2.820 » ; « Average » -> « Average ».
  function bond_key(lab) result(key)
    character(len=*), intent(in) :: lab
    character(len=96) :: key
    character(len=96) :: body, el(8)
    character(len=16) :: dtxt
    integer :: i, j, n, p, q
    real(dp) :: dist
    logical :: ok
    if (index(lab, 'Average') == 1) then
      key = 'Average'
      return
    end if
    body = lab(index(lab, ':') + 1:)
    dtxt = ''
    p = index(body, '(', back=.true.)
    if (p > 0) then
      q = index(body, ')', back=.true.)
      if (q > p) then
        call to_real(body(p+1:q-1), dist, ok)
        if (ok) write(dtxt, '(f0.3)') dist
      end if
      body = body(:p-1)
    end if
    ! atomes séparés par « -> » ; on garde les lettres de tête (symbole de l'élément)
    n = 0
    i = 1
    do while (n < size(el))
      j = index(body(i:), '->')
      n = n + 1
      if (j == 0) then
        el(n) = leading_letters(body(i:))
        exit
      end if
      el(n) = leading_letters(body(i:i+j-2))
      i = i + j + 1
    end do
    if (n == 2) then
      if (el(2) < el(1)) el(1:2) = [el(2), el(1)]
    end if
    key = trim(el(1))
    do i = 2, n
      key = trim(key)//'-'//trim(el(i))
    end do
    key = trim(key)//'@'//trim(dtxt)
  end function bond_key

  function leading_letters(s) result(t)
    character(len=*), intent(in) :: s
    character(len=96) :: t
    integer :: i
    character(len=:), allocatable :: a
    a = adjustl(s)
    t = ''
    do i = 1, len_trim(a)
      if (verify(a(i:i), 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz') > 0) exit
      t(i:i) = a(i:i)
    end do
  end function leading_letters

  subroutine read_lobster(fname, d)
    character(len=*), intent(in) :: fname
    type(lobster_data), intent(out) :: d
    character(len=:), allocatable :: line
    character(len=32), allocatable :: tok(:)
    character(len=96), allocatable :: lab(:), keys(:)
    integer :: u, ios, ncol, i, j, nt, ic, nall, nval, keep, k, i0
    integer, allocatable :: idx(:), order(:), pick(:)
    real(dp), allocatable :: v(:), y(:,:), yint(:,:), score(:)
    real(dp) :: hdr(6), t
    logical :: ok, dup

    ! les lignes de données font 1 + 2*ncol*nspin nombres (souvent > 4096 caractères) :
    ! lecture ligne à ligne avec read_line, sans limite de longueur
    open(newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
    if (ios /= 0) call fatal('impossible d''ouvrir '//trim(fname))
    call read_line(u, line, ios)                     ! ligne 1 : commentaire
    call read_line(u, line, ios)                     ! ligne 2 : en-tête
    allocate(tok(16))
    call split(line, tok, nt)
    if (nt < 6) call fatal(trim(fname)//' : en-tête LOBSTER illisible (ligne 2)')
    do j = 1, 6
      call to_real(tok(j), hdr(j), ok)
    end do
    ncol = nint(hdr(1))
    d%nspin = nint(hdr(2))
    d%ne = nint(hdr(3))
    d%efermi = hdr(6)
    d%file = fname
    ! 1. toutes les colonnes « Average » ou liaison entière
    allocate(lab(ncol), idx(ncol))
    nall = 0
    do j = 1, ncol
      call read_line(u, line, ios)
      lab(j) = adjustl(line)
      if (.not. orbital_label(lab(j))) then
        nall = nall + 1
        idx(nall) = j
      end if
    end do
    if (nall == 0) call fatal(trim(fname)//' : aucune courbe par liaison entière')
    allocate(d%e(d%ne), y(d%ne, nall), yint(d%ne, nall))
    deallocate(tok)
    nval = 1 + 2*ncol*d%nspin
    allocate(tok(nval + 1), v(nval))
    do i = 1, d%ne
      call read_line(u, line, ios)
      if (ios /= 0) call fatal(trim(fname)//' : fin de fichier avant la ligne de données n°'//itoa(i))
      call split(line, tok, nt)
      if (nt < nval) call fatal(trim(fname)//' : ligne de données incomplète n°'//itoa(i))
      do j = 1, nval
        call to_real(tok(j), v(j), ok)
      end do
      d%e(i) = v(1)
      do ic = 1, nall
        j = idx(ic)
        y(i, ic) = v(2*j)
        yint(i, ic) = v(2*j + 1)
        if (d%nspin == 2) then
          y(i, ic) = y(i, ic) + v(2*(j + ncol))
          yint(i, ic) = yint(i, ic) + v(2*(j + ncol) + 1)
        end if
      end do
    end do
    close(u)

    ! 2. choix des courbes affichées : « Average », puis les liaisons de plus grande
    !    |intégrale à E_F| (énergies déjà relatives à E_F), une seule par clé (éléments, distance)
    i0 = 1
    do i = 1, d%ne - 1
      if (d%e(i) <= 0 .and. d%e(i+1) > 0) i0 = i
    end do
    t = 0
    if (d%ne > 1 .and. d%e(i0+1) > d%e(i0)) t = min(1.0_dp, max(0.0_dp, -d%e(i0) / (d%e(i0+1) - d%e(i0))))
    allocate(score(nall), keys(nall), order(nall), pick(MAXC))
    do ic = 1, nall
      score(ic) = abs((1 - t) * yint(i0, ic) + t * yint(min(i0 + 1, d%ne), ic))
      keys(ic) = bond_key(lab(idx(ic)))
      order(ic) = ic
    end do
    do i = 2, nall                                   ! tri par score décroissant (insertion, stable)
      k = order(i)
      j = i - 1
      do while (j >= 1)
        if (score(order(j)) >= score(k)) exit
        order(j + 1) = order(j)
        j = j - 1
      end do
      order(j + 1) = k
    end do
    keep = 0
    do ic = 1, nall                                  ! la moyenne d'abord
      if (keys(ic) == 'Average') then
        keep = 1
        pick(1) = ic
        exit
      end if
    end do
    do i = 1, nall
      if (keep == MAXC) exit
      k = order(i)
      if (keys(k) == 'Average') cycle
      dup = .false.
      do j = 1, keep
        if (keys(pick(j)) == keys(k)) dup = .true.
      end do
      if (dup) cycle
      keep = keep + 1
      pick(keep) = k
    end do
    d%nc = keep
    allocate(d%y(d%ne, keep), d%yint(d%ne, keep), d%label(keep))
    do ic = 1, keep
      d%y(:, ic) = y(:, pick(ic))
      d%yint(:, ic) = yint(:, pick(ic))
      d%label(ic) = lab(idx(pick(ic)))
    end do
  end subroutine read_lobster

end module m_lobster
