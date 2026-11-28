!> Lecture d'un fichier COHPCAR.lobster (ou COOPCAR.lobster) de LOBSTER.
!>
!> Format (vérifié sur un fichier LOBSTER réel, calcul non polarisé en spin) :
!>   ligne 1 : commentaire
!>   ligne 2 : ncol  nspin  nE  Emin  Emax  E_F      (ncol inclut la courbe « Average »)
!>   ncol lignes d'étiquettes : « Average », « No.1:Na1->Sb2(3.286) »,
!>              « No.1:Na1[3s]->Sb2[5s](3.286) » (résolu en orbitales), ...
!>   nE lignes : E  puis, pour chaque colonne, (COHP, ICOHP) ; énergies déjà
!>              décalées pour que E_F = 0.
!> Seules les courbes « Average » et celles par liaison (sans « [ ») sont gardées.
!> Spin polarisé (nspin = 2) : on additionne les deux spins en supposant que
!> toutes les colonnes du spin 1 précèdent celles du spin 2 -- NON VÉRIFIÉ sur
!> un fichier réel.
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

contains

  subroutine read_lobster(fname, d)
    character(len=*), intent(in) :: fname
    type(lobster_data), intent(out) :: d
    character(len=:), allocatable :: line
    character(len=32), allocatable :: tok(:)
    character(len=96), allocatable :: lab(:)
    integer :: u, ios, ncol, i, j, nt, ic, keep, nval
    integer, allocatable :: idx(:)
    real(dp), allocatable :: v(:)
    real(dp) :: hdr(6)
    logical :: ok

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
    allocate(lab(ncol), idx(ncol))
    keep = 0
    do j = 1, ncol
      call read_line(u, line, ios)
      lab(j) = adjustl(line)
      if (index(lab(j), '[') == 0) then          ! Average ou liaison entière
        keep = keep + 1
        idx(keep) = j
      end if
    end do
    d%nc = keep
    allocate(d%e(d%ne), d%y(d%ne, keep), d%yint(d%ne, keep), d%label(keep))
    d%label = lab(idx(1:keep))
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
      do ic = 1, keep
        j = idx(ic)
        d%y(i, ic) = v(2*j)
        d%yint(i, ic) = v(2*j + 1)
        if (d%nspin == 2) then
          d%y(i, ic) = d%y(i, ic) + v(2*(j + ncol))
          d%yint(i, ic) = d%yint(i, ic) + v(2*(j + ncol) + 1)
        end if
      end do
    end do
    close(u)
  end subroutine read_lobster

end module m_lobster
