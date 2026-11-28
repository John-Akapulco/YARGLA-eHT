!> Lecture des fichiers produits par bind (YAeHMOP) :
!>   foo.bind.out   : structure, orbitales, DOS, DOS projetées, COOP, niveau de Fermi
!>   foo.bind.band  : structure de bandes le long d'un chemin de points k
!> et de quelques informations du fichier d'entrée foo.bind (type des COOP).
!>
!> Formats vérifiés sur bind compilé depuis github.com/greglandrum/yaehmop
!> (commit 4ded45b). Les DOS et COOP sont écrits par bind comme des « bâtons »
!> (poids, énergie) : l'élargissement est fait ailleurs (m_broaden).
module m_bindout
  use m_util
  implicit none
  private

  !> Une courbe en bâtons : poids w(i) à l'énergie e(i).
  type, public :: stick_curve
    character(len=80)  :: label = ''
    character(len=16)  :: kind = ''      ! 'DOS', 'COOP' ou 'HP'
    real(dp), allocatable :: w(:), e(:)
    integer  :: n = 0
    real(dp) :: avg = 0                  ! valeur moyenne imprimée par bind (COOP)
    real(dp) :: dist = 0                 ! distance de la liaison (COOP), Å
    integer  :: nbonds = 0               ! nombre de liaisons moyennées
    integer, allocatable :: orbs(:)      ! orbitales d'une projection (PDOS)
  end type stick_curve

  type, public :: bind_run
    character(len=256) :: title = ''
    integer :: nat = 0, norb = 0
    character(len=4), allocatable :: sym(:)        ! symbole de chaque atome
    real(dp), allocatable :: pos(:,:)              ! (3, nat) positions cartésiennes, Å
    real(dp) :: lat(3,3) = 0                       ! colonnes = vecteurs a, b, c (Å)
    integer  :: dim = 0
    real(dp) :: rho = 0, fermi = 0, electrons = 0
    logical  :: has_fermi = .false.
    integer, allocatable :: orb_atom(:)            ! atome portant chaque orbitale
    character(len=8), allocatable :: orb_name(:)   ! 's', 'px', 'dxy', ...
    character(len=1), allocatable :: orb_l(:)      ! 's', 'p', 'd', 'f'
    type(stick_curve) :: tdos
    type(stick_curve), allocatable :: pdos(:), coop(:)
    integer :: npdos = 0, ncoop = 0
  end type bind_run

  type, public :: band_data
    integer :: nspecial = 0, nper = 0, norb = 0, nk = 0
    character(len=16), allocatable :: splabel(:)
    real(dp), allocatable :: spk(:,:)     ! (3, nspecial) coordonnées réduites
    real(dp), allocatable :: k(:,:)       ! (3, nk)
    real(dp), allocatable :: e(:,:)       ! (norb, nk)
  end type band_data

  public :: read_bind_out, read_band, read_input_info, ao_short_name

contains

  !> Nom court d'une orbitale à partir du libellé bind ('2px' -> 'px', '3z2' -> 'dz2').
  function ao_short_name(s) result(r)
    character(len=*), intent(in) :: s
    character(len=8) :: r
    integer :: i
    i = verify(s, '0123456789 ')
    if (i == 0) then
      r = '?'
      return
    end if
    r = s(i:)
    if (r == 'z2') r = 'dz2'          ! bind écrit « 3z2 » pour dz2
    if (r == 'dx2-y2') r = 'dx2y2'
  end function ao_short_name

  !> Lit une courbe entre '#BEGIN CURVE' (ligne i) et '#END CURVE'.
  subroutine read_curve(lines, nl, i, c)
    character(len=LL), intent(in) :: lines(:)
    integer, intent(in) :: nl
    integer, intent(inout) :: i
    type(stick_curve), intent(inout) :: c
    character(len=64) :: tok(8)
    integer :: nt
    real(dp) :: x, y
    logical :: ok1, ok2
    c%n = 0
    if (allocated(c%w)) deallocate(c%w)
    if (allocated(c%e)) deallocate(c%e)
    allocate(c%w(256), c%e(256))
    do
      i = i + 1
      if (i > nl) call fatal('courbe non terminée (#END CURVE manquant)')
      if (startswith(lines(i), '#END CURVE')) exit
      call split(lines(i), tok, nt)
      if (nt < 2) cycle
      call to_real(tok(1), x, ok1)
      call to_real(tok(2), y, ok2)
      if (.not. (ok1 .and. ok2)) cycle
      nt = c%n
      call grow_real(c%w, nt, x)
      call grow_real(c%e, c%n, y)
    end do
  end subroutine read_curve

  !> Lit foo.bind.out.
  subroutine read_bind_out(fname, r)
    character(len=*), intent(in) :: fname
    type(bind_run), intent(out) :: r
    character(len=LL), allocatable :: L(:)
    character(len=64) :: tok(16)
    integer :: nl, i, j, nt, k, ip, iq, section, icoop, iavg
    integer :: ia, ib, cell(3)
    real(dp) :: x, d(3)
    logical :: ok
    type(stick_curve), allocatable :: tmp(:)

    call read_all_lines(fname, L, nl)
    allocate(r%pdos(64), r%coop(256))
    section = 0
    iavg = 0
    i = 0
    do while (i < nl)
      i = i + 1
      if (startswith(L(i), '#JOB_TITLE:')) then
        r%title = adjustl(L(i)(index(L(i), ':') + 1:))

      else if (startswith(L(i), '# NUMBER OF ATOMS:')) then
        read(L(i+1), *) r%nat
        allocate(r%sym(r%nat), r%pos(3, r%nat))

      else if (startswith(L(i), '# ATOMIC POSITIONS')) then
        do j = 1, r%nat
          call split(L(i+j), tok, nt)
          r%sym(j) = element_case(tok(2))      ! bind écrit « SB » : on remet « Sb »
          do k = 1, 3
            call to_real(tok(2+k), r%pos(k, j), ok)
          end do
        end do
        i = i + r%nat

      else if (startswith(L(i), '#Dimensionality:')) then
        read(L(i)(index(L(i), ':') + 1:), *) r%dim

      else if (startswith(L(i), '#Lattice Vectors')) then
        do j = 1, r%dim
          call split(L(i+j), tok, nt)            ! "(a) x y z"
          do k = 1, 3
            call to_real(tok(1+k), r%lat(k, j), ok)
          end do
        end do
        i = i + r%dim

      else if (startswith(L(i), '; RHO =')) then
        read(L(i)(index(L(i), '=') + 1:), *) r%rho

      else if (startswith(L(i), '#Num_Orbitals:')) then
        read(L(i)(index(L(i), ':') + 1:), *) r%norb
        allocate(r%orb_atom(r%norb), r%orb_name(r%norb), r%orb_l(r%norb))
        r%orb_atom = 0
        r%orb_name = '?'
        r%orb_l = '?'

      else if (startswith(L(i), '; Orbital Mapping')) then
        ! lignes du type « 12 <tab> FE(  4) 3dxy »
        do j = 1, r%norb
          ip = index(L(i+j), '(')
          iq = index(L(i+j), ')')
          if (ip == 0 .or. iq == 0) call fatal('Orbital Mapping illisible dans '//trim(fname))
          r%orb_atom(j) = to_int(L(i+j)(ip+1:iq-1))
          r%orb_name(j) = ao_short_name(adjustl(L(i+j)(iq+1:)))
          r%orb_l(j) = r%orb_name(j)(1:1)
          if (r%orb_l(j) == 'p' .or. r%orb_l(j) == 's') cycle
          if (r%orb_l(j) /= 'd' .and. r%orb_l(j) /= 'f') r%orb_l(j) = 'f'
        end do
        i = i + r%norb

      else if (startswith(L(i), '### TOTAL DENSITY OF STATES')) then
        section = 1
      else if (startswith(L(i), '### PROJECTED DENSITY OF STATES')) then
        section = 2
        r%npdos = r%npdos + 1
        if (r%npdos > size(r%pdos)) then
          allocate(tmp(2*size(r%pdos)))
          tmp(1:size(r%pdos)) = r%pdos
          call move_alloc(tmp, r%pdos)
        end if
      else if (section == 2 .and. (startswith(L(i), 'ORBITAL') .or. startswith(L(i), 'ATOM') &
               .or. startswith(L(i), 'FMO'))) then
        call parse_proj(L(i), r%pdos(r%npdos))
      else if (startswith(L(i), '# COOP (Crystal Orbital')) then
        section = 3
        r%ncoop = 0
      else if (section == 3 .and. startswith(L(i), '; Contributions to this COOP')) then
        r%ncoop = r%ncoop + 1
        if (r%ncoop > size(r%coop)) call fatal('trop de courbes COOP (> 256)')
        r%coop(r%ncoop)%kind = 'COOP'
        r%coop(r%ncoop)%nbonds = 0
      else if (section == 3 .and. startswith(L(i), '; COOP between')) then
        ! « ; COOP between atoms 1 and 2 in cell: ( 0 0 -1 ). »
        icoop = r%ncoop
        r%coop(icoop)%nbonds = r%coop(icoop)%nbonds + 1
        if (r%coop(icoop)%nbonds == 1 .and. index(L(i), 'atoms') > 0) then
          call split(L(i)(index(L(i), 'atoms') + 5:), tok, nt)  ! "1 and 2 in cell: ( 0 0 -1 )."
          ia = to_int(tok(1))
          ib = to_int(tok(3))
          ip = index(L(i), '(')
          iq = index(L(i), ')')
          call split(L(i)(ip+1:iq-1), tok, nt)
          do k = 1, 3
            cell(k) = nint(to_real_f(tok(k)))
          end do
          if (ia >= 1 .and. ib >= 1 .and. ia <= r%nat .and. ib <= r%nat) then
            d = r%pos(:, ib) + matmul(r%lat, real(cell, dp)) - r%pos(:, ia)
            r%coop(icoop)%dist = sqrt(sum(d**2))
            r%coop(icoop)%label = trim(r%sym(ia))//'-'//trim(r%sym(ib))
          end if
        end if

      else if (startswith(L(i), '#BEGIN CURVE')) then
        select case (section)
        case (1)
          call read_curve(L, nl, i, r%tdos)
          r%tdos%kind = 'DOS'
          r%tdos%label = 'total'
        case (2)
          call read_curve(L, nl, i, r%pdos(r%npdos))
          r%pdos(r%npdos)%kind = 'DOS'
        case (3)
          call read_curve(L, nl, i, r%coop(r%ncoop))
        end select

      else if (startswith(L(i), '#Fermi_Energy:')) then
        read(L(i)(index(L(i), ':') + 1:), *) r%fermi
        r%has_fermi = .true.

      else if (startswith(L(i), 'There are a total of') .and. r%electrons == 0) then
        call split(L(i), tok, nt)
        call to_real(tok(6), r%electrons, ok)   ! « There are a total of 8.000000 electrons. »

      else if (startswith(L(i), '; Average Values of COOP')) then
        do
          if (i + 1 > nl) exit
          if (.not. startswith(L(i+1), '(')) exit
          i = i + 1
          iavg = iavg + 1
          ip = index(L(i), ':', back=.true.)
          call to_real(adjustl(L(i)(ip+1:)), x, ok)
          if (iavg <= r%ncoop) r%coop(iavg)%avg = x
        end do
      end if
    end do

    if (r%nat == 0) call fatal(trim(fname)//' : aucune position atomique trouvée')
    call complete_lattice(r)
    if (r%norb == 0) call fatal(trim(fname)//' : nombre d''orbitales introuvable')
    if (r%tdos%n == 0) call warn(trim(fname)//' : pas de DOS (mot-clé « Average Properties » absent ?)')
    if (any(r%orb_atom == 0)) call fatal(trim(fname)// &
      ' : pas de « Orbital Mapping ». Ajoutez « orbital mapping » dans le bloc Print de l''entrée bind.')
    do j = 1, r%npdos
      call label_projection(r, r%pdos(j))
    end do
  end subroutine read_bind_out

  !> Systèmes 1D ou 2D : on complète la base par des vecteurs orthogonaux de
  !> 20 Å (sans effet physique : ils ne servent qu'au réseau réciproque et au dessin).
  subroutine complete_lattice(r)
    type(bind_run), intent(inout) :: r
    real(dp) :: a(3), e(3)
    integer :: m
    if (r%dim >= 3) return
    if (r%dim == 0) then
      r%lat = 0
      r%lat(1,1) = 20; r%lat(2,2) = 20; r%lat(3,3) = 20
      return
    end if
    if (r%dim == 1) then
      ! b : axe cartésien le moins aligné avec a, rendu orthogonal à a
      a = r%lat(:, 1)/sqrt(sum(r%lat(:, 1)**2))
      m = minloc(abs(a), dim=1)
      e = 0
      e(m) = 1
      e = e - dot_product(e, a)*a
      r%lat(:, 2) = 20.0_dp*e/sqrt(sum(e**2))
    end if
    e = cross(r%lat(:, 1), r%lat(:, 2))
    r%lat(:, 3) = 20.0_dp*e/sqrt(sum(e**2))
  contains
    pure function cross(x, y) result(z)
      real(dp), intent(in) :: x(3), y(3)
      real(dp) :: z(3)
      z = [x(2)*y(3) - x(3)*y(2), x(3)*y(1) - x(1)*y(3), x(1)*y(2) - x(2)*y(1)]
    end function cross
  end subroutine complete_lattice

  !> « SB » -> « Sb », « C » -> « C ».
  function element_case(t) result(r)
    character(len=*), intent(in) :: t
    character(len=4) :: r
    integer :: i, c
    r = upper(adjustl(t))
    do i = 2, len_trim(r)
      c = iachar(r(i:i))
      if (c >= iachar('A') .and. c <= iachar('Z')) r(i:i) = achar(c + 32)
    end do
  end function element_case

  real(dp) function to_real_f(t)
    character(len=*), intent(in) :: t
    logical :: ok
    call to_real(t, to_real_f, ok)
  end function to_real_f

  !> Ligne « ORBITAL 1 1.000000,5 1.000000, » : mémorise les orbitales (ou atomes).
  subroutine parse_proj(line, c)
    character(len=*), intent(in) :: line
    type(stick_curve), intent(inout) :: c
    character(len=64), allocatable :: tok(:)
    integer :: nt, j, m
    allocate(tok(len_trim(line)/2 + 4))
    call split(line, tok, nt)
    m = (nt - 1)/2
    allocate(c%orbs(m))
    do j = 1, m
      c%orbs(j) = to_int(tok(2*j))
    end do
    if (startswith(line, 'ATOM')) then
      c%kind = 'ATOM'                    ! provisoire : remplacé par 'DOS' à la lecture de la courbe
      c%label = 'ATOM'
    else if (startswith(line, 'FMO')) then
      c%label = 'FMO'
    else
      c%label = 'ORBITAL'
    end if
  end subroutine parse_proj

  !> Donne un nom lisible à une projection : « C-s », « K-p », « C-pz », « Fe », « proj3 ».
  subroutine label_projection(r, c)
    type(bind_run), intent(in) :: r
    type(stick_curve), intent(inout) :: c
    character(len=4) :: el
    character(len=1) :: l
    integer :: j
    logical :: same
    if (.not. allocated(c%orbs)) return
    if (size(c%orbs) == 0) return
    if (c%label == 'ORBITAL') then
      el = r%sym(r%orb_atom(c%orbs(1)))
      l = r%orb_l(c%orbs(1))
      same = .true.
      do j = 2, size(c%orbs)
        same = same .and. r%sym(r%orb_atom(c%orbs(j))) == el .and. r%orb_l(c%orbs(j)) == l
      end do
      if (same) then
        c%label = trim(el)//'-'//l
        ! une seule orbitale de la couche (px, dxy...) sur tous les atomes : on la nomme
        if (all(r%orb_name(c%orbs) == r%orb_name(c%orbs(1)))) c%label = trim(el)//'-'//trim(r%orb_name(c%orbs(1)))
      else
        c%label = 'proj'
      end if
    else if (c%label == 'ATOM') then
      el = r%sym(c%orbs(1))
      same = all(r%sym(c%orbs) == el)
      if (same .and. size(c%orbs) == 1) then
        c%label = trim(el)//itoa(c%orbs(1))
      else if (same) then
        c%label = trim(el)
      else
        c%label = 'atomes'
      end if
    end if
  end subroutine label_projection

  !> Lit foo.bind.band (structure de bandes).
  subroutine read_band(fname, b)
    character(len=*), intent(in) :: fname
    type(band_data), intent(out) :: b
    character(len=LL), allocatable :: L(:)
    character(len=64) :: tok(8)
    integer :: nl, i, j, nt, ik, nfound
    integer :: hdr(3)
    logical :: ok

    call read_all_lines(fname, L, nl)
    i = 0
    do while (i < nl)
      i = i + 1
      if (startswith(L(i), '#BAND_DATA')) exit
    end do
    if (i >= nl) call fatal(trim(fname)//' : en-tête #BAND_DATA absent')
    ! 3 lignes d'en-tête : nb points spéciaux, nb points par segment, nb orbitales
    nfound = 0
    do while (nfound < 3)
      i = i + 1
      if (is_comment(L(i))) cycle
      call split(L(i), tok, nt)
      nfound = nfound + 1
      hdr(nfound) = to_int(tok(1))
    end do
    b%nspecial = hdr(1)
    b%nper = hdr(2)
    b%norb = hdr(3)
    allocate(b%splabel(b%nspecial), b%spk(3, b%nspecial))
    nfound = 0
    do while (nfound < b%nspecial)
      i = i + 1
      if (is_comment(L(i))) cycle
      call split(L(i), tok, nt)
      nfound = nfound + 1
      b%splabel(nfound) = tok(1)
      do j = 1, 3
        call to_real(tok(1+j), b%spk(j, nfound), ok)
      end do
    end do
    ! points k : « ; K point: kx ky kz » suivi de norb énergies
    b%nk = 0
    do j = i, nl
      if (startswith(L(j), '; K point:')) b%nk = b%nk + 1
    end do
    allocate(b%k(3, b%nk), b%e(b%norb, b%nk))
    ik = 0
    do while (i < nl)
      i = i + 1
      if (.not. startswith(L(i), '; K point:')) cycle
      ik = ik + 1
      read(L(i)(index(L(i), ':') + 1:), *) b%k(:, ik)
      do j = 1, b%norb
        read(L(i+j), *) b%e(j, ik)
      end do
      i = i + b%norb
    end do
  end subroutine read_band

  !> Informations tirées du fichier d'entrée foo.bind lui-même :
  !>  * is_hp(n) : la n-ième courbe COOP est une population de Hamilton (H-Atom...) ;
  !>  * jumps    : segments du chemin de bandes qui sont des « sauts » (ligne de
  !>               commentaire « ; ehtview-jumps: 4 9 » écrite par poscar2bind.py).
  subroutine read_input_info(fname, is_hp, nhp, jumps, njumps)
    character(len=*), intent(in) :: fname
    logical, intent(out) :: is_hp(:)
    integer, intent(out) :: nhp, jumps(:), njumps
    character(len=LL), allocatable :: L(:)
    character(len=64) :: tok(32)
    integer :: nl, i, n, j, nt, which, nwh
    integer :: whichs(size(is_hp))
    logical :: hp(size(is_hp))

    is_hp = .false.
    nhp = 0
    njumps = 0
    if (.not. file_exists(fname)) return
    call read_all_lines(fname, L, nl)
    nwh = 0
    i = 0
    do while (i < nl)
      i = i + 1
      if (startswith(upper(L(i)), '; EHTVIEW-JUMPS:')) then
        call split(L(i)(index(L(i), ':') + 1:), tok, nt)
        do j = 1, nt
          njumps = njumps + 1
          jumps(njumps) = to_int(tok(j))
        end do
      end if
      if (is_comment(L(i))) cycle
      if (trim(upper(adjustl(L(i)))) /= 'COOP') cycle
      call next_data(L, nl, i)
      n = to_int(adjustl(L(i)))
      do j = 1, n
        call next_data(L, nl, i)
        call split(L(i), tok, nt)
        which = to_int(tok(2))
        if (any(whichs(1:nwh) == which)) cycle
        nwh = nwh + 1
        whichs(nwh) = which
        hp(nwh) = startswith(upper(tok(1)), 'H-')
      end do
    end do
    ! bind range les courbes par numéro « which » croissant
    do j = 1, nwh
      n = minloc(whichs(1:nwh), dim=1)
      is_hp(j) = hp(n)
      if (is_hp(j)) nhp = nhp + 1
      whichs(n) = huge(1)
    end do
  end subroutine read_input_info

  subroutine next_data(L, nl, i)
    character(len=LL), intent(in) :: L(:)
    integer, intent(in) :: nl
    integer, intent(inout) :: i
    do
      i = i + 1
      if (i > nl) call fatal('fin de fichier inattendue dans l''entrée bind')
      if (.not. is_comment(L(i))) return
    end do
  end subroutine next_data

end module m_bindout
