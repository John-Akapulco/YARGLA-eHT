!> Analyse par fragments (méthode des orbitales de fragments, FMO, et orbitales
!> cristallines de fragments, FCO) à partir des sorties de bind.
!>
!>  * Entrée bind : section FMO (ou FCO) = nombre de fragments, électrons de
!>    chaque fragment, listes d'atomes ; commentaires « ; ehtview-fragment k
!>    formule finite|extended ... » écrits par poscar2bind.py (facultatifs).
!>  * Bloc « FMO Analysis » de la sortie : énergies et occupations des orbitales
!>    de chaque fragment isolé (et coefficients si « wave functions » est imprimé).
!>    En mode FMO, bind calcule les fragments comme des molécules isolées (atomes
!>    de la maille, sans images) ; en mode FCO, à chaque point k, comme des
!>    sous-réseaux (orbitales cristallines de fragments).
!>  * « Fragment MO Occupations » et « AVERAGE FRAGMENT NET CHARGES » :
!>    occupations des orbitales de fragments dans le système (moyenne sur la
!>    zone de Brillouin pour un solide) et charges des fragments.
!>  * Fichier foo.bind.FMO (molécule) : énergies des orbitales moléculaires et
!>    matrice de charge OM x orbitales de fragments (lignes de somme 1).
!>  * Mode FCO : « Charge Matrix in FCO basis » à chaque point k (lignes de
!>    somme 1, malgré la mention « normalized to 2 electrons » de bind).
!>
!> Numérotation des orbitales de fragments : celle de bind, à la suite d'un
!> fragment à l'autre (fragment 1 : 1..n1, fragment 2 : n1+1..n1+n2, ...),
!> par énergie croissante dans chaque fragment.
module m_frag
  use m_util
  use m_bindout, only: bind_run
  implicit none
  private

  type, public :: fco_kpoint
    character(len=16) :: label = ''
    real(dp) :: k(3) = 0
    real(dp), allocatable :: fe(:)        ! (nfmo) énergies des orbitales de fragments à k
    real(dp), allocatable :: e(:)         ! (norb) énergies des orbitales cristallines à k
    real(dp), allocatable :: q(:,:)       ! (norb, nfmo) part de chaque FCO dans chaque OC
    real(dp), allocatable :: cr(:,:), ci(:,:)  ! (nfmo, max norb) coefficients de chaque FCO (parties réelle et
                                               ! imaginaire) sur les orbitales atomiques du fragment (ordre de bind)
    logical :: has_coef = .false.
  end type fco_kpoint

  type, public :: frag_set
    integer :: nfrag = 0, nfmo = 0
    character(len=3) :: keyword = ''                 ! 'FMO' ou 'FCO' dans l'entrée
    integer, allocatable :: atom_frag(:)             ! (nat) fragment de chaque atome (0 : aucun)
    integer, allocatable :: norb(:), first(:)        ! (nfrag) nombre d'orbitales, 1re orbitale globale
    real(dp), allocatable :: elec(:), charge(:)      ! électrons donnés, charge nette dans le système
    real(dp), allocatable :: qgiven(:)               ! charge donnée au fragment (--fragment-charges)
    character(len=32), allocatable :: formula(:)
    logical, allocatable :: finite(:)
    ! orbitales de fragments (fragments isolés)
    integer, allocatable :: fmo_frag(:), fmo_loc(:)  ! (nfmo)
    real(dp), allocatable :: e_iso(:), occ_iso(:), occ(:)
    character(len=96), allocatable :: comp(:)        ! composition en orbitales atomiques (texte)
    real(dp), allocatable :: cfo(:,:)                ! (nfmo, max norb) coefficients de chaque orbitale de fragment
                                                     ! sur les orbitales atomiques du fragment (ordre de bind)
    logical :: has_coef = .false.
    logical :: has_occ = .false., has_iso = .false.
    ! molécule : OM et matrice de charge OM x orbitales de fragments
    logical :: has_mol = .false.
    real(dp), allocatable :: mo_e(:), mo_occ(:), q(:,:)
    ! solide : orbitales cristallines de fragments à quelques points k
    integer :: nk = 0
    type(fco_kpoint), allocatable :: fk(:)
  end type frag_set

  public :: read_fragment_input, read_fmo_block, read_fragment_occupations, read_fmo_file, &
            read_mo_levels, read_fco_output

contains

  !> Lit la section FMO/FCO de l'entrée bind. fs%nfrag = 0 s'il n'y en a pas.
  subroutine read_fragment_input(fname, r, fs)
    character(len=*), intent(in) :: fname
    type(bind_run), intent(in) :: r
    type(frag_set), intent(out) :: fs
    character(len=LL), allocatable :: L(:)
    character(len=64) :: tok(64)
    character(len=LL) :: key
    integer :: nl, i, j, k, nt, f, a0, a1, ip, n
    logical :: ok
    real(dp) :: x

    call read_all_lines(fname, L, nl)
    allocate(fs%atom_frag(r%nat))
    fs%atom_frag = 0
    i = 0
    do while (i < nl)
      i = i + 1
      if (is_comment(L(i))) cycle
      key = upper(adjustl(L(i)))
      if (trim(key) /= 'FMO' .and. trim(key) /= 'FCO') cycle
      fs%keyword = trim(key)
      call next_data(i)
      fs%nfrag = to_int(adjustl(L(i)))
      if (fs%nfrag < 1) call fatal('section '//fs%keyword//' illisible dans '//trim(fname))
      n = fs%nfrag
      allocate(fs%norb(n), fs%first(n), fs%elec(n), fs%charge(n), fs%formula(n), fs%finite(n), fs%qgiven(n))
      fs%charge = 0
      fs%qgiven = 0
      fs%finite = (r%dim == 0)
      call next_data(i)
      call split(L(i), tok, nt)
      do f = 1, n
        call to_real(tok(f), x, ok)
        fs%elec(f) = x
      end do
      do f = 1, n
        call next_data(i)
        call split(L(i), tok, nt)
        do j = 1, nt
          ip = index(tok(j), '-')
          if (ip > 1) then
            a0 = to_int(tok(j)(1:ip-1))
            a1 = to_int(tok(j)(ip+1:))
          else
            a0 = to_int(tok(j))
            a1 = a0
          end if
          do k = a0, a1
            if (k >= 1 .and. k <= r%nat) fs%atom_frag(k) = f
          end do
        end do
      end do
      exit
    end do
    if (fs%nfrag == 0) return

    ! commentaires de poscar2bind.py : formule et caractère fini / étendu
    do f = 1, fs%nfrag
      fs%formula(f) = formula_of(r, fs%atom_frag, f)
    end do
    do i = 1, nl
      if (.not. startswith(upper(adjustl(L(i))), '; EHTVIEW-FRAGMENT')) cycle
      call split(L(i)(index(upper(L(i)), 'FRAGMENT') + 8:), tok, nt)
      if (nt < 3) cycle
      f = to_int(tok(1))
      if (f < 1 .or. f > fs%nfrag) cycle
      fs%formula(f) = tok(2)
      fs%finite(f) = (tok(3) == 'finite')
      do j = 4, nt - 1                       ! « charge q » : charge donnée au fragment
        if (tok(j) == 'charge') call to_real(tok(j + 1), fs%qgiven(f), ok)
      end do
    end do

    ! orbitales de chaque fragment, numérotation globale à la suite
    fs%norb = 0
    do j = 1, r%norb
      f = fs%atom_frag(r%orb_atom(j))
      if (f > 0) fs%norb(f) = fs%norb(f) + 1
    end do
    fs%nfmo = sum(fs%norb)
    k = 0
    do f = 1, fs%nfrag
      fs%first(f) = k + 1
      k = k + fs%norb(f)
    end do
    allocate(fs%fmo_frag(fs%nfmo), fs%fmo_loc(fs%nfmo), fs%e_iso(fs%nfmo), fs%occ_iso(fs%nfmo), &
             fs%occ(fs%nfmo), fs%comp(fs%nfmo))
    do f = 1, fs%nfrag
      do j = 1, fs%norb(f)
        fs%fmo_frag(fs%first(f) + j - 1) = f
        fs%fmo_loc(fs%first(f) + j - 1) = j
      end do
    end do
    fs%e_iso = 0
    fs%occ_iso = 0
    fs%occ = 0
    fs%comp = ''

  contains

    subroutine next_data(ii)
      integer, intent(inout) :: ii
      do
        ii = ii + 1
        if (ii > nl) call fatal('section '//fs%keyword//' tronquée dans '//trim(fname))
        if (.not. is_comment(L(ii))) return
      end do
    end subroutine next_data

  end subroutine read_fragment_input

  !> « C1 O1 » -> « CO » : formule d'un fragment, éléments dans l'ordre d'apparition.
  function formula_of(r, atom_frag, f) result(s)
    type(bind_run), intent(in) :: r
    integer, intent(in) :: atom_frag(:), f
    character(len=32) :: s
    character(len=4) :: el(32)
    integer :: cnt(32), ne, i, j
    ne = 0
    cnt = 0
    do i = 1, r%nat
      if (atom_frag(i) /= f) cycle
      j = findloc(el(1:ne), r%sym(i), dim=1)
      if (j == 0) then
        if (ne == size(el)) cycle
        ne = ne + 1
        el(ne) = r%sym(i)
        j = ne
      end if
      cnt(j) = cnt(j) + 1
    end do
    s = ''
    do j = 1, ne
      s = trim(s)//trim(el(j))
      if (cnt(j) > 1) s = trim(s)//itoa(cnt(j))
    end do
  end function formula_of

  !> Lit une matrice imprimée par bind (printmat) : blocs de colonnes, chaque bloc
  !> commence par une ligne d'en-tête « 1 2 3 ... » suivie de nrow lignes « i v1 v2 ... ».
  !> i pointe avant le premier en-tête ; il pointe ensuite sur la dernière ligne lue.
  subroutine read_printmat(L, nl, i, nrow, ncol, m)
    character(len=LL), intent(in) :: L(:)
    integer, intent(in) :: nl, nrow, ncol
    integer, intent(inout) :: i
    real(dp), intent(out) :: m(nrow, ncol)
    character(len=64) :: tok(32)
    integer :: nt, col0, j, row, c(32), nc
    logical :: ok
    m = 0
    col0 = 0
    do while (col0 < ncol)
      i = i + 1
      if (i > nl) call fatal('matrice tronquée dans la sortie bind')
      call split(L(i), tok, nt)
      if (nt == 0) cycle
      if (.not. all([(is_int(tok(j)), j = 1, nt)])) cycle
      if (to_int(tok(1)) /= col0 + 1) cycle
      nc = nt
      c(1:nc) = [(to_int(tok(j)), j = 1, nc)]
      do row = 1, nrow
        i = i + 1
        call split(L(i), tok, nt)
        do j = 1, min(nc, nt - 1)
          call to_real(tok(1+j), m(to_int(tok(1)), c(j)), ok)
        end do
      end do
      col0 = c(nc)
    end do
  end subroutine read_printmat

  !> Bloc « FMO Analysis » (fragments isolés) : énergies, occupations et, si les
  !> coefficients sont imprimés, composition approchée (c² normés) de chaque orbitale.
  subroutine read_fmo_block(fname, r, fs)
    character(len=*), intent(in) :: fname
    type(bind_run), intent(in) :: r
    type(frag_set), intent(inout) :: fs
    character(len=LL), allocatable :: L(:)
    integer :: nl, i, f, j, g
    real(dp), allocatable :: c(:,:)
    call read_all_lines(fname, L, nl)
    f = 0
    i = 0
    do while (i < nl)
      i = i + 1
      if (startswith(L(i), ';-o-o-o-o-o-o-o-o- END FMO')) exit
      if (startswith(L(i), '#Fragment ')) then
        f = to_int(L(i)(11:index(L(i), '<') - 1))
      else if (f > 0 .and. index(L(i), '***> REAL:') > 0) then
        allocate(c(fs%norb(f), fs%norb(f)))
        call read_printmat(L, nl, i, fs%norb(f), fs%norb(f), c)
        if (.not. allocated(fs%cfo)) then
          allocate(fs%cfo(fs%nfmo, maxval(fs%norb)))
          fs%cfo = 0
        end if
        do j = 1, fs%norb(f)
          fs%comp(fs%first(f) + j - 1) = composition(r, fs, f, c(j, :))
          fs%cfo(fs%first(f) + j - 1, 1:fs%norb(f)) = c(j, :)
        end do
        fs%has_coef = .true.
        deallocate(c)
      else if (f > 0 .and. index(L(i), 'Fragment Energies (in eV)') > 0) then
        do j = 1, fs%norb(f)
          g = fs%first(f) + j - 1
          call level_line(L(i + j), fs%e_iso(g), fs%occ_iso(g))
        end do
        i = i + fs%norb(f)
      end if
    end do
    fs%has_iso = (f > 0)
  end subroutine read_fmo_block

  !> « 12:--->  -9.35657  [2.000 Electrons] » -> énergie, occupation.
  subroutine level_line(s, e, occ)
    character(len=*), intent(in) :: s
    real(dp), intent(out) :: e, occ
    character(len=64) :: tok(8)
    integer :: nt, ip
    logical :: ok
    ip = index(s, '>')
    call split(s(ip+1:), tok, nt)
    call to_real(tok(1), e, ok)
    occ = 0
    if (nt >= 2) call to_real(tok(2)(2:), occ, ok)     ! « [2.000 »
  end subroutine level_line

  !> Les trois plus fortes contributions d'orbitales atomiques : « C1 pz 62 % · O2 s 21 % ».
  function composition(r, fs, f, c) result(s)
    type(bind_run), intent(in) :: r
    type(frag_set), intent(in) :: fs
    integer, intent(in) :: f
    real(dp), intent(in) :: c(:)
    character(len=96) :: s
    integer :: ao(size(c)), j, n, best, t
    real(dp) :: w(size(c)), tot
    ! orbitales atomiques du fragment, dans l'ordre de bind (atomes du fragment par numéro croissant)
    n = 0
    do j = 1, r%norb
      if (fs%atom_frag(r%orb_atom(j)) == f) then
        n = n + 1
        if (n <= size(c)) ao(n) = j
      end if
    end do
    w = c**2
    tot = sum(w)
    s = ''
    if (tot <= 0 .or. n /= size(c)) return
    w = w/tot
    do t = 1, 3
      best = maxloc(w, dim=1)
      if (w(best) < 0.05_dp) exit
      if (t == 1) then
        s = trim(r%sym(r%orb_atom(ao(best))))//itoa(r%orb_atom(ao(best)))//' '// &
            trim(r%orb_name(ao(best)))//' '//itoa(nint(100*w(best)))//'%'
      else
        s = trim(s)//' · '//trim(r%sym(r%orb_atom(ao(best))))//itoa(r%orb_atom(ao(best)))//' '// &
            trim(r%orb_name(ao(best)))//' '//itoa(nint(100*w(best)))//'%'
      end if
      w(best) = -1
    end do
  end function composition

  !> « Fragment MO Occupations » et « AVERAGE FRAGMENT NET CHARGES » de la sortie principale.
  subroutine read_fragment_occupations(fname, fs)
    character(len=*), intent(in) :: fname
    type(frag_set), intent(inout) :: fs
    character(len=LL), allocatable :: L(:)
    character(len=64) :: tok(8)
    integer :: nl, i, f, nt, j
    real(dp) :: x
    logical :: ok
    call read_all_lines(fname, L, nl)
    do i = 1, nl
      if (startswith(L(i), '# Fragment MO Occupations')) then
        f = 0
        j = i
        do while (j < nl)
          j = j + 1
          if (startswith(L(j), ';Fragment:')) then
            f = to_int(L(j)(11:))
            cycle
          end if
          call split(L(j), tok, nt)
          if (nt /= 2 .or. f < 1 .or. f > fs%nfrag) exit
          call to_real(tok(2), x, ok)
          if (to_int(tok(1)) >= 1 .and. to_int(tok(1)) <= fs%norb(f)) fs%occ(fs%first(f) + to_int(tok(1)) - 1) = x
        end do
        fs%has_occ = .true.
      else if (startswith(L(i), '# AVERAGE FRAGMENT NET CHARGES')) then
        do f = 1, fs%nfrag
          call split(L(i + f), tok, nt)
          ! bind : électrons fournis − électrons trouvés ; charge réelle = charge donnée + cet écart
          if (nt >= 2) call to_real(tok(2), fs%charge(f), ok)
          fs%charge(f) = fs%charge(f) + fs%qgiven(f)
        end do
      end if
    end do
  end subroutine read_fragment_occupations

  !> Fichier foo.bind.FMO (molécule) : énergies des OM et matrice de charge OM x FMO.
  subroutine read_fmo_file(fname, norb, fs)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: norb
    type(frag_set), intent(inout) :: fs
    character(len=LL), allocatable :: L(:)
    character(len=64), allocatable :: tok(:)
    integer :: nl, i, j, k, nt
    logical :: ok
    if (.not. file_exists(fname)) return
    call read_all_lines(fname, L, nl)
    allocate(fs%mo_e(norb), fs%q(norb, fs%nfmo), tok(fs%nfmo + 4))
    fs%q = 0
    do i = 1, nl
      if (startswith(L(i), '; Molecular orbital energies')) then
        do j = 1, norb
          call to_real(adjustl(L(i + j)), fs%mo_e(j), ok)
        end do
      else if (startswith(L(i), '; charge matrix')) then
        do j = 1, norb
          call split(L(i + j), tok, nt)
          do k = 1, min(nt, fs%nfmo)
            call to_real(tok(k), fs%q(j, k), ok)
          end do
        end do
        fs%has_mol = .true.
      end if
    end do
  end subroutine read_fmo_file

  !> Niveaux d'énergie et occupations des OM (bloc « Energies (in eV) and Occupation
  !> Numbers » qui n'est pas celui d'un fragment).
  subroutine read_mo_levels(fname, norb, fs)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: norb
    type(frag_set), intent(inout) :: fs
    character(len=LL), allocatable :: L(:)
    integer :: nl, i, j
    real(dp) :: e
    call read_all_lines(fname, L, nl)
    if (.not. allocated(fs%mo_occ)) allocate(fs%mo_occ(norb))
    fs%mo_occ = 0
    do i = 1, nl
      if (index(L(i), 'Energies (in eV)') == 0 .or. index(L(i), 'Fragment') > 0) cycle
      do j = 1, norb
        call level_line(L(i + j), e, fs%mo_occ(j))
      end do
      exit
    end do
  end subroutine read_mo_levels

  !> Sortie d'un calcul FCO à nk points k : énergies des orbitales de fragments à k,
  !> des orbitales cristallines, et matrice de charge dans la base des FCO.
  subroutine read_fco_output(fname, norb, fs, nk, labels, kk)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: norb, nk
    type(frag_set), intent(inout) :: fs
    character(len=16), intent(in) :: labels(:)
    real(dp), intent(in) :: kk(:,:)
    character(len=LL), allocatable :: L(:)
    integer :: nl, i, ik, f, j
    real(dp) :: occ
    real(dp), allocatable :: c(:,:)
    logical :: in_frag
    call read_all_lines(fname, L, nl)
    fs%nk = nk
    allocate(fs%fk(nk))
    do ik = 1, nk
      allocate(fs%fk(ik)%fe(fs%nfmo), fs%fk(ik)%e(norb), fs%fk(ik)%q(norb, fs%nfmo))
      fs%fk(ik)%fe = 0
      fs%fk(ik)%e = 0
      fs%fk(ik)%q = 0
      fs%fk(ik)%label = labels(ik)
      fs%fk(ik)%k = kk(:, ik)
    end do
    ik = 0
    f = 0
    in_frag = .false.
    i = 0
    do while (i < nl)
      i = i + 1
      if (startswith(L(i), ';***& Kpoint:')) then
        ik = ik + 1
        if (ik > nk) call fatal(trim(fname)//' : plus de points k que prévu')
      else if (ik == 0) then
        cycle
      else if (startswith(L(i), ';------------------ FMO Analysis')) then
        in_frag = .true.
      else if (startswith(L(i), ';-o-o-o-o-o-o-o-o- END FMO')) then
        in_frag = .false.
      else if (in_frag .and. startswith(L(i), '#Fragment ')) then
        f = to_int(L(i)(11:index(L(i), '<') - 1))
      else if (in_frag .and. f > 0 .and. index(L(i), '***> REAL:') > 0) then
        ! coefficients des FCO du fragment f à ce point k (OF en lignes, OA en colonnes), puis partie imaginaire
        if (.not. allocated(fs%fk(ik)%cr)) then
          allocate(fs%fk(ik)%cr(fs%nfmo, maxval(fs%norb)), fs%fk(ik)%ci(fs%nfmo, maxval(fs%norb)))
          fs%fk(ik)%cr = 0
          fs%fk(ik)%ci = 0
        end if
        allocate(c(fs%norb(f), fs%norb(f)))
        call read_printmat(L, nl, i, fs%norb(f), fs%norb(f), c)
        do j = 1, fs%norb(f)
          fs%fk(ik)%cr(fs%first(f) + j - 1, 1:fs%norb(f)) = c(j, :)
        end do
        fs%fk(ik)%has_coef = .true.
        do while (i < nl)
          if (index(L(i + 1), '***> IMAGINARY:') > 0 .or. index(L(i + 1), 'Fragment Energies') > 0 .or. &
              startswith(L(i + 1), '#Fragment ') .or. startswith(L(i + 1), ';-o-o-o')) exit
          i = i + 1
        end do
        if (index(L(i + 1), '***> IMAGINARY:') > 0) then
          i = i + 1
          call read_printmat(L, nl, i, fs%norb(f), fs%norb(f), c)
          do j = 1, fs%norb(f)
            fs%fk(ik)%ci(fs%first(f) + j - 1, 1:fs%norb(f)) = c(j, :)
          end do
        end if
        deallocate(c)
      else if (in_frag .and. f > 0 .and. index(L(i), 'Fragment Energies (in eV)') > 0) then
        do j = 1, fs%norb(f)
          call level_line(L(i + j), fs%fk(ik)%fe(fs%first(f) + j - 1), occ)
        end do
        i = i + fs%norb(f)
      else if (.not. in_frag .and. index(L(i), 'Energies (in eV)') > 0) then
        do j = 1, norb
          call level_line(L(i + j), fs%fk(ik)%e(j), occ)
        end do
        i = i + norb
      else if (index(L(i), 'Complete FCO Charge Matrix') > 0) then
        call read_printmat(L, nl, i, norb, fs%nfmo, fs%fk(ik)%q)
      end if
    end do
    if (ik /= nk) call fatal(trim(fname)//' : '//itoa(ik)//' points k lus au lieu de '//itoa(nk))
  end subroutine read_fco_output

end module m_frag
