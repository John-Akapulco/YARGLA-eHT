!> yargla-eht -- visualiseur léger pour les calculs Hückel étendu de YAeHMOP (bind).
!>
!> Usage :  yargla-eht foo.bind [options]
!>
!> Lit foo.bind.out et foo.bind.band (bind doit avoir tourné), lance si besoin
!> deux petits calculs bind supplémentaires (orbitales à quelques points k,
!> fat bands le long du chemin), élargit DOS et COOP, et écrit une page HTML
!> autonome foo_view.html (aucun serveur, aucune bibliothèque : double-cliquer).
!>
!> Options :
!>   -smear M        DOS, PDOS, COOP : tetra (méthode des tétraèdres, bords de bande exacts ; défaut pour
!>                   une chaîne, une couche ou un cristal) ou gauss (bâtons de bind élargis par des gaussiennes)
!>   -sigma S        gauss : largeur des gaussiennes (eV) [0.15] ; tetra : lissage gaussien après intégration
!>                   (eV) [chaîne 0.02, sinon 0.1], 0 = courbe brute
!>   -de D           pas en énergie de la grille (eV)                  [0.02]
!>   -k LAB k1 k2 k3 ajoute un point k (coordonnées réduites) pour les orbitales
!>   -nospecial      n'utilise pas les points spéciaux du chemin pour les orbitales
!>   -nomid          n'ajoute pas les milieux des segments (ex. k = pi/2a entre 0 et pi/a)
!>   -noorb          pas de calcul d'orbitales à k
!>   -nofat          pas de fat bands
!>   -fatorb         fat bands par orbitale (C-px, C-py, C-pz...) au lieu de par couche (C-s, C-p)
!>   -nofrag         pas d'analyse par fragments (même si l'entrée a une section FMO/FCO)
!>   -lobster F      ajoute un COHPCAR.lobster (−COHP) pour comparaison
!>   -lobcoop F      ajoute un COOPCAR.lobster
!>   -lobcobi F      ajoute un COBICAR.lobster (COBI, intégrale = ICOBI, indice de liaison)
!>   -bind EXE       exécutable bind      [variable EHT_BIND, sinon « bind »]
!>   -template F     modèle HTML          [variable EHTVIEW_TEMPLATE, sinon celui de l'installation]
!>   -o F            fichier HTML produit [foo_view.html]
program yargla_eht
  use m_util
  use m_bindout
  use m_kruns
  use m_frag
  use m_tetra
  use m_lobster
  use m_json
  implicit none

#ifndef TEMPLATE_DEFAULT
#define TEMPLATE_DEFAULT "yargla_eht_template.html"
#endif

  character(len=LL) :: bindfile = '', base, outhtml = '', templ = '', bindexe = '', arg
  character(len=LL) :: lobfile = '', lobcoopfile = '', lobcobifile = '', fkorb, ffat
  real(dp) :: sigma = 0.15_dp, de = 0.02_dp
  logical :: sigma_set = .false., de_set = .false.
  logical :: do_orb = .true., do_fat = .true., use_special = .true., use_mid = .true., changed
  logical :: fat_by_orb = .false., do_frag = .true.
  type(frag_set) :: fs
  character(len=LL) :: ffrag, ffco, flev
  character(len=8) :: smear = 'tetra'
  logical :: lev_changed
  integer :: nuser = 0
  character(len=16) :: ulab(64)
  real(dp) :: uk(3, 64)

  type(bind_run) :: r
  type(band_data) :: b
  type(lobster_data) :: lob, lobc, lobb
  logical :: has_band, is_hp(256)
  integer :: nhp, jumps(64), njumps

  ! axe des bandes
  real(dp), allocatable :: xk(:)
  logical, allocatable :: keep(:)
  integer, allocatable :: kept(:), brk(:)
  integer :: nkept, nbrk, nticks
  real(dp) :: tickx(256)
  character(len=40) :: tickl(256)

  ! orbitales à k et fat bands
  type(kpoint_wf), allocatable :: kw(:), fw(:)
  integer :: nko
  character(len=16) :: klab(128)
  real(dp) :: kko(3, 128)
  integer :: ngroups
  character(len=16) :: glabel(64)
  integer, allocatable :: gid(:)
  real(dp), allocatable :: fat(:,:,:)          ! (ngroups, norb, nkept)
  logical :: fat_ok = .false., orb_ok = .false.

  ! grille d'énergie
  real(dp), allocatable :: grid(:)
  integer :: ng
  real(dp) :: emin, emax

  integer :: i, j, ia
  real(dp) :: rec(3,3), dk(3)

  call parse_args()
  base = bindfile
  if (len_trim(base) > 5) then
    if (base(len_trim(base)-4:len_trim(base)) == '.bind') base = base(1:len_trim(base)-5)
  end if
  if (len_trim(outhtml) == 0) outhtml = trim(base)//'_view.html'
  if (len_trim(bindexe) == 0) then
    call get_environment_variable('EHT_BIND', bindexe)
    if (len_trim(bindexe) == 0) bindexe = 'bind'
  end if
  if (len_trim(templ) == 0) then
    call get_environment_variable('EHTVIEW_TEMPLATE', templ)
    if (len_trim(templ) == 0) templ = TEMPLATE_DEFAULT
  end if
  if (.not. file_exists(templ)) call fatal('modèle HTML introuvable : '//trim(templ))

  ! ---------------------------------------------------------------- lecture
  if (.not. file_exists(trim(bindfile)//'.out')) &
    call fatal(trim(bindfile)//'.out absent : lancez d''abord  bind '//trim(bindfile))
  write(*, '(a)') 'yargla-eht : lecture de '//trim(bindfile)//'.out'
  call read_bind_out(trim(bindfile)//'.out', r)
  call read_input_info(bindfile, is_hp, nhp, jumps, njumps)
  do i = 1, r%ncoop
    if (is_hp(i)) r%coop(i)%kind = 'HP'
  end do
  write(*, '(a)') '  '//itoa(r%nat)//' atomes, '//itoa(r%norb)//' orbitales, '// &
    itoa(r%npdos)//' DOS projetées, '//itoa(r%ncoop)//' courbes COOP/HP'

  has_band = file_exists(trim(bindfile)//'.band')
  if (has_band) then
    call read_band(trim(bindfile)//'.band', b)
    call band_axis()
    write(*, '(a)') '  bandes : '//itoa(b%nk)//' points k, '//itoa(b%nspecial)//' points spéciaux'
  end if

  ! ---------------------------------------------------------- orbitales à k
  nko = 0
  if (do_orb) then
    if (has_band .and. use_special) then
      do i = 1, b%nspecial
        if (any([(sum(abs(kko(:, j) - b%spk(:, i))) < 1.0e-6_dp, j = 1, nko)])) cycle
        nko = nko + 1
        klab(nko) = b%splabel(i)
        kko(:, nko) = b%spk(:, i)
      end do
      ! milieux des segments (hors sauts) : k = pi/2a entre Gamma et X, etc.
      if (use_mid) then
        do i = 1, b%nspecial - 1
          if (any(jumps(1:njumps) == i - 1)) cycle
          if (any([(sum(abs(kko(:, j) - 0.5_dp*(b%spk(:, i) + b%spk(:, i+1)))) < 1.0e-6_dp, &
                    j = 1, nko)])) cycle
          nko = nko + 1
          klab(nko) = '('//trim(b%splabel(i))//'+'//trim(b%splabel(i+1))//')/2'
          kko(:, nko) = 0.5_dp*(b%spk(:, i) + b%spk(:, i+1))
        end do
      end if
    else if (.not. has_band .and. nuser == 0) then
      nko = 1
      klab(1) = 'G'
      kko(:, 1) = 0
    end if
    do i = 1, nuser
      nko = nko + 1
      klab(nko) = ulab(i)
      kko(:, nko) = uk(:, i)
    end do
    if (nko > 0) then
      fkorb = trim(base)//'.korb.bind'
      call write_k_input(bindfile, fkorb, kko, nko, 'orb', changed)
      if (changed) call run_bind(bindexe, fkorb)
      allocate(kw(nko))
      call read_k_output(trim(fkorb)//'.out', r%norb, kw, nko, .true.)
      do i = 1, nko
        kw(i)%label = klab(i)
        kw(i)%k = kko(:, i)
      end do
      orb_ok = .true.
      write(*, '(a)') '  orbitales cristallines à '//itoa(nko)//' points k'
    end if
  end if

  ! ------------------------------------------------------------- fat bands
  call make_groups()
  if (do_fat .and. has_band) then
    if (real(nkept, dp)*real(r%norb, dp)**2 > 3.0e7_dp) then
      call warn('fat bands ignorées (trop de données : réduisez --band-npts ou utilisez -nofat)')
    else
      ffat = trim(base)//'.fat.bind'
      call write_k_input(bindfile, ffat, b%k(:, kept), nkept, 'fat', changed)
      if (changed) call run_bind(bindexe, ffat)
      allocate(fw(nkept))
      call read_k_output(trim(ffat)//'.out', r%norb, fw, nkept, .false.)
      allocate(fat(ngroups, r%norb, nkept))
      fat = 0
      do i = 1, nkept
        do j = 1, r%norb
          fat(gid(j), :, i) = fat(gid(j), :, i) + fw(i)%q(:, j)
        end do
      end do
      write(*, '(a,f8.4,a)') '  fat bands : écart max des énergies avec le fichier .band = ', &
        maxval([(maxval(abs(fw(i)%e - b%e(:, kept(i)))), i = 1, nkept)]), ' eV'
      fat_ok = .true.
    end if
  end if

  ! ------------------------------------------------------- fragments (FMO / FCO)
  call read_fragment_input(bindfile, r, fs)
  if (fs%nfrag > 0 .and. do_frag) then
    ! orbitales des fragments isolés, avec leurs coefficients (un seul point k : Γ)
    ffrag = trim(base)//'.frag.bind'
    call write_k_input(bindfile, ffrag, reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), 1, 'frag', changed)
    if (changed) call run_bind(bindexe, ffrag)
    call read_fmo_block(trim(ffrag)//'.out', r, fs)
    ! occupations des orbitales de fragments dans le système (moyenne sur la zone de Brillouin)
    call read_fragment_occupations(trim(bindfile)//'.out', fs)
    if (r%dim == 0) then
      call read_fmo_file(trim(ffrag)//'.FMO', r%norb, fs)
      call read_mo_levels(trim(ffrag)//'.out', r%norb, fs)
    else
      ! orbitales cristallines de fragments aux points k de la galerie (Γ seul sinon)
      if (nko == 0) then
        nko = 1
        klab(1) = 'G'
        kko(:, 1) = 0
      end if
      ffco = trim(base)//'.fco.bind'
      call write_k_input(bindfile, ffco, kko, nko, 'fco', changed)
      if (changed) call run_bind(bindexe, ffco)
      call read_fco_output(trim(ffco)//'.out', r%norb, fs, nko, klab, kko)
    end if
    ! nom des DOS projetées sur une orbitale de fragment : « F2.5 » (fragment 2, orbitale 5)
    do i = 1, r%npdos
      if (r%pdos(i)%label /= 'FMO' .or. .not. allocated(r%pdos(i)%orbs)) cycle
      if (size(r%pdos(i)%orbs) /= 1) cycle
      j = r%pdos(i)%orbs(1)
      if (j < 1 .or. j > fs%nfmo) cycle
      r%pdos(i)%label = 'F'//itoa(fs%fmo_frag(j))//'.'//itoa(fs%fmo_loc(j))
    end do
    write(*, '(a)') '  fragments : '//itoa(fs%nfrag)//' ('//itoa(fs%nfmo)//' orbitales de fragments)'
    if (fs%nk > 0) write(*, '(a)') '  orbitales cristallines de fragments (FCO) à '//itoa(fs%nk)//' points k'
  end if

  ! ------------------------------------------------------------- LOBSTER
  if (len_trim(lobfile) > 0) call read_lobster(lobfile, lob)
  if (len_trim(lobcoopfile) > 0) call read_lobster(lobcoopfile, lobc)
  if (len_trim(lobcobifile) > 0) call read_lobster(lobcobifile, lobb)

  ! ------------------------------------------------- méthode des tétraèdres
  if (smear == 'tetra' .and. r%dim > 0) then
    call tetra_setup(trim(bindfile)//'.out', r)
    if (.not. tetra_ok .and. index(tetra_info, 'Print levels') > 0) then
      ! entrée sans « Print levels » : un calcul bind de plus, mêmes points k, qui imprime les niveaux
      flev = trim(base)//'.lev.bind'
      call write_levels_input(bindfile, flev, lev_changed)
      if (lev_changed) call run_bind(bindexe, flev)
      call tetra_setup(trim(flev)//'.out', r)
    end if
    write(*, '(a)') '  DOS, COOP : '//trim(tetra_info)
  end if

  ! ------------------------------------------------- grille et élargissement
  ! Chaîne, couche : σ par défaut petit, pour que les pics de bord de bande (van Hove) restent au bord de la bande
  ! (la grille de k de poscar2bind.py est dense en 1D et 2D) ; pas de la grille en énergie ≤ σ/4.
  ! σ : largeur des gaussiennes (méthode gauss, comme bind / YAeHMOP d'origine : 0.15 eV par défaut) ou du léger
  ! lissage appliqué après l'intégration par tétraèdres (chaîne 0.02 eV, sinon 0.1 eV ; 0 = courbe brute)
  if (.not. sigma_set .and. tetra_ok) sigma = merge(0.02_dp, 0.1_dp, r%dim == 1)
  if (.not. de_set .and. sigma > 0) de = min(de, max(sigma/4, 0.005_dp))
  emin = minval(r%tdos%e(1:r%tdos%n)) - 4*sigma
  emax = maxval(r%tdos%e(1:r%tdos%n)) + 4*sigma
  ng = int((emax - emin)/de) + 1
  allocate(grid(ng))
  grid = [(emin + (i-1)*de, i = 1, ng)]

  ! ------------------------------------------------------------- écriture
  call write_html()
  write(*, '(a)') 'yargla-eht : page écrite -> '//trim(outhtml)

contains

  subroutine parse_args()
    integer :: n, i, k
    character(len=LL) :: a2
    n = command_argument_count()
    if (n == 0) then
      write(*, '(a)') 'usage : yargla-eht foo.bind [-sigma S] [-de D] [-k LAB k1 k2 k3]... [-nospecial]'
      write(*, '(a)') '                 [-noorb] [-nofat] [-fatorb] [-lobster COHPCAR.lobster] [-lobcoop COOPCAR.lobster]'
      write(*, '(a)') '                 [-lobcobi COBICAR.lobster]'
      write(*, '(a)') '                 [-bind EXE] [-template F] [-o page.html]'
      stop
    end if
    i = 0
    do while (i < n)
      i = i + 1
      call get_command_argument(i, arg)
      select case (trim(arg))
      case ('-sigma')
        i = i + 1; call get_command_argument(i, a2); read(a2, *) sigma
        sigma_set = .true.
      case ('-de')
        i = i + 1; call get_command_argument(i, a2); read(a2, *) de
        de_set = .true.
      case ('-k')
        nuser = nuser + 1
        if (nuser > size(ulab)) call fatal('trop de points -k')
        i = i + 1; call get_command_argument(i, ulab(nuser))
        do k = 1, 3
          i = i + 1; call get_command_argument(i, a2); read(a2, *) uk(k, nuser)
        end do
      case ('-nospecial'); use_special = .false.
      case ('-nomid'); use_mid = .false.
      case ('-noorb'); do_orb = .false.
      case ('-nofat'); do_fat = .false.
      case ('-fatorb'); fat_by_orb = .true.
      case ('-nofrag'); do_frag = .false.
      case ('-smear')
        i = i + 1; call get_command_argument(i, a2); smear = a2
        if (smear /= 'tetra' .and. smear /= 'gauss') call fatal('-smear : tetra ou gauss')
      case ('-lobster'); i = i + 1; call get_command_argument(i, lobfile)
      case ('-lobcoop'); i = i + 1; call get_command_argument(i, lobcoopfile)
      case ('-lobcobi'); i = i + 1; call get_command_argument(i, lobcobifile)
      case ('-bind'); i = i + 1; call get_command_argument(i, bindexe)
      case ('-template'); i = i + 1; call get_command_argument(i, templ)
      case ('-o'); i = i + 1; call get_command_argument(i, outhtml)
      case default
        if (arg(1:1) == '-') call fatal('option inconnue : '//trim(arg))
        bindfile = arg
      end select
    end do
    if (len_trim(bindfile) == 0) call fatal('donnez le fichier d''entrée bind')
  end subroutine parse_args

  !> Abscisse curviligne le long du chemin (Å⁻¹, 2π inclus). Les segments
  !> « sauts » (chemins discontinus) sont supprimés et deviennent des coupures.
  subroutine band_axis()
    integer :: n, s, nseg, nper, sp
    logical :: ok_seg
    character(len=16) :: lab
    rec = twopi*transpose(inv3(r%lat))      ! colonnes = b1, b2, b3
    nseg = b%nspecial - 1
    nper = b%nper
    ok_seg = (b%nk == nseg*nper + 1)
    if (.not. ok_seg) call warn('nombre de points k inattendu dans le .band : sauts ignorés')
    allocate(xk(b%nk), keep(b%nk))
    keep = .true.
    xk(1) = 0
    nbrk = 0
    allocate(brk(64))
    do n = 2, b%nk
      s = (n - 2)/max(nper, 1)              ! segment 0..nseg-1
      if (ok_seg .and. any(jumps(1:njumps) == s)) then
        xk(n) = xk(n-1)
        keep(n) = (n == (s + 1)*nper + 1)   ! seule l'extrémité du saut est gardée
        if (keep(n)) then
          nbrk = nbrk + 1
          brk(nbrk) = count(keep(1:n))      ! indice (1..) du premier point après la coupure
        end if
      else
        dk = matmul(rec, b%k(:, n) - b%k(:, n-1))
        xk(n) = xk(n-1) + sqrt(sum(dk**2))
      end if
    end do
    nkept = count(keep)
    kept = pack([(n, n = 1, b%nk)], keep)
    nticks = 0
    do sp = 1, b%nspecial
      n = min((sp - 1)*nper + 1, b%nk)
      lab = b%splabel(sp)
      if (upper(lab) == 'G' .or. upper(lab) == 'GAMMA') lab = 'Γ'
      if (nticks > 0) then
        if (abs(tickx(nticks) - xk(n)) < 1.0e-9_dp) then
          if (trim(tickl(nticks)) /= trim(lab)) tickl(nticks) = trim(tickl(nticks))//'|'//trim(lab)
          cycle
        end if
      end if
      nticks = nticks + 1
      tickx(nticks) = xk(n)
      tickl(nticks) = lab
    end do
  end subroutine band_axis

  !> Groupes (élément, l) pour les fat bands : « C-s », « C-p », « K-s »...
  !> Avec -fatorb : (élément, orbitale) : « C-s », « C-px », « C-py », « C-pz »...
  subroutine make_groups()
    integer :: j, g
    character(len=16) :: lab
    allocate(gid(r%norb))
    ngroups = 0
    do j = 1, r%norb
      if (fat_by_orb) then
        lab = trim(r%sym(r%orb_atom(j)))//'-'//trim(r%orb_name(j))
      else
        lab = trim(r%sym(r%orb_atom(j)))//'-'//r%orb_l(j)
      end if
      g = 0
      do i = 1, ngroups
        if (glabel(i) == lab) g = i
      end do
      if (g == 0) then
        if (ngroups == size(glabel)) call fatal('trop de groupes de fat bands (64 au plus) : retirez -fatorb')
        ngroups = ngroups + 1
        glabel(ngroups) = lab
        g = ngroups
      end if
      gid(j) = g
    end do
  end subroutine make_groups

  !> Élargissement gaussien normalisé d'une courbe en bâtons.
  function broaden(c, factor) result(y)
    type(stick_curve), intent(in) :: c
    real(dp), intent(in) :: factor
    real(dp) :: y(ng), a
    integer :: i, i0, i1
    y = 0
    a = factor/(sigma*sqrt(twopi))
    do i = 1, c%n
      ! on ne calcule que sur ±6 sigma autour du bâton
      i0 = max(1, int((c%e(i) - 6*sigma - emin)/de) + 1)
      i1 = min(ng, int((c%e(i) + 6*sigma - emin)/de) + 1)
      if (i1 < i0) cycle
      y(i0:i1) = y(i0:i1) + c%w(i)*a*exp(-0.5_dp*((grid(i0:i1) - c%e(i))/sigma)**2)
    end do
  end function broaden

  !> Courbe sur la grille : méthode des tétraèdres si elle est prête, sinon gaussiennes.
  function curve(c, factor) result(y)
    type(stick_curve), intent(in) :: c
    real(dp), intent(in) :: factor
    real(dp) :: y(ng)
    if (tetra_ok) then
      y = tetra_curve(c, factor, grid, de)
      if (sigma > 0) y = smooth(y)
    else
      y = broaden(c, factor)
    end if
  end function curve

  !> Convolution par une gaussienne normalisée de largeur sigma (lissage d'une courbe par tétraèdres ;
  !> l'aire est conservée, les pics se déplacent de moins de sigma).
  function smooth(y0) result(y)
    real(dp), intent(in) :: y0(:)
    real(dp) :: y(size(y0)), w(-int(5*sigma/de) - 1:int(5*sigma/de) + 1)
    integer :: i, j, h
    h = ubound(w, 1)
    do j = -h, h
      w(j) = exp(-0.5_dp*(j*de/sigma)**2)
    end do
    w = w/sum(w)
    y = 0
    do i = 1, size(y0)
      do j = max(-h, 1 - i), min(h, size(y0) - i)
        y(i) = y(i) + w(j)*y0(i + j)
      end do
    end do
  end function smooth

  !> Intégrale des bâtons jusqu'à E_F (contrôle des normalisations).
  real(dp) function integral_to_ef(c, factor)
    type(stick_curve), intent(in) :: c
    real(dp), intent(in) :: factor
    integral_to_ef = factor*sum(c%w(1:c%n), mask=c%e(1:c%n) <= r%fermi + 1.0e-6_dp)
  end function integral_to_ef

  subroutine write_data_json(u)
    integer, intent(in) :: u
    integer :: i, j, ib
    write(u, '(a)', advance='no') 'const DATA = {'
    call jkey(u, 'title', .true.); call jstr(u, r%title)
    call jkey(u, 'source'); call jstr(u, bindfile)
    call jkey(u, 'fermi'); call jnum(u, r%fermi)
    call jkey(u, 'has_fermi'); write(u, '(a)', advance='no') merge('true ', 'false', r%has_fermi)
    call jkey(u, 'electrons'); call jnum(u, r%electrons)
    call jkey(u, 'dim'); write(u, '(a)', advance='no') itoa(r%dim)
    call jkey(u, 'sigma'); call jnum(u, sigma)
    call jkey(u, 'smear'); call jstr(u, trim(merge('tetra', 'gauss', tetra_ok)))
    call jkey(u, 'smear_info'); call jstr(u, tetra_info)
    call jkey(u, 'lattice'); call jmat(u, r%lat, 6)
    write(u, '(a)') ''
    call jkey(u, 'atoms'); write(u, '(a)', advance='no') '['
    do ia = 1, r%nat
      if (ia > 1) write(u, '(a)', advance='no') ','
      write(u, '(a)', advance='no') '{"s":"'//trim(r%sym(ia))//'","r":'
      call jarr(u, r%pos(:, ia), 6)
      write(u, '(a)', advance='no') '}'
    end do
    write(u, '(a)') ']'
    call jkey(u, 'orbitals'); write(u, '(a)', advance='no') '['
    do j = 1, r%norb
      if (j > 1) write(u, '(a)', advance='no') ','
      write(u, '(a)', advance='no') '{"atom":'//itoa(r%orb_atom(j))//',"name":"'//trim(r%orb_name(j))// &
        '","l":"'//r%orb_l(j)//'","group":'//itoa(gid(j) - 1)//'}'
    end do
    write(u, '(a)') ']'
    call jkey(u, 'groups'); write(u, '(a)', advance='no') '['
    do i = 1, ngroups
      if (i > 1) write(u, '(a)', advance='no') ','
      call jstr(u, glabel(i))
    end do
    write(u, '(a)') ']'

    ! --- DOS : bâtons x 2 (spin) ; contrôle : intégrale jusqu'à E_F = électrons
    call jkey(u, 'dos'); write(u, '(a)', advance='no') '{'
    call jkey(u, 'E', .true.); call jarr(u, grid, 5)
    write(u, '(a)') ''
    call jkey(u, 'total'); call jarr(u, curve(r%tdos, 2.0_dp))
    call jkey(u, 'total_int_EF'); call jnum(u, integral_to_ef(r%tdos, 2.0_dp))
    write(u, '(a)') ''
    call jkey(u, 'proj'); write(u, '(a)', advance='no') '['
    do i = 1, r%npdos
      if (i > 1) write(u, '(a)') ','
      write(u, '(a)', advance='no') '{"label":"'//trim(r%pdos(i)%label)//'","y":'
      call jarr(u, curve(r%pdos(i), 2.0_dp))
      write(u, '(a)', advance='no') ',"int_EF":'//rtoa(integral_to_ef(r%pdos(i), 2.0_dp), 5)//'}'
    end do
    write(u, '(a)') ']}'

    ! --- COOP / HP (valeurs par liaison, convention de bind)
    call jkey(u, 'coop'); write(u, '(a)', advance='no') '['
    do i = 1, r%ncoop
      if (i > 1) write(u, '(a)') ','
      write(u, '(a)', advance='no') '{"label":"'//trim(r%coop(i)%label)//'","kind":"'//trim(r%coop(i)%kind)// &
        '","d":'//rtoa(r%coop(i)%dist, 5)//',"nbonds":'//itoa(r%coop(i)%nbonds)// &
        ',"avg":'//rtoa(r%coop(i)%avg, 6)//',"int_EF":'//rtoa(integral_to_ef(r%coop(i), 1.0_dp), 6)//',"y":'
      call jarr(u, curve(r%coop(i), 1.0_dp))
      write(u, '(a)', advance='no') '}'
    end do
    write(u, '(a)') ']'

    ! --- bandes
    call jkey(u, 'bands')
    if (has_band) then
      write(u, '(a)', advance='no') '{"x":'
      call jarr(u, xk(kept), 5)
      write(u, '(a)') ''
      write(u, '(a)', advance='no') ',"k":'
      call jmat(u, b%k(:, kept), 5)
      write(u, '(a)') ''
      write(u, '(a)', advance='no') ',"E":'
      call jmat(u, b%e(:, kept), 5)
      write(u, '(a)') ''
      write(u, '(a)', advance='no') ',"breaks":'
      call jarr_int(u, brk(1:nbrk))
      write(u, '(a)', advance='no') ',"ticks":['
      do i = 1, nticks
        if (i > 1) write(u, '(a)', advance='no') ','
        write(u, '(a)', advance='no') '{"x":'//rtoa(tickx(i), 6)//',"label":"'//trim(tickl(i))//'"}'
      end do
      write(u, '(a)', advance='no') ']'
      call jkey(u, 'fat')
      if (fat_ok) then
        ! fat[k][band][group]
        write(u, '(a)', advance='no') '['
        do i = 1, nkept
          if (i > 1) write(u, '(a)') ','
          write(u, '(a)', advance='no') '['
          do ib = 1, r%norb
            if (ib > 1) write(u, '(a)', advance='no') ','
            call jarr(u, fat(:, ib, i), 3)
          end do
          write(u, '(a)', advance='no') ']'
        end do
        write(u, '(a)', advance='no') ']'
      else
        write(u, '(a)', advance='no') 'null'
      end if
      write(u, '(a)') '}'
    else
      write(u, '(a)') 'null'
    end if

    ! --- orbitales cristallines à k : re[mo][ao], im[mo][ao], q[mo][ao]
    call jkey(u, 'korb'); write(u, '(a)', advance='no') '['
    if (orb_ok) then
      do i = 1, nko
        if (i > 1) write(u, '(a)') ','
        write(u, '(a)', advance='no') '{"label":"'//trim(kw(i)%label)//'","k":'
        call jarr(u, kw(i)%k, 6)
        write(u, '(a)', advance='no') ',"E":'
        call jarr(u, kw(i)%e, 5)
        write(u, '(a)', advance='no') ',"re":'
        call jmat(u, transpose(kw(i)%cre), 4)
        write(u, '(a)', advance='no') ',"im":'
        call jmat(u, transpose(kw(i)%cim), 4)
        write(u, '(a)', advance='no') ',"q":'
        call jmat(u, transpose(kw(i)%q), 4)
        write(u, '(a)', advance='no') '}'
      end do
    end if
    write(u, '(a)') ']'

    ! --- fragments
    call jkey(u, 'frag')
    if (fs%nfrag > 0 .and. do_frag) then
      call write_frag(u)
    else
      write(u, '(a)', advance='no') 'null'
    end if
    write(u, '(a)') ''

    ! --- LOBSTER
    call jkey(u, 'lobster'); call write_lob(u, lob, len_trim(lobfile) > 0, 'COHP')
    call jkey(u, 'lobster_coop'); call write_lob(u, lobc, len_trim(lobcoopfile) > 0, 'COOP')
    call jkey(u, 'lobster_cobi'); call write_lob(u, lobb, len_trim(lobcobifile) > 0, 'COBI')
    write(u, '(a)') '};'
  end subroutine write_data_json

  !> Données de l'analyse par fragments (indices à partir de 0 dans la page).
  subroutine write_frag(u)
    integer, intent(in) :: u
    integer :: f, g, i, ik
    write(u, '(a)', advance='no') '{"keyword":"'//trim(fs%keyword)//'","fragments":['
    do f = 1, fs%nfrag
      if (f > 1) write(u, '(a)', advance='no') ','
      write(u, '(a)', advance='no') '{"formula":'
      call jstr(u, fs%formula(f))
      write(u, '(a)', advance='no') ',"finite":'//trim(merge('true ', 'false', fs%finite(f)))// &
        ',"electrons":'//rtoa(fs%elec(f), 4)//',"charge":'//rtoa(fs%charge(f), 4)// &
        ',"norb":'//itoa(fs%norb(f))//',"first":'//itoa(fs%first(f) - 1)//',"atoms":['
      g = 0
      do i = 1, r%nat
        if (fs%atom_frag(i) /= f) cycle
        if (g > 0) write(u, '(a)', advance='no') ','
        write(u, '(a)', advance='no') itoa(i - 1)
        g = g + 1
      end do
      write(u, '(a)', advance='no') ']}'
    end do
    write(u, '(a)') ']'
    write(u, '(a)', advance='no') ',"has_occ":'//trim(merge('true ', 'false', fs%has_occ))//',"fmo":['
    do g = 1, fs%nfmo
      if (g > 1) write(u, '(a)', advance='no') ','
      write(u, '(a)', advance='no') '{"f":'//itoa(fs%fmo_frag(g) - 1)//',"n":'//itoa(fs%fmo_loc(g))// &
        ',"e":'//rtoa(fs%e_iso(g), 5)//',"occ0":'//rtoa(fs%occ_iso(g), 4)//',"occ":'//rtoa(fs%occ(g), 4)//',"comp":'
      call jstr(u, fs%comp(g))
      if (fs%has_coef) then          ! coefficients sur les orbitales atomiques du fragment (étiquettes de symétrie)
        write(u, '(a)', advance='no') ',"c":'
        call jarr(u, fs%cfo(g, 1:fs%norb(fs%fmo_frag(g))), 4)
      end if
      write(u, '(a)', advance='no') '}'
    end do
    write(u, '(a)') ']'
    ! DOS projetées sur une orbitale de fragment : indice de la projection -> orbitale de fragment
    write(u, '(a)', advance='no') ',"pdos":['
    g = 0
    do i = 1, r%npdos
      if (r%pdos(i)%label(1:1) /= 'F' .or. index(r%pdos(i)%label, '.') == 0) cycle
      if (g > 0) write(u, '(a)', advance='no') ','
      write(u, '(a)', advance='no') '['//itoa(i - 1)//','//itoa(r%pdos(i)%orbs(1) - 1)//']'
      g = g + 1
    end do
    write(u, '(a)', advance='no') ']'
    write(u, '(a)', advance='no') ',"mol":'
    if (fs%has_mol) then
      write(u, '(a)', advance='no') '{"E":'
      call jarr(u, fs%mo_e, 5)
      write(u, '(a)', advance='no') ',"occ":'
      call jarr(u, fs%mo_occ, 4)
      write(u, '(a)', advance='no') ',"q":'
      call jmat(u, transpose(fs%q), 4)
      write(u, '(a)', advance='no') '}'
    else
      write(u, '(a)', advance='no') 'null'
    end if
    write(u, '(a)') ''
    write(u, '(a)', advance='no') ',"fco":['
    do ik = 1, fs%nk
      if (ik > 1) write(u, '(a)') ','
      write(u, '(a)', advance='no') '{"label":"'//trim(fs%fk(ik)%label)//'","k":'
      call jarr(u, fs%fk(ik)%k, 6)
      write(u, '(a)', advance='no') ',"fe":'
      call jarr(u, fs%fk(ik)%fe, 5)
      write(u, '(a)', advance='no') ',"E":'
      call jarr(u, fs%fk(ik)%e, 5)
      write(u, '(a)', advance='no') ',"q":'
      call jmat(u, transpose(fs%fk(ik)%q), 4)
      if (fs%fk(ik)%has_coef) then   ! coefficients des FCO (une ligne par orbitale de fragment)
        write(u, '(a)', advance='no') ',"cr":'
        call jmat(u, transpose(fs%fk(ik)%cr), 4)
        write(u, '(a)', advance='no') ',"ci":'
        call jmat(u, transpose(fs%fk(ik)%ci), 4)
      end if
      write(u, '(a)', advance='no') '}'
    end do
    write(u, '(a)', advance='no') ']}'
  end subroutine write_frag

  subroutine write_lob(u, d, present_, kind)
    integer, intent(in) :: u
    type(lobster_data), intent(in) :: d
    logical, intent(in) :: present_
    character(len=*), intent(in) :: kind
    integer :: i
    if (.not. present_) then
      write(u, '(a)', advance='no') 'null'
      return
    end if
    write(u, '(a)', advance='no') '{"file":'
    call jstr(u, d%file)
    write(u, '(a)', advance='no') ',"kind":"'//kind//'","efermi":'//rtoa(d%efermi, 6)//',"E":'
    call jarr(u, d%e, 5)
    write(u, '(a)', advance='no') ',"curves":['
    do i = 1, d%nc
      if (i > 1) write(u, '(a)') ','
      write(u, '(a)', advance='no') '{"label":'
      call jstr(u, d%label(i))
      write(u, '(a)', advance='no') ',"y":'
      call jarr(u, d%y(:, i))
      write(u, '(a)', advance='no') ',"int":'
      call jarr(u, d%yint(:, i))
      write(u, '(a)', advance='no') '}'
    end do
    write(u, '(a)', advance='no') ']}'
  end subroutine write_lob

  !> Recopie le modèle HTML en insérant les données à la place du marqueur.
  subroutine write_html()
    character(len=LL), allocatable :: T(:)
    integer :: nt, i, u
    logical :: done
    call read_all_lines(templ, T, nt)
    open(newunit=u, file=trim(outhtml), status='replace', action='write')
    done = .false.
    do i = 1, nt
      if (index(T(i), '/*__EHTVIEW_DATA__*/') > 0) then
        call write_data_json(u)
        done = .true.
      else
        write(u, '(a)') trim(T(i))
      end if
    end do
    close(u)
    if (.not. done) call fatal('marqueur /*__EHTVIEW_DATA__*/ absent du modèle '//trim(templ))
  end subroutine write_html

end program yargla_eht
