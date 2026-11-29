!> DOS, DOS projetées et COOP par la méthode des tétraèdres (interpolation linéaire
!> des bandes et des poids dans la zone de Brillouin, intégration exacte).
!>
!> L'élargissement gaussien des « bâtons » de bind déplace les pics de bord de bande
!> vers l'intérieur et fait déborder les courbes hors des bandes. Ici, chaque bande
!> E_n(k) et chaque poids (orbitale, liaison) sont interpolés linéairement dans des
!> simplexes : segments (1D), triangles (2D) ou tétraèdres (3D, 6 par maille de la
!> grille) ; la contribution de chaque simplexe à chaque intervalle de la grille en
!> énergie est intégrée exactement (poids d'intégration de Blöchl, sans correction).
!> La DOS est nulle hors des bandes et les pics de van Hove restent à leur énergie.
!>
!> Données nécessaires (sortie de bind avec « Print levels ») :
!>  * énergies de chaque bande à chaque point k irréductible (bloc « Energies (in eV)
!>    and Occupation Numbers » après « ;***& Kpoint: i (k1 k2 k3) Weight: w ») ;
!>  * grille de Monkhorst-Pack (centrée en Γ ou décalée), réduite par k -> -k seulement :
!>    reconstruite à partir des points irréductibles.
!> Les DOS projetées et COOP de bind sont des bâtons triés par énergie, où les états de
!> même énergie sont fusionnés. Chaque état reçoit la part de son bâton (rapport poids de
!> la courbe / poids DOS du bâton). Entre points k équivalents par symétrie le résultat
!> est le même qu'avec les vrais poids (tétraèdres images les uns des autres) ; seules
!> les dégénérescences entre bandes au même point k mélangent un peu leurs poids.
module m_tetra
  use m_util
  use m_bindout, only: bind_run, stick_curve
  implicit none
  private

  logical, public, save :: tetra_ok = .false.
  character(len=256), public, save :: tetra_info = ''
  public :: tetra_setup, tetra_curve, write_levels_input

  integer, save :: dimk = 0, nb = 0, nirr = 0, nsimp = 0, ncorn = 0
  integer, save :: nmesh(3) = 1
  real(dp), allocatable, save :: eirr(:,:)        ! (nb, nirr) énergies
  integer, allocatable, save :: stick_of(:,:)     ! (nb, nirr) bâton DOS de chaque état
  integer, allocatable, save :: simp(:,:)         ! (ncorn, nsimp) point irréductible de chaque sommet
  real(dp), allocatable, save :: tdw(:)           ! poids DOS de chaque bâton

contains

  !> Lit les niveaux par point k, reconstruit la grille et les simplexes, rattache les
  !> états aux bâtons de bind. tetra_ok = .false. (et tetra_info) si c'est impossible.
  subroutine tetra_setup(fname, r)
    character(len=*), intent(in) :: fname
    type(bind_run), intent(in) :: r
    character(len=LL), allocatable :: L(:)
    character(len=64) :: tok(16)
    real(dp), allocatable :: kk(:,:), wk(:), sw(:), es(:)
    integer, allocatable :: map(:,:,:), ord(:)
    integer :: nl, i, j, n, nt, p, q, ax, m(3), mm(3), t, c, s, ip, nstate, i1, i2, i3
    real(dp) :: x, off(3), v, acc, wmin, tol
    logical :: ok
    tetra_ok = .false.
    if (allocated(eirr)) deallocate(eirr)
    if (allocated(stick_of)) deallocate(stick_of)
    if (allocated(simp)) deallocate(simp)
    if (allocated(tdw)) deallocate(tdw)
    dimk = r%dim
    nb = r%norb
    if (dimk < 1 .or. nb < 1) then
      tetra_info = 'pas de maille : élargissement gaussien'
      return
    end if
    call read_all_lines(fname, L, nl)
    ! ---- points k et énergies
    nirr = 0
    do i = 1, nl
      if (startswith(L(i), ';***& Kpoint:')) nirr = nirr + 1
    end do
    if (nirr == 0) then
      tetra_info = 'pas de niveaux par point k dans la sortie (« Print levels ») : élargissement gaussien'
      return
    end if
    allocate(kk(3, nirr), wk(nirr), eirr(nb, nirr))
    eirr = huge(1.0_dp)
    j = 0
    i = 0
    do while (i < nl)
      i = i + 1
      if (.not. startswith(L(i), ';***& Kpoint:')) cycle
      j = j + 1
      p = index(L(i), '(')
      q = index(L(i), ')')
      call split(L(i)(p+1:q-1), tok, nt)
      do ax = 1, 3
        call to_real(tok(ax), kk(ax, j), ok)
      end do
      call split(L(i)(index(L(i), 'Weight:') + 7:), tok, nt)
      call to_real(tok(1), wk(j), ok)
      ! bloc des énergies de ce point k
      ok = .false.
      do while (i < nl)
        i = i + 1
        if (index(L(i), 'Energies (in eV)') > 0) then
          ok = .true.
          exit
        end if
        if (startswith(L(i), ';***& Kpoint:')) exit
      end do
      if (.not. ok .or. i + nb > nl) then
        tetra_info = 'pas de niveaux par point k dans la sortie (« Print levels ») : élargissement gaussien'
        return
      end if
      do n = 1, nb
        i = i + 1
        ip = index(L(i), '>')
        if (ip == 0) then
          tetra_info = 'bloc de niveaux incomplet : élargissement gaussien'
          return
        end if
        call split(L(i)(ip+1:), tok, nt)
        call to_real(tok(1), eirr(n, j), ok)
      end do
    end do
    ! ---- grille : n_i et décalage le long de chaque direction périodique
    nmesh = 1
    off = 0
    do ax = 1, dimk
      allocate(es(2*nirr))
      do j = 1, nirr
        es(j) = modulo(kk(ax, j), 1.0_dp)
        es(nirr + j) = modulo(-kk(ax, j), 1.0_dp)
      end do
      call sort_real(es)
      v = 1.0_dp                                    ! plus petit écart non nul (avec le retour à 1)
      do j = 2, size(es)
        if (es(j) - es(j-1) > 4.0e-5_dp) v = min(v, es(j) - es(j-1))
      end do
      if (1.0_dp + es(1) - es(size(es)) > 4.0e-5_dp) v = min(v, 1.0_dp + es(1) - es(size(es)))
      deallocate(es)
      nmesh(ax) = max(1, nint(1.0_dp/v))
      x = kk(ax, 1)*nmesh(ax)
      if (abs(x - nint(x)) < 0.05_dp) then
        off(ax) = 0
      else if (abs(abs(x - floor(x)) - 0.5_dp) < 0.05_dp) then
        off(ax) = 0.5_dp
      else
        tetra_info = 'grille de points k non reconnue : élargissement gaussien'
        return
      end if
    end do
    ! ---- chaque point de la grille complète -> point irréductible (k ou -k)
    allocate(map(0:nmesh(1)-1, 0:nmesh(2)-1, 0:nmesh(3)-1))
    map = 0
    tol = 0.25_dp                                  ! k imprimés à 4 décimales : écart < 1e-4 * n
    do j = 1, nirr
      do s = 1, -1, -2
        ok = .true.
        m = 0
        do ax = 1, dimk
          x = s*kk(ax, j)*nmesh(ax) - off(ax)
          if (abs(x - nint(x)) > tol) ok = .false.
          m(ax) = modulo(nint(x), nmesh(ax))
        end do
        if (ok .and. map(m(1), m(2), m(3)) == 0) map(m(1), m(2), m(3)) = j
      end do
    end do
    if (any(map == 0)) then
      tetra_info = 'les points k ne forment pas une grille complète (réduite par k -> -k) : élargissement gaussien'
      return
    end if
    ! ---- simplexes
    ncorn = dimk + 1
    nsimp = product(nmesh)*merge(1, merge(2, 6, dimk == 2), dimk == 1)
    allocate(simp(ncorn, nsimp))
    t = 0
    do i3 = 0, nmesh(3) - 1
      do i2 = 0, nmesh(2) - 1
        do i1 = 0, nmesh(1) - 1
          m = [i1, i2, i3]
          select case (dimk)
          case (1)
            t = t + 1
            simp(:, t) = [corner(0), corner(1)]
          case (2)
            t = t + 1
            simp(:, t) = [corner(0), corner(1), corner(3)]
            t = t + 1
            simp(:, t) = [corner(0), corner(3), corner(2)]
          case default                              ! 6 tétraèdres autour de la diagonale 0-7
            t = t + 1; simp(:, t) = [corner(0), corner(1), corner(3), corner(7)]
            t = t + 1; simp(:, t) = [corner(0), corner(1), corner(5), corner(7)]
            t = t + 1; simp(:, t) = [corner(0), corner(2), corner(3), corner(7)]
            t = t + 1; simp(:, t) = [corner(0), corner(2), corner(6), corner(7)]
            t = t + 1; simp(:, t) = [corner(0), corner(4), corner(5), corner(7)]
            t = t + 1; simp(:, t) = [corner(0), corner(4), corner(6), corner(7)]
          end select
        end do
      end do
    end do
    ! ---- états -> bâtons de la DOS totale (états triés par énergie, bâtons remplis par leur poids)
    nstate = nb*nirr
    allocate(sw(nstate), es(nstate), ord(nstate), stick_of(nb, nirr))
    do j = 1, nirr
      do n = 1, nb
        es((j-1)*nb + n) = eirr(n, j)
        sw((j-1)*nb + n) = wk(j)/sum(wk)
      end do
    end do
    call sort_index(es, ord)
    wmin = minval(sw)
    s = 1
    acc = 0
    do c = 1, nstate
      if (s > r%tdos%n) then
        tetra_info = 'plus d''états que de bâtons de DOS : élargissement gaussien'
        return
      end if
      j = (ord(c) - 1)/nb + 1
      n = ord(c) - (j - 1)*nb
      if (abs(eirr(n, j) - r%tdos%e(s)) > 5.0e-3_dp + 1.0e-4_dp*abs(r%tdos%e(s))) then
        tetra_info = 'états et bâtons de DOS ne correspondent pas : élargissement gaussien'
        return
      end if
      stick_of(n, j) = s
      acc = acc + sw(ord(c))
      if (acc >= r%tdos%w(s) - 0.5_dp*wmin) then
        s = s + 1
        acc = 0
      end if
    end do
    if (s - 1 /= r%tdos%n) then
      tetra_info = 'bâtons de DOS non tous attribués : élargissement gaussien'
      return
    end if
    allocate(tdw(r%tdos%n))
    tdw = r%tdos%w(1:r%tdos%n)
    tetra_ok = .true.
    tetra_info = 'méthode des tétraèdres : grille '//itoa(nmesh(1))
    do ax = 2, dimk
      tetra_info = trim(tetra_info)//' x '//itoa(nmesh(ax))
    end do
    select case (dimk)
    case (1); tetra_info = trim(tetra_info)//', '//itoa(nsimp)//' segments'
    case (2); tetra_info = trim(tetra_info)//', '//itoa(nsimp)//' triangles'
    case default; tetra_info = trim(tetra_info)//', '//itoa(nsimp)//' tétraèdres'
    end select

  contains

    !> Point irréductible au sommet b (bits : a, b, c) de la maille m de la grille.
    integer function corner(b)
      integer, intent(in) :: b
      integer :: k
      do k = 1, 3
        mm(k) = modulo(m(k) + ibits(b, k - 1, 1), nmesh(k))
      end do
      corner = map(mm(1), mm(2), mm(3))
    end function corner

  end subroutine tetra_setup


  !> Courbe c (DOS, DOS projetée ou COOP de bind) par la méthode des tétraèdres, moyennée
  !> sur les intervalles [grid(i) - de/2, grid(i) + de/2] ; factor : 2 pour une DOS (spin).
  function tetra_curve(c, factor, grid, de) result(y)
    type(stick_curve), intent(in) :: c
    real(dp), intent(in) :: factor, grid(:), de
    real(dp) :: y(size(grid))
    real(dp) :: ratio(c%n), ec(4), vc(4), es(4), vs(4), w0(4), w1(4), e0, ebot, etop, a
    integer :: t, n, k, ib, i0, i1, ng, ordc(4)
    y = 0
    ng = size(grid)
    if (.not. tetra_ok .or. c%n /= size(tdw)) return
    where (tdw > 0)
      ratio = c%w(1:c%n)/tdw
    elsewhere
      ratio = 0
    end where
    e0 = grid(1) - de/2                       ! bord inférieur du 1er intervalle
    a = factor/(nsimp*de)
    do t = 1, nsimp
      do n = 1, nb
        do k = 1, ncorn
          ec(k) = eirr(n, simp(k, t))
          vc(k) = ratio(stick_of(n, simp(k, t)))
        end do
        call sort_small(ec(1:ncorn), ordc(1:ncorn))
        es(1:ncorn) = ec(ordc(1:ncorn))
        vs(1:ncorn) = vc(ordc(1:ncorn))
        ebot = es(1)
        etop = es(ncorn)
        if (etop - ebot < 1.0e-9_dp) then      ! simplexe plat : tout dans un intervalle
          ib = int((ebot - e0)/de) + 1
          if (ib >= 1 .and. ib <= ng) y(ib) = y(ib) + a*sum(vs(1:ncorn))/ncorn
          cycle
        end if
        i0 = max(1, int((ebot - e0)/de) + 1)
        i1 = min(ng, int((etop - e0)/de) + 1)
        if (i1 < i0) cycle
        call iweights(es, e0 + (i0 - 1)*de, w0)
        do ib = i0, i1
          call iweights(es, e0 + ib*de, w1)
          y(ib) = y(ib) + a*sum(vs(1:ncorn)*(w1(1:ncorn) - w0(1:ncorn)))
          w0 = w1
        end do
      end do
    end do
  end function tetra_curve


  !> Poids d'intégration I_c(E) des sommets (énergies triées e(1) <= ... <= e(ncorn)) :
  !> intégrale, sur la partie du simplexe où l'énergie interpolée est < E, de la fonction
  !> de base linéaire du sommet c, rapportée au simplexe (somme = 1 au-dessus du simplexe).
  subroutine iweights(e, en, w)
    real(dp), intent(in) :: e(4), en
    real(dp), intent(out) :: w(4)
    real(dp) :: x, aa, bb, cc, dd, P(4,4)
    w = 0
    select case (ncorn)
    case (2)
      if (en <= e(1)) return
      if (en >= e(2)) then
        w(1:2) = 0.5_dp
        return
      end if
      x = (en - e(1))/(e(2) - e(1))
      w(1) = x - x*x/2
      w(2) = x*x/2
    case (3)
      if (en <= e(1)) return
      if (en >= e(3)) then
        w(1:3) = 1.0_dp/3
      else if (en < e(2)) then
        aa = (en - e(1))/(e(2) - e(1))
        bb = (en - e(1))/(e(3) - e(1))
        w(1) = aa*bb*(3 - aa - bb)/3
        w(2) = aa*bb*aa/3
        w(3) = aa*bb*bb/3
      else
        cc = (e(3) - en)/(e(3) - e(1))
        dd = (e(3) - en)/(e(3) - e(2))
        w(1) = 1.0_dp/3 - cc*dd*cc/3
        w(2) = 1.0_dp/3 - cc*dd*dd/3
        w(3) = 1.0_dp/3 - cc*dd*(3 - cc - dd)/3
      end if
    case (4)
      if (en <= e(1)) return
      if (en >= e(4)) then
        w = 0.25_dp
      else if (en < e(2)) then
        ! petit tétraèdre au sommet 1 : sommets v1, P12, P13, P14
        P(:, 1) = bary(1, 1, 0.0_dp)
        P(:, 2) = edge(1, 2)
        P(:, 3) = edge(1, 3)
        P(:, 4) = edge(1, 4)
        call add_tet(P, w, 1.0_dp)
      else if (en < e(3)) then
        ! prisme v1, v2, P13, P14, P23, P24 = 3 tétraèdres
        block
          real(dp) :: v1(4), v2(4), p13(4), p14(4), p23(4), p24(4)
          v1 = bary(1, 1, 0.0_dp); v2 = bary(2, 2, 0.0_dp)
          p13 = edge(1, 3); p14 = edge(1, 4); p23 = edge(2, 3); p24 = edge(2, 4)
          P(:, 1) = v1; P(:, 2) = p13; P(:, 3) = p14; P(:, 4) = v2
          call add_tet(P, w, 1.0_dp)
          P(:, 1) = p13; P(:, 2) = p14; P(:, 3) = v2; P(:, 4) = p24
          call add_tet(P, w, 1.0_dp)
          P(:, 1) = p13; P(:, 2) = v2; P(:, 3) = p23; P(:, 4) = p24
          call add_tet(P, w, 1.0_dp)
        end block
      else
        ! tout sauf le petit tétraèdre au sommet 4 (énergies > E)
        w = 0.25_dp
        P(:, 1) = bary(4, 4, 0.0_dp)
        P(:, 2) = edge(4, 1)
        P(:, 3) = edge(4, 2)
        P(:, 4) = edge(4, 3)
        call add_tet(P, w, -1.0_dp)
      end if
    end select

  contains

    !> Coordonnées barycentriques du sommet i (j, x ignorés : forme commune).
    function bary(i, j, xx) result(b)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: xx
      real(dp) :: b(4)
      b = 0
      b(i) = 1
      if (j /= i) b(j) = xx
    end function bary

    !> Point de l'arête i-j où l'énergie interpolée vaut en.
    function edge(i, j) result(b)
      integer, intent(in) :: i, j
      real(dp) :: b(4), f
      f = (en - e(i))/(e(j) - e(i))
      b = 0
      b(i) = 1 - f
      b(j) = f
    end function edge

    !> w += sg * volume relatif du tétraèdre P (colonnes barycentriques) * moyenne des λ_c.
    subroutine add_tet(PP, ww, sg)
      real(dp), intent(in) :: PP(4,4), sg
      real(dp), intent(inout) :: ww(4)
      real(dp) :: u(3), v(3), z(3), vol
      u = PP(2:4, 2) - PP(2:4, 1)
      v = PP(2:4, 3) - PP(2:4, 1)
      z = PP(2:4, 4) - PP(2:4, 1)
      vol = abs(u(1)*(v(2)*z(3) - v(3)*z(2)) - u(2)*(v(1)*z(3) - v(3)*z(1)) + u(3)*(v(1)*z(2) - v(2)*z(1)))
      ww = ww + sg*vol*sum(PP, dim=2)/4
    end subroutine add_tet

  end subroutine iweights


  !> Tri croissant (par insertion) de quelques valeurs : ord = permutation.
  subroutine sort_small(x, ord)
    real(dp), intent(in) :: x(:)
    integer, intent(out) :: ord(:)
    integer :: i, j, t
    ord = [(i, i = 1, size(x))]
    do i = 2, size(x)
      t = ord(i)
      j = i - 1
      do while (j >= 1)
        if (x(ord(j)) <= x(t)) exit
        ord(j + 1) = ord(j)
        j = j - 1
      end do
      ord(j + 1) = t
    end do
  end subroutine sort_small

  !> Tri croissant en place (tas).
  subroutine sort_real(x)
    real(dp), intent(inout) :: x(:)
    integer, allocatable :: o(:)
    allocate(o(size(x)))
    call sort_index(x, o)
    x = x(o)
  end subroutine sort_real

  !> Permutation qui trie x par ordre croissant (tri par tas, stable à égalité près).
  subroutine sort_index(x, o)
    real(dp), intent(in) :: x(:)
    integer, intent(out) :: o(:)
    integer :: n, i, t, root, child, last
    n = size(x)
    o = [(i, i = 1, n)]
    do i = n/2, 1, -1
      call sift(i, n)
    end do
    do last = n, 2, -1
      t = o(1); o(1) = o(last); o(last) = t
      call sift(1, last - 1)
    end do
  contains
    subroutine sift(start, nn)
      integer, intent(in) :: start, nn
      root = start
      do while (2*root <= nn)
        child = 2*root
        if (child < nn) then
          if (less(o(child), o(child + 1))) child = child + 1
        end if
        if (less(o(root), o(child))) then
          t = o(root); o(root) = o(child); o(child) = t
          root = child
        else
          exit
        end if
      end do
    end subroutine sift
    logical function less(a, b)
      integer, intent(in) :: a, b
      less = x(a) < x(b) .or. (x(a) == x(b) .and. a < b)
    end function less
  end subroutine sort_index

  !> Copie de l'entrée bind src avec « levels » dans la section Print (énergies à chaque point k),
  !> pour une entrée qui ne les imprime pas. changed : le fichier dst a changé (ou sa sortie manque).
  subroutine write_levels_input(src, dst, changed)
    character(len=*), intent(in) :: src, dst
    logical, intent(out) :: changed
    character(len=LL), allocatable :: L(:), old(:)
    integer :: nl, no, i, u
    logical :: done
    call read_all_lines(src, L, nl)
    changed = .true.
    if (file_exists(dst) .and. file_exists(trim(dst)//'.out')) then
      call read_all_lines(dst, old, no)
      changed = .false.
    end if
    done = .false.
    open(newunit=u, file='.ehtview_tmp_levels', status='replace', action='write')
    write(u, '(a)') '; ---- copie de '//trim(src)//' avec « Print levels » (ehtview, méthode des tétraèdres) ----'
    do i = 1, nl
      write(u, '(a)') trim(L(i))
      if (.not. done .and. lower(trim(adjustl(L(i)))) == 'print') then
        write(u, '(a)') 'levels'
        done = .true.
      end if
    end do
    if (.not. done) then
      write(u, '(a)') 'Print'
      write(u, '(a)') 'levels'
      write(u, '(a)') 'End_Print'
    end if
    close(u)
    call read_all_lines('.ehtview_tmp_levels', L, nl)
    if (.not. changed) then
      changed = (nl /= no)
      if (.not. changed) changed = any(L(1:nl) /= old(1:no))
    end if
    if (changed) then
      open(newunit=u, file=dst, status='replace', action='write')
      do i = 1, nl
        write(u, '(a)') trim(L(i))
      end do
      close(u)
    end if
    open(newunit=u, file='.ehtview_tmp_levels', status='old')
    close(u, status='delete')
  end subroutine write_levels_input

  pure function lower(s) result(t)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: t
    integer :: i, c
    t = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= 65 .and. c <= 90) t(i:i) = achar(c + 32)
    end do
  end function lower

end module m_tetra
