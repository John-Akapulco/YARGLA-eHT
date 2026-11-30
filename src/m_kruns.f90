!> Calculs bind supplémentaires à des points k choisis :
!>  * mode 'orb' : coefficients (réels + imaginaires) des orbitales cristallines,
!>                 énergies et matrice de charge de Mulliken -> « une bande à k » ;
!>  * mode 'fat' : énergies + matrice de charge le long du chemin -> fat bands ;
!>  * mode 'frag' : orbitales des fragments isolés (section FMO, coefficients) ;
!>  * mode 'fco' : orbitales cristallines de fragments aux points k (section FCO).
!> Les modes 'orb' et 'fat' retirent la section FMO/FCO de l'entrée.
!>
!> Le fichier d'entrée d'origine est recopié en retirant les sections Band,
!> K Points, Projected DOS, COOP et Print, puis on ajoute nos propres points k
!> et options d'impression. La géométrie, les paramètres et le nombre
!> d'électrons ne sont donc jamais réécrits.
!>
!> Convention de phase (vérifiée sur une chaîne H2 asymétrique) :
!>   psi_nk(r) = somme_R exp(+2 i pi k.n) somme_mu c_mu phi_mu(r - tau_mu - R)
!> avec c_mu = (partie réelle, partie imaginaire) telles qu'imprimées par bind.
module m_kruns
  use m_util
  implicit none
  private

  type, public :: kpoint_wf
    character(len=16) :: label = ''
    real(dp) :: k(3) = 0
    real(dp), allocatable :: e(:)          ! (norb) énergies, eV
    real(dp), allocatable :: cre(:,:)      ! (norb MO, norb AO) partie réelle
    real(dp), allocatable :: cim(:,:)      ! partie imaginaire
    real(dp), allocatable :: q(:,:)        ! matrice de charge (MO, AO), lignes de somme 1
  end type kpoint_wf

  public :: write_k_input, run_bind, read_k_output

contains

  !> Écrit dst à partir de src en remplaçant les points k et l'impression.
  !> Renvoie changed = .true. si le fichier dst a changé (il faut relancer bind).
  subroutine write_k_input(src, dst, kpts, nk, mode, changed)
    character(len=*), intent(in) :: src, dst, mode
    real(dp), intent(in) :: kpts(:,:)
    integer, intent(in) :: nk
    logical, intent(out) :: changed
    character(len=LL), allocatable :: L(:), old(:)
    character(len=LL), allocatable :: out(:)
    character(len=LL) :: key
    character(len=LL), allocatable :: fsec(:)
    integer :: nl, i, n, j, no, nold, u, nfs
    logical :: has_avg

    call read_all_lines(src, L, nl)
    allocate(out(nl + nk + 64))
    allocate(fsec(260))
    no = 0
    nfs = 0
    has_avg = .false.
    i = 0
    do while (i < nl)
      i = i + 1
      if (is_comment(L(i))) then
        call push(L(i))
        cycle
      end if
      key = upper(adjustl(L(i)))
      if (trim(key) == 'BAND') then
        call skip_data(1)                       ! nombre de points par segment
        call skip_data(1)                       ! nombre de points spéciaux
        n = to_int(adjustl(L(i)))
        call skip_data(n)
      else if (startswith(key, 'K POINTS') .or. startswith(key, 'KPOINTS') &
               .or. startswith(key, 'K-POINTS')) then
        if (index(key, 'AUTO') > 0) call fatal('« K points auto » non pris en charge par yargla-eht ; '// &
             'donnez une liste explicite de points k (poscar2bind.py le fait).')
        call skip_data(1)
        n = to_int(adjustl(L(i)))
        call skip_data(n)
      else if (startswith(key, 'PROJECT')) then
        call skip_data(1)
        n = to_int(adjustl(L(i)))
        do j = 1, n
          call skip_data(1)
          do while (ends_with_backslash(L(i)))   ! lignes de continuation
            call skip_data(1)
          end do
        end do
      else if (trim(key) == 'COOP') then
        call skip_data(1)
        n = to_int(adjustl(L(i)))
        call skip_data(n)
      else if (trim(key) == 'FMO' .or. trim(key) == 'FCO') then
        ! section des fragments : gardée de côté, réécrite seulement pour les calculs « frag » et « fco »
        call skip_data(1)
        n = to_int(adjustl(L(i)))
        nfs = 1
        fsec(1) = L(i)
        call skip_data(1)
        nfs = 2
        fsec(2) = L(i)
        do j = 1, n
          call skip_data(1)
          if (nfs < size(fsec)) nfs = nfs + 1
          fsec(nfs) = L(i)
        end do
      else if (startswith(key, 'PRINT')) then
        do while (i < nl)
          i = i + 1
          key = upper(adjustl(L(i)))
          if (startswith(key, 'END_PRINT') .or. startswith(key, 'END PRINT')) exit
        end do
      else if (startswith(key, 'JUST AVERA') .or. startswith(key, 'NO TOTAL DOS')) then
        cycle                                   ! retiré : nous ajoutons ce qu'il faut
      else if (startswith(key, 'WALSH')) then
        call fatal('les calculs Walsh ne sont pas pris en charge par yargla-eht')
      else
        if (startswith(key, 'AVERAGE PROP')) has_avg = .true.
        call push(L(i))
      end if
    end do

    call push('; ---- ajouté par yargla-eht (mode '//trim(mode)//') ----')
    if (.not. has_avg) call push('Average Properties')
    call push('No Total DOS')
    call push('K Points')
    call push(itoa(nk))
    do j = 1, nk
      call push(trim(rtoa(kpts(1,j), 10))//' '//trim(rtoa(kpts(2,j), 10))//' '// &
                trim(rtoa(kpts(3,j), 10))//' 1')
    end do
    if (nfs > 0 .and. (mode == 'frag' .or. mode == 'fco')) then
      call push(merge('FMO', 'FCO', mode == 'frag'))
      do j = 1, nfs
        call push(fsec(j))
      end do
    end if
    call push('Print')
    call push('orbital mapping')
    call push('levels')
    if (mode /= 'frag') call push('charge matrix')
    if (mode == 'orb' .or. mode == 'frag' .or. mode == 'fco') call push('wave functions')   ! fco : dessin des FCO
    call push('End_Print')

    ! ne réécrire (et relancer bind) que si le contenu a changé
    changed = .true.
    if (file_exists(dst) .and. file_exists(trim(dst)//'.out')) then
      call read_all_lines(dst, old, nold)
      if (nold == no) changed = any(old(1:no) /= out(1:no))
    end if
    if (changed) then
      open(newunit=u, file=trim(dst), status='replace', action='write')
      do j = 1, no
        write(u, '(a)') trim(out(j))
      end do
      close(u)
    end if

  contains

    subroutine push(s)
      character(len=*), intent(in) :: s
      character(len=LL), allocatable :: t(:)
      if (no == size(out)) then
        allocate(t(2*no))
        t(1:no) = out(1:no)
        call move_alloc(t, out)
      end if
      no = no + 1
      out(no) = s
    end subroutine push

    !> Saute m lignes de données (les commentaires ne comptent pas).
    subroutine skip_data(m)
      integer, intent(in) :: m
      integer :: c
      c = 0
      do while (c < m)
        i = i + 1
        if (i > nl) call fatal('entrée bind tronquée : '//trim(src))
        if (.not. is_comment(L(i))) c = c + 1
      end do
    end subroutine skip_data

  end subroutine write_k_input

  logical function ends_with_backslash(s)
    character(len=*), intent(in) :: s
    integer :: n
    n = len_trim(s)
    ends_with_backslash = .false.
    if (n > 0) ends_with_backslash = (s(n:n) == '\')
  end function ends_with_backslash

  !> Lance bind sur le fichier f (bind écrit f.out, f.status, ...).
  subroutine run_bind(bindexe, f)
    character(len=*), intent(in) :: bindexe, f
    integer :: stat, cstat
    write(*, '(a)') '  bind '//trim(f)//' ...'
    call execute_command_line(trim(bindexe)//' '//trim(f)//' > '//trim(f)//'.log 2>&1', &
                              exitstat=stat, cmdstat=cstat)
    if (cstat /= 0 .or. stat /= 0) call fatal('échec de bind sur '//trim(f)//' (voir '//trim(f)//'.log)')
    if (.not. file_exists(trim(f)//'.out')) call fatal('bind n''a pas produit '//trim(f)//'.out')
  end subroutine run_bind

  !> Relit la sortie d'un calcul 'orb' ou 'fat'. Lecture en flux, ligne par ligne :
  !> la sortie 'fat' peut faire des centaines de milliers de lignes.
  subroutine read_k_output(fname, norb, wf, nk, want_wf)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: norb, nk
    type(kpoint_wf), intent(inout) :: wf(:)
    logical, intent(in) :: want_wf
    character(len=512) :: line
    character(len=64) :: tok(8)
    integer :: u, ios, ik, j, nt, ip
    real(dp) :: x
    logical :: ok

    do j = 1, nk
      allocate(wf(j)%e(norb), wf(j)%q(norb, norb))
      wf(j)%e = 0
      wf(j)%q = 0
      if (want_wf) then
        allocate(wf(j)%cre(norb, norb), wf(j)%cim(norb, norb))
        wf(j)%cre = 0
        wf(j)%cim = 0
      end if
    end do
    open(newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
    if (ios /= 0) call fatal('impossible d''ouvrir '//trim(fname))
    ik = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      ! calcul moléculaire (0D) : bind n'imprime pas d'en-tête « Kpoint », un seul jeu d'orbitales
      if (ik == 0 .and. nk == 1 .and. (index(line, '*** Wavefunctions') > 0 .or. &
          index(line, 'Energies (in eV)') > 0)) ik = 1
      if (startswith(line, ';***& Kpoint:')) then
        ik = ik + 1
        if (ik > nk) call fatal(trim(fname)//' : plus de points k que prévu')
      else if (ik == 0) then
        cycle
      else if (want_wf .and. startswith(line, ';'//achar(9)//'***> REAL:')) then
        call read_matrix(u, norb, wf(ik)%cre)
      else if (want_wf .and. startswith(line, ';'//achar(9)//'***> IMAGINARY:')) then
        call read_matrix(u, norb, wf(ik)%cim)
      else if (index(line, 'Energies (in eV)') > 0) then
        ! « 12:--->  -9.35657  [2.000 Electrons] »
        do j = 1, norb
          read(u, '(a)') line
          ip = index(line, '>')
          call split(line(ip+1:), tok, nt)
          call to_real(tok(1), x, ok)
          wf(ik)%e(j) = x
        end do
      else if (index(line, 'Complete Charge Matrix') > 0) then
        call read_matrix(u, norb, wf(ik)%q)
      end if
    end do
    close(u)
    if (ik /= nk) call fatal(trim(fname)//' : '//itoa(ik)//' points k lus au lieu de '//itoa(nk))
  end subroutine read_k_output

  !> Lit une matrice imprimée par bind en blocs de colonnes :
  !>   ligne d'en-tête (noms des orbitales), puis n lignes « i  v1 v2 v3 ».
  subroutine read_matrix(u, n, m)
    integer, intent(in) :: u, n
    real(dp), intent(out) :: m(n, n)
    character(len=512) :: line
    character(len=64) :: tok(16)
    integer :: nt, col0, row, j, ncol, ios
    logical :: ok
    col0 = 0
    do while (col0 < n)
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) call fatal('matrice tronquée dans la sortie bind')
      if (len_trim(line) == 0) cycle
      call split(line, tok, nt)
      if (.not. is_int(tok(1))) cycle                ! ligne d'en-tête
      row = to_int(tok(1))
      ncol = nt - 1
      do j = 1, ncol
        call to_real(tok(1+j), m(row, col0 + j), ok)
      end do
      if (row == n) col0 = col0 + ncol             ! fin d'un bloc de colonnes
    end do
  end subroutine read_matrix

end module m_kruns
