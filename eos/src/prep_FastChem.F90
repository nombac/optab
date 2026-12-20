
! MAKE CONFIGURATION FILE, T-P GRID AND TABLE OF (T, LNK(T)) FOR FASTCHEM

#define ATOMIC_IONS
#define FASTCHEM_ORIGINAL
#define OPTAB_DATABASE_DIR "../../database/"
#define FASTCHEM_INPUT_DIR "../FastChem/input/"

PROGRAM prep_FastChem

  USE ISO_FORTRAN_ENV
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
  USE const_module, ONLY : k_bol, clight, m_ele, pi, h, ev_to_erg, c2, hi_level_count
  IMPLICIT NONE

  REAL(REAL64), PARAMETER :: bar = 1d6
  REAL(REAL64) :: p, pmin, pmax, dp
  REAL(REAL64) :: a1, a2, a3, a4, a5
  REAL(REAL64) :: tmp_min, tmp_max, dtmp
  REAL(REAL64), ALLOCATABLE, DIMENSION(:) :: tmp, q_i, q_n
  REAL(REAL64) :: lnk, kt
  REAL(REAL64), ALLOCATABLE :: h2_logk(:)
  REAL(REAL64) :: eneion, next_limit, aff(92)
  INTEGER :: thermo_unit
  REAL(REAL64), ALLOCATABLE :: u(:), cv(:)
  LOGICAL :: have_ion, omitted
  REAL(REAL64), PARAMETER :: tmp_threshold = 1d4
  INTEGER :: lmax, l, na, ni, ab, iostat, j, jmax
  INTEGER, PARAMETER :: max_line_len = 1024
  CHARACTER(MAX_LINE_LEN) :: linebuf
  CHARACTER :: species*16
  CHARACTER*64 :: fname_config, fname_tpgrid, fname_output, fname_output_monitor, fname_species, dname_lnK, id
  CHARACTER :: cna*3, cni*2, fname*96, cnia*3, cnib*3, csign*1, fname_pf*96
  CHARACTER(LEN=2), PARAMETER, DIMENSION(92) :: &
       celem = ['H ', 'He', 'Li', 'Be', 'B ', 'C ', 'N ', 'O ', 'F ', 'Ne', &
       'Na', 'Mg', 'Al', 'Si', 'P ', 'S ', 'Cl', 'Ar', 'K ', 'Ca', &
       'Sc', 'Ti', 'V ', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', &
       'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y ', 'Zr', &
       'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', &
       'Sb', 'Te', 'I ', 'Xe', 'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', &
       'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', &
       'Lu', 'Hf', 'Ta', 'W ', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', &
       'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn', 'Fr', 'Ra', 'Ac', 'Th', &
       'Pa', 'U ']
  CHARACTER(LEN=2), PARAMETER, DIMENSION(79) :: &
       abund = ['H ', 'He', 'O ', 'C ', 'Ne', 'N ', 'Mg', 'Si', 'Fe', 'S ', &
       'Al', 'Ar', 'Ca', 'Na', 'Ni', 'Cr', 'Cl', 'Mn', 'P ', 'K ', &
       'Co', 'Ti', 'Zn', 'F ', 'Cu', 'V ', 'Ge', 'Se', 'Sc', 'Ga', &
       'Sr', 'B ', 'Zr', 'Rb', 'As', 'Y ', 'Te', 'Ba', 'Sn', 'Mo', &
       'Ru', 'Pb', 'Cd', 'Pt', 'Ce', 'Pd', 'Nb', 'Nd', 'Os', 'Ir', &
       'Be', 'Hg', 'La', 'Dy', 'Cs', 'Gd', 'Li', 'Sb', 'Sm', 'Ag', &
       'Er', 'Au', 'Rh', 'Tl', 'W ', 'Hf', 'Yb', 'In', 'Pr', 'Bi', &
       'Eu', 'Ho', 'Tb', 'Re', 'Tm', 'Lu', 'Th', 'Ta', 'U ']


  OPEN(1,FILE='prep_FastChem.dat',STATUS='OLD', RECL=max_line_len)
  READ(1,*) id
  READ(1,*) tmp_min, tmp_max, lmax
  READ(1,*) pmin, pmax, jmax
  CLOSE(1)
!  id = 'tab40'

  ! T-P GRID
  ! log10(P/Ba)
!  jmax = 40 + 1
!  pmin = -4d0
!  pmax = 9d0

  ! log10(T/K)
!  lmax = 40 + 1
!  tmp_min = 2.5d0
!  tmp_max = 6d0
  
  IF (lmax<2 .OR. jmax<2 .OR. tmp_max<=tmp_min .OR. pmax<=pmin) ERROR STOP 'Invalid log grid'
  CALL EXECUTE_COMMAND_LINE('mkdir "'//FASTCHEM_INPUT_DIR//'lnK_'//TRIM(id)//'"', EXITSTAT=iostat)
  IF (iostat/=0) ERROR STOP 'Cannot create lnK directory; use a new label'
  CALL EXECUTE_COMMAND_LINE('mkdir -p "'//FASTCHEM_INPUT_DIR//'../output"')

  fname_config = 'config.input_'//TRIM(id)
  fname_tpgrid = 'tpgrid_'//TRIM(id)//'.dat'
  fname_output = TRIM(id)//'.dat'
  fname_output_monitor = TRIM(id)//'_monitor.dat'
  fname_species = 'lnK_'//TRIM(id)//'.dat'
  dname_lnk = 'lnK_'//TRIM(id)

  PRINT *, 'configuration file:', TRIM(fname_config)
  ! CONFIGURATION FILE
  OPEN(1, FILE=FASTCHEM_INPUT_DIR//TRIM(fname_config), STATUS='NEW', RECL=max_line_len)
  WRITE(1,*) '#Atmospheric profile input file'
  WRITE(1,*) 'input/'//TRIM(fname_tpgrid)
  WRITE(1,*) ''
  WRITE(1,*) '#Chemistry calculation type (gas phase)'
  WRITE(1,*) 'g'
  WRITE(1,*) ''
  WRITE(1,*) '#Chemistry output file'
  WRITE(1,*) 'output/'//TRIM(fname_output)
  WRITE(1,*) ''
  WRITE(1,*) '#Monitor output file'
  WRITE(1,*) 'output/'//TRIM(fname_output_monitor)
  WRITE(1,*) ''
  WRITE(1,*) '#FastChem console verbose level (1 - 4); 1 = almost silent, 4 = detailed console output'
  WRITE(1,*) '4'
  WRITE(1,*) ''
  WRITE(1,*) '#Output mixing ratios (MR) or particle number densities (ND, default)'
  WRITE(1,*) 'ND'
  WRITE(1,*) ''
  WRITE(1,*) '#Element abundance file'
  WRITE(1,*) 'input/element_abundances_solar.dat'
  WRITE(1,*) ''
  WRITE(1,*) '#Species data file'
  WRITE(1,*) 'input/'//TRIM(fname_species)
  WRITE(1,*) ''
  WRITE(1,*) '#Accuracy of chemistry iteration'
  WRITE(1,*) '1.0e-4'
  WRITE(1,*) ''
  WRITE(1,*) '#Accuracy of element conservation'
  WRITE(1,*) '1.0e-4'
  WRITE(1,*) ''
  WRITE(1,*) '#Max number of chemistry iterations'
  WRITE(1,*) '80000'
  WRITE(1,*) ''
  WRITE(1,*) '#Max number internal solver iterations'
  WRITE(1,*) '20000'
  WRITE(1,*) ''
  CLOSE(1)

  PRINT *, 'profile input file:', TRIM(fname_tpgrid)
  ALLOCATE(tmp(lmax), q_i(lmax), q_n(lmax))

  OPEN(1,FILE=FASTCHEM_INPUT_DIR//TRIM(fname_tpgrid), STATUS='NEW', RECL=max_line_len)
  WRITE(1,'(A)') '# T[K]-P[bar] grid'
  WRITE(1,'(A,F6.2,A,F6.2,A,I3,A)') '# logT = [',REAL(tmp_min),',',REAL(tmp_max),',',lmax,']'
  WRITE(1,'(A,F6.2,A,F6.2,A,I3,A)') '# logP = [',REAL(pmin),',',REAL(pmax),',',jmax,']'

  dtmp = (tmp_max - tmp_min) / (lmax - 1)
  dp = (pmax - pmin) / (jmax - 1)
  
  DO l = 1, lmax
     tmp(l) = tmp_min + (l - 1) * dtmp
     tmp(l) = 10d0**tmp(l)
     DO j = 1, jmax
        p = pmin + (j - 1) * dp
        !FASTCHEM ACCEPTS PRESSURE IN BAR
        WRITE(1,*) 10d0**p / bar, tmp(l)
     END DO
  END DO
  CLOSE(1) 
  

  ! read electron_affinity data
  OPEN(1,FILE='electron_affinity.tsv',STATUS='OLD', RECL=max_line_len)
  READ(1,*)
  READ(1,*)
  DO na = 1, 92
     READ(1,*) aff(na)
  END DO
  CLOSE(1)
  aff = aff * ev_to_erg / (h * clight) ! eV -> cm^-1
  

  ALLOCATE(u(lmax), cv(lmax))
  OPEN(NEWUNIT=thermo_unit, FILE=FASTCHEM_INPUT_DIR//'thermo_'//TRIM(id)//'.dat', STATUS='NEW')
  WRITE(thermo_unit,*) 'OPTAB1', lmax
  WRITE(thermo_unit,*) tmp
  u = 1.5d0
  cv = 1.5d0
  CALL record('e-', 'basis', '')
  have_ion = .FALSE.

  PRINT *, 'species data file:', TRIM(fname_species)
  PRINT *, 'lnK directory:', TRIM(dname_lnK)

  OPEN(2,FILE=FASTCHEM_INPUT_DIR//TRIM(fname_species), STATUS='NEW', RECL=max_line_len)
  WRITE(2,*) '#'
  WRITE(2,*) '#'
  WRITE(2,*) '#'

  
#ifdef FASTCHEM_ORIGINAL
  PRINT *, 'molecule lnK'
  OPEN(1, FILE=FASTCHEM_INPUT_DIR//'logK_ext.dat', STATUS='OLD', RECL=max_line_len)
  READ(1,*)!HEADER
  READ(1,*)!HEADER
  READ(1,*)!HEADER
  DO
     READ(1,'(A)',IOSTAT=iostat) linebuf
     IF(iostat==iostat_end) EXIT
     IF(iostat/=0) ERROR STOP 'Cannot read logK_ext.dat'
     species = linebuf(1:INDEX(linebuf,' ')-1)
     READ(1,*) a1, a2, a3, a4, a5
!     PRINT *, TRIM(species)
     READ(1,*)

     fname = TRIM(dname_lnK)//'/'//TRIM(species)//'.dat'
#ifdef ATOMIC_IONS
     IF(exclude(species)) CYCLE
#endif     
     WRITE(2,*) TRIM(linebuf)
     WRITE(2,*) 'f input/'//TRIM(fname)
     WRITE(2,*) ' '
     
     OPEN(3, FILE=FASTCHEM_INPUT_DIR//TRIM(fname), RECL=max_line_len)
     WRITE(3,*) tmp_min, dtmp, ' log'
     IF (species == 'H2' .OR. species == 'H2+') THEN
        CALL atomic_pf(q_n, 1, 0, tmp, eneion)
        IF (species == 'H2') THEN
           IF (ALLOCATED(h2_logk)) ERROR STOP 'Duplicate H2'
           ALLOCATE(h2_logk(lmax))
           CALL hydrogen_lnk(tmp, q_n, h2_logk)
        ELSE
           IF (have_ion) ERROR STOP 'Duplicate H2+'
           have_ion = .TRUE.
           CALL hydrogen_ion(tmp, q_n, eneion, q_i)
        END IF
        DO l = 1, lmax
           IF (species == 'H2') THEN
              WRITE(3,*) h2_logk(l)
           ELSE
              WRITE(3,*) q_i(l)
           END IF
        END DO
        CALL record(species, 'absolute', linebuf)
     ELSE
        ! Derivatives of ln K with respect to ln T, before adding atomic terms.
        u = -a1/tmp + a2 + a4*tmp + 2*a5*tmp**2
        cv = a2 + 2*a4*tmp + 6*a5*tmp**2
        WHERE (tmp >= tmp_threshold)
           u = 0d0
           cv = 0d0
        END WHERE
        CALL record(species, 'relative', linebuf)
        DO l = 1, lmax
           lnK = a1/tmp(l) + a2*LOG(tmp(l)) + a3 + a4*tmp(l) + a5*tmp(l)**2
           IF(tmp(l) >= tmp_threshold) THEN
              WRITE(3,*) LOG(TINY(lnK))
           ELSE
              WRITE(3,*) lnK
           END IF
        END DO
     END IF
     CLOSE(3)

!     PRINT *, 'lnK/'//TRIM(species)//'.dat'
  END DO
  CLOSE(1)
  IF (.NOT.have_ion) ERROR STOP 'Missing H2+ entry in logK_ext.dat'
  IF (.NOT.ALLOCATED(h2_logk)) ERROR STOP 'Missing H2 entry in logK_ext.dat'
#endif  
#ifdef ATOMIC_IONS
  PRINT *, 'atom lnK'
  DO ab = 1, 79 ! abundance order
     DO na = 1, 92
        IF(celem(na) == abund(ab)) EXIT
     END DO
     WRITE(*,'(A3)',ADVANCE='NO') celem(na)//' '
     CALL atomic_pf(q_n, na, 0, tmp, next_limit, omitted)
     IF(omitted) ERROR STOP 'Neutral partition function missing'
     CALL record(celem(na), 'basis', '')
     DO ni = -1, na-1 ! ionization level (-1: anion, 0: neutral, 1: 1+, 2:, 2+, ....)

        IF(ni+1 .GT. na) CYCLE ! veto
        IF(ni .EQ. -1 .AND. na .NE. 1) CYCLE ! consider anion only for H
        
        IF(ni == 0) eneion = 0d0

        WRITE(cna,'(I3.3)') na
        WRITE(cni,'(I2.2)') ni+1
        IF(ni   .EQ. -1) THEN ! ANION
           ! H- has only one bound state (1s^2, singlet S).
           q_i(:) = 1d0
           u = 1.5d0
           cv = 1.5d0
           eneion = aff(na)
           csign = '-'
           cnib = '1'
           cnia = ' 1'
        ELSE
           ! Sum every threshold, including those of omitted intermediate ions.
           eneion = eneion + next_limit
           IF(ni+1 == na) THEN
              q_i(:) = 1d0
              u = 1.5d0
              cv = 1.5d0
           ELSE
              CALL atomic_pf(q_i, na, ni+1, tmp, next_limit, omitted)
              IF(omitted) THEN
                 WRITE(error_unit,*) 'WARNING: missing ground g; omitting ion Z, charge:', na, ni+1
                 CYCLE
              END IF
           END IF
           csign = '+'
           IF(ni+1 .LT. 10) THEN
              WRITE(cnib,'(I1)') ni+1
              WRITE(cnia,'(I2)') -(ni+1)
           ELSE
              WRITE(cnib,'(I2)') ni+1
              WRITE(cnia,'(I3)') -(ni+1)
           END IF
        END IF

        fname = TRIM(dname_lnk)//'/k'//cna//cni//'.dat'
        fname_pf = TRIM(dname_lnk)//'/pf'//cna//cni//'.dat'
        species = TRIM(celem(na))//'1'//csign//TRIM(cnib)
        u = u + MERGE(-eneion,eneion,ni == -1)*c2/tmp
        CALL record(species, 'absolute', ': '//celem(na)//' 1 e- '//cnia)
        WRITE(2,*) TRIM(celem(na))//'1'//csign//TRIM(cnib)//' '//TRIM(celem(na))//'_Ion : '//celem(na)//' 1 e- '//cnia//' #'
        WRITE(2,*) 'f input/'//TRIM(fname)
        WRITE(2,*) ' '
        OPEN(1, FILE=FASTCHEM_INPUT_DIR//fname, RECL=max_line_len)
        OPEN(3, FILE=FASTCHEM_INPUT_DIR//fname_pf, RECL=max_line_len)
        WRITE(1,*) tmp_min, dtmp, ' log'
        DO l = 1, lmax
           kt = k_bol * tmp(l)
           IF (.NOT. ieee_is_finite(q_i(l)) .OR. .NOT. ieee_is_finite(q_n(l)) .OR. &
               q_i(l) <= 0d0 .OR. q_n(l) <= 0d0) THEN
              WRITE(error_unit,*) 'Invalid partition function: Z, charge, T, Qn, Qi', na, ni, tmp(l), q_n(l), q_i(l)
              ERROR STOP
           END IF
           ! Evaluate ln K directly to avoid underflow in the Boltzmann factor.
           ! Direct equilibrium constant relative to the neutral atom.
           lnk = LOG(2d0) + 1.5d0 * LOG(2d0 * pi * m_ele * kt / h**2) + LOG(kt / bar)
           IF(ni == -1) THEN
              lnk = -lnk + eneion * h * clight / kt + LOG(q_i(l)) - LOG(q_n(l))
           ELSE
              lnk = (ni+1) * lnk - eneion * h * clight / kt + LOG(q_i(l)) - LOG(q_n(l))
           END IF
           WRITE(3,*) q_n(l), q_i(l), lnk
           WRITE(1,*) lnk
        END DO
        CLOSE(1)
        CLOSE(3)
     END DO
  END DO
#endif
  CLOSE(2)
  CLOSE(thermo_unit)
  PRINT *, ''
  PRINT *, 'Go to FastChem directory and run FastChem:'
  PRINT *, './fastchem input/'//TRIM(fname_config)

  STOP

CONTAINS

  SUBROUTINE record(label, mode, description)
    CHARACTER(*), INTENT(IN) :: label, mode, description
    INTEGER :: pos, last
    IF (.NOT.ALL(ieee_is_finite(u)) .OR. .NOT.ALL(ieee_is_finite(cv))) ERROR STOP 'Invalid thermal data'
    WRITE(thermo_unit,'(A)') TRIM(label)//' '//mode
    IF (mode /= 'basis') THEN
       pos = INDEX(description, ':')
       last = INDEX(description, '#') - 1
       IF (last < 0) last = LEN_TRIM(description)
       IF (pos == 0 .OR. last <= pos) ERROR STOP 'Missing stoichiometry'
       WRITE(thermo_unit,'(A)') description(pos+1:last)
    END IF
    WRITE(thermo_unit,*) u
    WRITE(thermo_unit,*) cv
  END SUBROUTINE

  SUBROUTINE hydrogen_ion(t,qh,ion,logk)
    ! 2H -> H2+ + e- : hydrogen ionization plus H + H+ association.
    REAL(REAL64), INTENT(IN) :: t(:), qh(:), ion
    REAL(REAL64), INTENT(OUT) :: logk(:)
    REAL(REAL64), PARAMETER :: mh=1.6735575d-24, mp=1.67262192369d-24, mu=mh*mp/(mh+mp)
    INTEGER, PARAMETER :: nmax(0:19)=[35,34,33,31,30,28,27,25,24,22,20,19,17,15,13,11,9,6,3,1]
    REAL(REAL64) :: q(size(t)), w(size(t)), ex(size(t)), binding, d0
    INTEGER :: file, v, n, iv, jrot, stat
    CHARACTER(256) :: line
    OPEN(NEWUNIT=file,FILE=OPTAB_DATABASE_DIR//'H2plus/h2plus.dat',STATUS='OLD')
    q=0; u=0; cv=0; d0=0
    DO v=0,19
       DO n=0,nmax(v)
          READ(file,'(A)') line
          READ(line,*) iv,jrot,binding
          IF (iv/=v .OR. jrot/=n .OR. .NOT.ieee_is_finite(binding) .OR. binding<=0) ERROR STOP 'Invalid H2+ level'
          IF (v==0 .AND. n==0) d0=binding
          IF (binding>d0) ERROR STOP 'Invalid H2+ binding energy'
          ex=(d0-binding)*c2/t
          w=0.5d0*(2*n+1)*(1+2*MOD(n,2))*EXP(-ex)
          q=q+w
          u=u+w*ex
          cv=cv+w*ex**2
       END DO
    END DO
    READ(file,'(A)',IOSTAT=stat) line
    IF (stat/=iostat_end) ERROR STOP 'Unexpected H2+ data'
    CLOSE(file)
    cv=1.5d0+cv/q-(u/q)**2
    u=1.5d0+u/q+(ion-d0)*c2/t
    logk=LOG(2d0)+1.5d0*LOG(m_ele/mu)+LOG(q)-2*LOG(qh)+(d0-ion)*c2/t
    IF (.NOT.ALL(ieee_is_finite(logk))) ERROR STOP 'Invalid H2+ equilibrium constant'
  END SUBROUTINE

  SUBROUTINE hydrogen_lnk(t, qh, logk)
    REAL(REAL64), INTENT(IN) :: t(:), qh(:)
    REAL(REAL64), INTENT(OUT) :: logk(:)
    ! Popovas & Jorgensen (2016), Case 8, Table A.1. X state only.
    ! Last J before exceeding D0 or reaching nonpositive spacing, for each v.
    INTEGER, PARAMETER :: last_j(0:15) = [31,30,28,27,25,23,22,20,18,16,14,12,10,7,3,0]
    REAL(REAL64), PARAMETER :: d0 = 36118.0696d0 ! cm^-1 relative to (0,0)
    REAL(REAL64), PARAMETER :: mh = 1.6735575d-24 ! hydrogen atom, g
    REAL(REAL64) :: x, y, a(0:6), term, origin, energy, q(size(t))
    INTEGER :: v, rot, m, count_levels
    REAL(REAL64) :: w(size(t)), ex(size(t))

    IF (ANY(.NOT.ieee_is_finite(qh)) .OR. ANY(qh <= 0d0)) ERROR STOP 'Invalid H partition function'
    q = 0d0
    u = 0d0
    cv = 0d0
    count_levels = 0
    DO v = 0, UBOUND(last_j,1)
       x = v + 0.5d0
       ! Dunham polynomial in x = v + 1/2 and y = J(J+1), in cm^-1.
       a(0) = x*(4408.97d0+x*(-127.648d0+x*(2.90163d0+x*(-0.302736d0+x*(0.0175198d0-x*0.000606749d0)))))
       a(1) = 60.8994d0+x*(-3.22767d0+x*(0.165697d0+x*(-0.031327d0+x*(0.00278106d0-x*0.000105554d0))))
       a(2) = -0.0464547d0+x*(0.00251022d0+x*(-0.000458971d0+x*(6.61024d-5-x*3.45438d-6)))
       a(3) = 4.6066d-5+x*(-2.85502d-6+x*(5.036d-7-x*4.15522d-8))
       a(4) = -4.44761d-8+x*(2.15163d-9-x*2.1465d-10)
       a(5) = 2.89037d-11-x*7.60784d-13
       a(6) = -8.51258d-15
       IF (v == 0) origin = a(0)
       DO rot = 0, last_j(v)
          y = rot*(rot+1)
          term = a(6)
          DO m = 5, 0, -1
             term = term*y + a(m)
          END DO
          energy = term - origin
          IF (energy < 0d0 .OR. energy > d0) ERROR STOP 'Invalid H2 level'
          ! Nuclear spin weights normalized to 1/4 (even J) and 3/4 (odd J).
          ex = c2*energy/t
          w = 0.25d0*(2*rot+1)*(1+2*MOD(rot,2))*EXP(-ex)
          q = q + w
          u = u + w*ex
          cv = cv + w*ex**2
          count_levels = count_levels + 1
       END DO
    END DO
    IF (count_levels /= 302) ERROR STOP 'H2 level count'
    cv = 1.5d0 + cv/q - (u/q)**2
    u = 1.5d0 + u/q - c2*d0/t
    ! 2H -> H2, dimensionless pressure equilibrium constant at 1 bar.
    logk = LOG(bar/(k_bol*t)) + 1.5d0*LOG(h**2/(pi*mh*k_bol*t)) + LOG(q) - 2d0*LOG(qh) + c2*d0/t
    IF (ANY(.NOT.ieee_is_finite(logk))) ERROR STOP 'Invalid H2 equilibrium constant'
  END SUBROUTINE hydrogen_lnk


  SUBROUTINE atomic_pf(q,na,ni,tmp,eneion,omitted)
    USE HDF5
    USE H5LT

    INTEGER(HID_T) :: file_spec, grp_prop, grp_ion
    INTEGER(HSIZE_T), DIMENSION(1) :: dims

    REAL(REAL64), INTENT(OUT) :: q(:)
    INTEGER(INT32), INTENT(IN) :: na ! atomic number
    INTEGER(INT32), INTENT(IN) :: ni ! ionization level (0 = neutral)
    REAL(REAL64), INTENT(IN) :: tmp(:) ! temperature
    REAL(REAL64), INTENT(OUT), OPTIONAL :: eneion
    LOGICAL, INTENT(OUT), OPTIONAL :: omitted
    INTEGER(INT32), ALLOCATABLE :: gtot(:)
    REAL(REAL64), ALLOCATABLE :: ene(:)
    REAL(REAL64) :: mass
    INTEGER(INT32) :: error, j, nstates, flag
    LOGICAL :: exists
    CHARACTER :: natm*3, nion*2
    
    
    ! 読み込みファイルを開く
    CALL h5open_f(error)
    
    !-----------------------------------------------------------------------------
    ! 同位体置換体の質量・存在比・分配関数
    CALL h5Fopen_f(OPTAB_DATABASE_DIR//'h5/NIST.h5', H5F_ACC_RDONLY_F, file_spec, error)
    CALL h5Gopen_f(file_spec, 'prop', grp_prop, error) 
    WRITE(natm,'(I3.3)') na
    WRITE(nion,'(I2.2)') ni
    CALL h5Gopen_f(grp_prop, natm//'.'//nion, grp_ion, error)
!    PRINT *, natm//'.'//nion
    dims = [1]
    CALL h5LTread_dataset_f(grp_ion, 'mass'   , H5T_IEEE_F64LE, mass, dims, error)
    CALL h5LTread_dataset_f(grp_ion, 'nstates', H5T_STD_I32LE , nstates, dims, error)
    IF(error /= 0 .OR. nstates < 0) ERROR STOP 'Invalid NIST nstates'
    IF(PRESENT(eneion)) THEN
       CALL h5LTread_dataset_f(grp_ion, 'eneion', H5T_IEEE_F64LE, eneion, dims, error)
       IF(error /= 0 .OR. .NOT. ieee_is_finite(eneion) .OR. eneion <= 0d0) ERROR STOP 'Invalid NIST ionization limit'
    END IF
    IF(PRESENT(omitted)) omitted = nstates == 0
    IF(nstates == 0) THEN
       CALL h5LTread_dataset_f(grp_ion, 'missing_ground_g', H5T_STD_I32LE, flag, dims, error)
       IF(error /= 0 .OR. flag /= 1 .OR. .NOT. PRESENT(omitted)) ERROR STOP 'Unexpected empty NIST level list'
       CALL h5Gclose_f(grp_ion, error)
       CALL h5Gclose_f(grp_prop, error)
       CALL h5Fclose_f(file_spec, error)
       RETURN
    END IF
    ALLOCATE(ene(nstates), gtot(nstates))
    dims = [nstates]
    CALL h5LTread_dataset_f(grp_ion, 'ene' , H5T_IEEE_F64LE, ene , dims, error)
    IF(error /= 0) ERROR STOP 'Cannot read NIST energies'
    CALL h5LTread_dataset_f(grp_ion, 'gtot', H5T_STD_I32LE, gtot, dims, error)
    IF(error /= 0 .OR. ANY(gtot <= 0)) THEN
       WRITE(error_unit,*) 'Invalid NIST statistical weight for Z, charge:', na, ni
       ERROR STOP 'Regenerate NIST.h5'
    END IF
    IF(na==1 .AND. ni==0) THEN
       IF(.NOT.PRESENT(eneion)) ERROR STOP 'Missing H I ionization limit'
       nstates = hi_level_count(ene, gtot, eneion)
    END IF
    DO j = 1, UBOUND(tmp,1)
       CALL compute_q(tmp(j), ene(:nstates), gtot(:nstates), q(j), u(j), cv(j))
    END DO
    DEALLOCATE(ene, gtot)
    CALL h5Gclose_f(grp_ion, error)
    CALL h5Gclose_f(grp_prop, error)
    CALL h5Fclose_f(file_spec, error)

#ifndef UNUSE_GFGAM
    IF(na==1 .AND. ni==0) RETURN
    CALL h5Fopen_f(OPTAB_DATABASE_DIR//'h5/gfgam.h5', H5F_ACC_RDONLY_F, file_spec, error)
    WRITE(natm,'(I3.3)') na
    WRITE(nion,'(I2.2)') ni
    ! ENERGY AND GTOT
    CALL h5Lexists_f(file_spec, natm//nion, exists, error)
    IF(error/=0) ERROR STOP 'Cannot query gfgam.h5'
    IF(exists) THEN
       CALL h5Gopen_f(file_spec, natm//nion, grp_ion, error)
       dims = [1]
       CALL h5LTread_dataset_f(grp_ion, 'nstates', H5T_STD_I32LE , nstates, dims, error)
       IF(error/=0 .OR. nstates<=0) ERROR STOP 'Invalid gfgam level count'
       ALLOCATE(ene(nstates), gtot(nstates))
       dims = [nstates]
       CALL h5LTread_dataset_f(grp_ion, 'ene' , H5T_IEEE_F64LE, ene , dims, error)
       IF(error/=0) ERROR STOP 'Cannot read gfgam energies'
       CALL h5LTread_dataset_f(grp_ion, 'gtot', H5T_STD_I32LE, gtot, dims, error)
       IF(error/=0 .OR. ANY(gtot<=0)) ERROR STOP 'Invalid gfgam weights'
       DO j = 1, UBOUND(tmp,1)
          CALL compute_q(tmp(j), ene, gtot, q(j), u(j), cv(j))
       END DO
       DEALLOCATE(ene, gtot)
       CALL h5Gclose_f(grp_ion, error)
    END IF
    CALL h5Fclose_f(file_spec, error)
#endif

    RETURN
  END SUBROUTINE atomic_pf


  SUBROUTINE compute_q(temp, ene, gtot, q, energy, heat)


    IMPLICIT NONE
    REAL(REAL64), INTENT(IN) :: temp
    REAL(REAL64), INTENT(IN) :: ene(:)
    INTEGER(INT32), INTENT(IN) :: gtot(:)
    REAL(REAL64), INTENT(OUT) :: q, energy, heat
    REAL(REAL64) :: x(size(ene)), w(size(ene))
    IF (.NOT.ALL(ieee_is_finite(ene)) .OR. ANY(ene<0)) ERROR STOP 'Invalid atomic level energy'
    x = c2*ene/temp
    w = gtot*EXP(-x)
    q = SUM(w)
    IF (.NOT.ieee_is_finite(q) .OR. q<=0d0) ERROR STOP 'Invalid atomic partition function'
    energy = DOT_PRODUCT(w,x)/q
    heat = 1.5d0 + DOT_PRODUCT(w,(x-energy)**2)/q
    energy = 1.5d0 + energy
  END SUBROUTINE compute_q
  
         
  LOGICAL FUNCTION exclude(species)
    CHARACTER :: species*16
    exclude = .FALSE.
    IF(&
         TRIM(species) == 'Al1+' .OR. &
         TRIM(species) == 'Ar1+' .OR. &
         TRIM(species) == 'C1+' .OR. &
         TRIM(species) == 'Ca1+' .OR. &
         TRIM(species) == 'Cl1+' .OR. &
         TRIM(species) == 'Co1+' .OR. &
         TRIM(species) == 'Cr1+' .OR. &
         TRIM(species) == 'Cu1+' .OR. &
         TRIM(species) == 'F1+' .OR. &
         TRIM(species) == 'Fe1+' .OR. &
         TRIM(species) == 'Ge1+' .OR. &
         TRIM(species) == 'H1+' .OR. &
         TRIM(species) == 'H1-' .OR. &
         TRIM(species) == 'He1+' .OR. &
         TRIM(species) == 'K1+' .OR. &
         TRIM(species) == 'Mg1+' .OR. &
         TRIM(species) == 'Mn1+' .OR. &
         TRIM(species) == 'N1+' .OR. &
         TRIM(species) == 'Na1+' .OR. &
         TRIM(species) == 'Ne1+' .OR. &
         TRIM(species) == 'Ni1+' .OR. &
         TRIM(species) == 'O1+' .OR. &
         TRIM(species) == 'P1+' .OR. &
         TRIM(species) == 'S1+' .OR. &
         TRIM(species) == 'Si1+' .OR. &
         TRIM(species) == 'Ti1+' .OR. &
         TRIM(species) == 'V1+' .OR. &
         TRIM(species) == 'Zn1+' .OR. &
         TRIM(species) == 'Li1+' .OR. &
         TRIM(species) == 'Be1+' .OR. &
         TRIM(species) == 'B1+' .OR. &
         TRIM(species) == 'Sc1+' .OR. &
         TRIM(species) == 'Ga1+' .OR. &
         TRIM(species) == 'As1+' .OR. &
         TRIM(species) == 'Se1+' .OR. &
         TRIM(species) == 'Rb1+' .OR. &
         TRIM(species) == 'Sr1+' .OR. &
         TRIM(species) == 'Y1+' .OR. &
         TRIM(species) == 'Zr1+' .OR. &
         TRIM(species) == 'Nb1+' .OR. &
         TRIM(species) == 'Mo1+' .OR. &
         TRIM(species) == 'Ru1+' .OR. &
         TRIM(species) == 'Rh1+' .OR. &
         TRIM(species) == 'Pd1+' .OR. &
         TRIM(species) == 'Ag1+' .OR. &
         TRIM(species) == 'Cd1+' .OR. &
         TRIM(species) == 'In1+' .OR. &
         TRIM(species) == 'Sn1+' .OR. &
         TRIM(species) == 'Sb1+' .OR. &
         TRIM(species) == 'Te1+' .OR. &
         TRIM(species) == 'Cs1+' .OR. &
         TRIM(species) == 'Ba1+' .OR. &
         TRIM(species) == 'La1+' .OR. &
         TRIM(species) == 'Ce1+' .OR. &
         TRIM(species) == 'Pr1+' .OR. &
         TRIM(species) == 'Nd1+' .OR. &
         TRIM(species) == 'Sm1+' .OR. &
         TRIM(species) == 'Eu1+' .OR. &
         TRIM(species) == 'Gd1+' .OR. &
         TRIM(species) == 'Tb1+' .OR. &
         TRIM(species) == 'Dy1+' .OR. &
         TRIM(species) == 'Ho1+' .OR. &
         TRIM(species) == 'Er1+' .OR. &
         TRIM(species) == 'Tm1+' .OR. &
         TRIM(species) == 'Yb1+' .OR. &
         TRIM(species) == 'Lu1+' .OR. &
         TRIM(species) == 'Tm1+' .OR. &
         TRIM(species) == 'Hf1+' .OR. &
         TRIM(species) == 'Ta1+' .OR. &
         TRIM(species) == 'W1+' .OR. &
         TRIM(species) == 'Re1+' .OR. &
         TRIM(species) == 'Os1+' .OR. &
         TRIM(species) == 'Ir1+' .OR. &
         TRIM(species) == 'Pt1+' .OR. &
         TRIM(species) == 'Au1+' .OR. &
         TRIM(species) == 'Hg1+' .OR. &
         TRIM(species) == 'Tl1+' .OR. &
         TRIM(species) == 'Pb1+' .OR. &
         TRIM(species) == 'Bi1+' .OR. &
         TRIM(species) == 'Th1+' .OR. &
         TRIM(species) == 'U1+' .OR. &
         TRIM(species) == 'Al1++' .OR. &
         TRIM(species) == 'Ar1++' .OR. &
         TRIM(species) == 'C1++' .OR. &
         TRIM(species) == 'Ca1++' .OR. &
         TRIM(species) == 'Cl1++' .OR. &
         TRIM(species) == 'Co1++' .OR. &
         TRIM(species) == 'Cr1++' .OR. &
         TRIM(species) == 'Cu1++' .OR. &
         TRIM(species) == 'F1++' .OR. &
         TRIM(species) == 'Fe1++' .OR. &
         TRIM(species) == 'Ge1++' .OR. &
         TRIM(species) == 'He1++' .OR. &
         TRIM(species) == 'K1++' .OR. &
         TRIM(species) == 'Mg1++' .OR. &
         TRIM(species) == 'Mn1++' .OR. &
         TRIM(species) == 'N1++' .OR. &
         TRIM(species) == 'Na1++' .OR. &
         TRIM(species) == 'Ne1++' .OR. &
         TRIM(species) == 'Ni1++' .OR. &
         TRIM(species) == 'O1++' .OR. &
         TRIM(species) == 'P1++' .OR. &
         TRIM(species) == 'S1++' .OR. &
         TRIM(species) == 'Si1++' .OR. &
         TRIM(species) == 'Ti1++' .OR. &
         TRIM(species) == 'V1++' .OR. &
         TRIM(species) == 'Zn1++' .OR. &
         TRIM(species) == 'Li1++' .OR. &
         TRIM(species) == 'Be1++' .OR. &
         TRIM(species) == 'B1++' .OR. &
         TRIM(species) == 'Sc1++' .OR. &
         TRIM(species) == 'Ga1++' .OR. &
         TRIM(species) == 'As1++' .OR. &
         TRIM(species) == 'Se1++' .OR. &
         TRIM(species) == 'Rb1++' .OR. &
         TRIM(species) == 'Sr1++' .OR. &
         TRIM(species) == 'Y1++' .OR. &
         TRIM(species) == 'Zr1++' .OR. &
         TRIM(species) == 'Nb1++' .OR. &
         TRIM(species) == 'Mo1++' .OR. &
         TRIM(species) == 'Ru1++' .OR. &
         TRIM(species) == 'Rh1++' .OR. &
         TRIM(species) == 'Pd1++' .OR. &
         TRIM(species) == 'Ag1++' .OR. &
         TRIM(species) == 'Cd1++' .OR. &
         TRIM(species) == 'In1++' .OR. &
         TRIM(species) == 'Sn1++' .OR. &
         TRIM(species) == 'Sb1++' .OR. &
         TRIM(species) == 'Te1++' .OR. &
         TRIM(species) == 'Cs1++' .OR. &
         TRIM(species) == 'Ba1++' .OR. &
         TRIM(species) == 'La1++' .OR. &
         TRIM(species) == 'Ce1++' .OR. &
         TRIM(species) == 'Pr1++' .OR. &
         TRIM(species) == 'Nd1++' .OR. &
         TRIM(species) == 'Sm1++' .OR. &
         TRIM(species) == 'Eu1++' .OR. &
         TRIM(species) == 'Gd1++' .OR. &
         TRIM(species) == 'Tb1++' .OR. &
         TRIM(species) == 'Dy1++' .OR. &
         TRIM(species) == 'Ho1++' .OR. &
         TRIM(species) == 'Er1++' .OR. &
         TRIM(species) == 'Tm1++' .OR. &
         TRIM(species) == 'Yb1++' .OR. &
         TRIM(species) == 'Lu1++' .OR. &
         TRIM(species) == 'Tm1++' .OR. &
         TRIM(species) == 'Hf1++' .OR. &
         TRIM(species) == 'Ta1++' .OR. &
         TRIM(species) == 'W1++' .OR. &
         TRIM(species) == 'Re1++' .OR. &
         TRIM(species) == 'Os1++' .OR. &
         TRIM(species) == 'Ir1++' .OR. &
         TRIM(species) == 'Pt1++' .OR. &
         TRIM(species) == 'Au1++' .OR. &
         TRIM(species) == 'Hg1++' .OR. &
         TRIM(species) == 'Tl1++' .OR. &
         TRIM(species) == 'Pb1++' .OR. &
         TRIM(species) == 'Bi1++' .OR. &
         TRIM(species) == 'Th1++' .OR. &
         TRIM(species) == 'U1++') exclude = .TRUE.
    RETURN
  END FUNCTION exclude


END PROGRAM prep_FastChem
