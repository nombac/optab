#define DIRH5 '../h5/'

PROGRAM convert_gfgam_h5

  USE ISO_FORTRAN_ENV
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
  USE HDF5
  USE H5LT
  IMPLICIT NONE

  INTEGER(HID_T) :: grp_spec, file_h5
  INTEGER(HSIZE_T) :: dims(1)
  INTEGER :: error, nz, nc, nstates, nfiles, unit, ios
  INTEGER, PARAMETER :: max_z = 92
  TYPE level_table
     CHARACTER(5) :: code
     INTEGER(INT32), ALLOCATABLE :: gtot(:)
     REAL(REAL64), ALLOCATABLE :: ene(:)
  END TYPE
  TYPE(level_table) :: levels(max_z*(max_z+1)/2)
  INTEGER :: i
  CHARACTER(5) :: code, elem
  CHARACTER(32) :: filename
  CHARACTER(*), PARAMETER :: output = DIRH5//'gfgam.h5'
  LOGICAL :: exists

  ! Validate all available input tables before creating the output.
  nfiles = 0
  DO nz = 1, max_z
     DO nc = 0, nz-1
        WRITE(code,'(I3.3,I2.2)') nz, nc
        WRITE(elem,'(I2,".",I2.2)') nz, nc
        filename = 'atoms/gf'//code(2:)//'.gam'
        INQUIRE(FILE=filename, EXIST=exists)
        IF (.NOT.exists) CYCLE
        OPEN(NEWUNIT=unit, FILE=filename, STATUS='OLD', ACTION='READ', IOSTAT=ios)
        IF (ios /= 0) CALL fail('cannot open file')
        CALL read_levels(levels(nfiles+1))
        CLOSE(unit)
        ASSOCIATE (e => levels(nfiles+1)%ene)
           IF (code == '04100' .AND. COUNT(e == 0d0) == 2) THEN
              WRITE(error_unit,'(A)') 'WARNING: excluding Nb I (gf4100.gam): two zero-energy levels in the first table'
              CYCLE
           END IF
           IF (COUNT(e == 0d0) /= 1) CALL fail('expected exactly one zero-energy level')
        END ASSOCIATE
        nfiles = nfiles + 1
        levels(nfiles)%code = code
     END DO
  END DO
  IF (nfiles == 0) ERROR STOP 'No Kurucz levels converted'

  CALL h5open_f(error)
  IF (error /= 0) ERROR STOP 'Cannot initialize HDF5'
  CALL h5Fcreate_f(output, H5F_ACC_EXCL_F, file_h5, error)
  IF (error /= 0) ERROR STOP 'Cannot create ../h5/gfgam.h5 (existing files are not overwritten)'

  DO i = 1, nfiles
     code = levels(i)%code
     filename = 'atoms/gf'//code(2:)//'.gam'
     ASSOCIATE (ene => levels(i)%ene, gtot => levels(i)%gtot)
        nstates = SIZE(ene)
        CALL h5Gcreate_f(file_h5, code, grp_spec, error)
        IF (error /= 0) CALL fail('cannot create group')
        dims = [1]
        CALL h5LTmake_dataset_f(grp_spec, 'nstates', 1, dims, H5T_STD_I32LE, nstates, error)
        IF (error /= 0) CALL fail('cannot write nstates')
        dims = [nstates]
        CALL h5LTmake_dataset_f(grp_spec, 'ene', 1, dims, H5T_IEEE_F64LE, ene, error)
        IF (error /= 0) CALL fail('cannot write ene')
        CALL h5LTmake_dataset_f(grp_spec, 'gtot', 1, dims, H5T_STD_I32LE, gtot, error)
        IF (error /= 0) CALL fail('cannot write gtot')
        CALL h5Gclose_f(grp_spec, error)
        IF (error /= 0) CALL fail('cannot close group')
     END ASSOCIATE
  END DO
  CALL h5Fclose_f(file_h5, error)
  IF (error /= 0) ERROR STOP 'Cannot close gfgam.h5'
  CALL h5close_f(error)
  IF (error /= 0) ERROR STOP 'Cannot close HDF5'
  PRINT '(A,I0,A)', output//': ', nfiles, ' species'

CONTAINS

  SUBROUTINE read_levels(table)
    TYPE(level_table), INTENT(OUT) :: table
    CHARACTER(1024) :: line
    CHARACTER(16) :: words(8), even, odd
    INTEGER :: neven, nodd, observed, l, saved, positive, n
    REAL(REAL64) :: energy
    REAL(REAL64) :: j
    LOGICAL :: j_first

    READ(unit,'(A)',IOSTAT=ios) line
    IF (ios /= 0) CALL fail('missing header')
    neven = -1
    nodd = -1
    ! Cr VIII and Ag I have legacy headers and no ELEM marker.
    j_first = INDEX(line, 'EVEN LEVELS') /= 0
    IF (j_first) THEN
       READ(line,*,IOSTAT=ios) words(1:3), neven, even, words(4), nodd, odd
       IF (ios /= 0) CALL fail('invalid J-first header')
       IF (even /= 'EVEN' .OR. odd /= 'ODD') CALL fail('invalid parity labels')
    ELSE IF (INDEX(line,'LINES SAVED') == 1) THEN
       IF (INDEX(line,'EVEN') == 0 .OR. INDEX(line,'ODD') == 0) CALL fail('missing parity labels')
       READ(unit,'(A)',IOSTAT=ios) line
       IF (ios /= 0) CALL fail('missing level counts')
       READ(line,*,IOSTAT=ios) saved, positive, neven, nodd
       IF (ios /= 0) CALL fail('invalid second header line')
    ELSE
       IF (line(:5) /= elem) CALL fail('wrong species in header')
       READ(line,*,IOSTAT=ios) words, neven, even, nodd, odd
       IF (ios /= 0) CALL fail('invalid level counts')
       IF (even /= 'even' .OR. odd /= 'odd') CALL fail('invalid parity labels')
       DO
          READ(unit,'(A)',IOSTAT=ios) line
          IF (ios /= 0) CALL fail('missing ELEM header')
          IF (INDEX(line,'ELEM') == 1) EXIT
       END DO
    END IF

    ! The second table, if present, lists the same levels at higher precision.
    ! A ground level can occur anywhere within a table sorted by parity and J.
    IF (neven < 0 .OR. nodd < 0 .OR. neven+nodd < 1) CALL fail('invalid number of levels')
    n = neven + nodd
    ALLOCATE(table%ene(n), table%gtot(n))
    observed = 0
    DO l = 1, n
       READ(unit,'(A)',IOSTAT=ios) line
       IF (ios /= 0) CALL fail('incomplete first table', l)
       IF (line(:5) /= elem) CALL fail('wrong species', l)
       ! Kurucz also uses parity tags such as ORz and EPo.
       SELECT CASE(line(6:6))
       CASE ('E')
          observed = observed + 1
       CASE ('O')
          CONTINUE
       CASE DEFAULT
          CALL fail('invalid parity', l)
       END SELECT
       IF (j_first) THEN
          IF (line(9:12) == ' ' .OR. line(17:29) == ' ') CALL fail('missing J or energy', l)
          READ(line,'(8X,F4.1,4X,F13.3)',IOSTAT=ios) j, energy
       ELSE
          IF (line(14:24) == ' ' .OR. line(26:29) == ' ') CALL fail('missing energy or J', l)
          READ(line,'(13X,F11.3,1X,F4.1)',IOSTAT=ios) energy, j
       END IF
       IF (ios /= 0) CALL fail('cannot read energy and J', l)
       IF (.NOT.ieee_is_finite(energy) .OR. .NOT.ieee_is_finite(j)) CALL fail('nonfinite energy or J', l)
       IF (j < 0d0 .OR. 2*j /= ANINT(2*j)) CALL fail('invalid J', l)
       table%ene(l) = ABS(energy)
       table%gtot(l) = NINT(2*j) + 1
    END DO
    IF (observed /= neven .OR. n-observed /= nodd) CALL fail('even/odd counts disagree with header')
  END SUBROUTINE read_levels

  SUBROUTINE fail(message, level)
    CHARACTER(*), INTENT(IN) :: message
    INTEGER, OPTIONAL, INTENT(IN) :: level
    WRITE(error_unit,'(A)') TRIM(filename)//': '//message
    IF (PRESENT(level)) WRITE(error_unit,'(A,I0)') 'Level index: ', level
    ERROR STOP
  END SUBROUTINE fail

END PROGRAM convert_gfgam_h5
