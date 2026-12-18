
PROGRAM convert_FastChem

  USE ISO_FORTRAN_ENV
  USE thermodynamics_module
  USE HDF5
  USE H5LT
  USE const_module, ONLY : k_bol, amu
  
  IMPLICIT NONE

  INTEGER, PARAMETER :: imax = 4096
  ! FastChem writes five leading fields and 16-character species fields with tabs.
  CHARACTER(17*(imax+5)) :: linebuf, linebuf0
  CHARACTER*16 :: b(imax+1)
  CHARACTER*16, ALLOCATABLE :: species(:)
  INTEGER(INT32) :: i, i0, iostat, j, jmax, k, kmax, error
  INTEGER(INT32), ALLOCATABLE :: id(:)
  REAL(REAL64) :: x(imax), dummy
  REAL(REAL64), ALLOCATABLE :: n(:,:), pres(:), temp(:), rho(:)
  INTEGER(HID_T) :: file_id
  INTEGER(HSIZE_T), DIMENSION(1) :: dim1
  INTEGER(HSIZE_T), DIMENSION(2) :: dim2
  INTEGER(HID_T) :: filetype
  INTEGER(HID_T) :: data_id, space_id
  INTEGER(SIZE_T), PARAMETER :: sdim = 16
  CHARACTER(LEN=sdim), ALLOCATABLE, TARGET :: term(:)
  TYPE(C_PTR) :: f_ptr
  INTEGER(INT32) :: length, status
  CHARACTER(:), ALLOCATABLE :: filename
  CHARACTER(16) :: hcn_mode
  LOGICAL :: sum_hnc, with_thermo
  CHARACTER(4096) :: table, elements
  REAL(REAL64), ALLOCATABLE :: eint(:), cv(:), gamma1(:)
  INTRINSIC :: COMMAND_ARGUMENT_COUNT, GET_COMMAND_ARGUMENT

  with_thermo = COMMAND_ARGUMENT_COUNT()==4
  IF (with_thermo) THEN
     CALL GET_COMMAND_ARGUMENT(3,table)
     CALL GET_COMMAND_ARGUMENT(4,elements)
  ELSE IF (COMMAND_ARGUMENT_COUNT()/=2) THEN
     PRINT *, 'Usage: convert_FastChem <FastChem_output> <HCN|HCN+HNC> [thermo_file chemical_elements.dat]'
     PRINT *, '  HCN      use C1H1N1_1 (HCN) only       -- for HITRAN'
     PRINT *, '  HCN+HNC  use C1H1N1_1 (HCN) + C1H1N1_2 (HNC) -- for ExoMol'
     ERROR STOP
  END IF

  CALL GET_COMMAND_ARGUMENT(1, LENGTH=length, STATUS=status)
  ALLOCATE(CHARACTER(length) :: filename)
  CALL GET_COMMAND_ARGUMENT(1, filename)
  PRINT *, 'input file = ', filename

  CALL GET_COMMAND_ARGUMENT(2, hcn_mode)
  IF(TRIM(hcn_mode) == 'HCN') THEN
     sum_hnc = .FALSE.
     PRINT *, 'HCN mode: C1H1N1_1 (HCN) only -- for HITRAN'
  ELSE IF(TRIM(hcn_mode) == 'HCN+HNC') THEN
     sum_hnc = .TRUE.
     PRINT *, 'HCN+HNC mode: C1H1N1_1 (HCN) + C1H1N1_2 (HNC) -- for ExoMol'
  ELSE
     PRINT *, 'Usage: convert_FastChem <FastChem_output> <HCN|HCN+HNC> [thermo_file chemical_elements.dat]'
     PRINT *, '  HCN      use C1H1N1_1 (HCN) only       -- for HITRAN'
     PRINT *, '  HCN+HNC  use C1H1N1_1 (HCN) + C1H1N1_2 (HNC) -- for ExoMol'
     ERROR STOP
  END IF
  
  OPEN(1, FILE=filename, STATUS='OLD')
  READ(1,'(A)',ADVANCE='NO',IOSTAT=iostat) linebuf0
  IF (iostat/=iostat_eor) ERROR STOP 'FastChem header too long or unreadable'

  ! count # of layers
  jmax = 0
  DO
     READ(1,*,IOSTAT=iostat)
     IF(iostat /= 0) EXIT
     jmax = jmax + 1
  END DO

  IF (jmax==0 .OR. INDEX(linebuf0,'e-')==0) ERROR STOP 'Missing FastChem layers or electron column'
  linebuf = linebuf0(INDEX(linebuf0,"e-"):)

  ! count # of columns
  i0 = 1
  DO
     READ(linebuf,*,IOSTAT=iostat) (b(i), i = 1, i0)
     IF(iostat == iostat_end) EXIT
     IF(iostat /= 0) ERROR STOP 'Invalid FastChem header'
     IF(i0>imax) ERROR STOP 'Too many FastChem columns'
     i0 = i0 + 1
  END DO
  i0 = i0 - 1

  IF (with_thermo) THEN
     CALL load_thermo(b(:i0),table,elements)
     ALLOCATE(eint(jmax),cv(jmax),gamma1(jmax))
  END IF

  ! read OPAC id list
  OPEN(2, FILE='list_id_FastChem.txt', STATUS='OLD')
  kmax = 0
  DO
     READ(2,*,IOSTAT=iostat)
     IF(iostat /= 0) EXIT
     kmax = kmax + 1
  END DO
  kmax = kmax - 1
  REWIND(2)
  ALLOCATE(species(kmax), id(kmax))
  k = 0
  DO i = 1, kmax
     READ(2,*) species(i), id(i)
     IF(.NOT. sum_hnc .AND. TRIM(species(i)) == 'C1H1N1_2') CYCLE
     k = k + 1
     species(k) = species(i)
     id(k) = id(i)
  END DO
  kmax = k
  CLOSE(2)

  ! fill output arrays
#define NUMBER_SPECIES_ARRAY 11000  
  ALLOCATE(pres(jmax), temp(jmax), rho(jmax), n(NUMBER_SPECIES_ARRAY,jmax), term(NUMBER_SPECIES_ARRAY))
  term(:) = ""
  term(1) = "total"
  DO k = 1, kmax
     term(id(k)) = species(k)
  END DO
  n = 0d0
  REWIND(1)
  READ(1,*)
  DO j = 1, jmax
     print *, 'layer: ', j
     READ(1,*) pres(j), temp(j), dummy, n(1,j), rho(j), (x(i), i = 1, i0)
#define BAR (1e6)     
     pres(j) = pres(j) * BAR
     IF (with_thermo) THEN
#ifdef MIXING_RATIO_INSTEAD_OF_NUMBER_DENSITY
        ERROR STOP 'Thermodynamics requires ND output'
#endif
        CALL equilibrium_eos(temp(j),x(:i0),rho(j),eint(j),cv(j),gamma1(j))
     ELSE
        rho(j) = (amu * rho(j)) * n(1,j)
     END IF
     DO k = 1, kmax
        DO i = 1, i0
           IF(TRIM(b(i)) == TRIM(species(k))) THEN
#ifdef MIXING_RATIO_INSTEAD_OF_NUMBER_DENSITY
              n(id(k),j) = n(id(k),j) + x(i) * x(4)
#else
              n(id(k),j) = n(id(k),j) + x(i)
!              print *, k, i, b(i), species(k), n(id(k),j), temp(j), pres(j)
#endif              
           END IF
        END DO
     END DO
  END DO

  CLOSE(1)

  ! hdf5 output
  CALL h5open_f(error)
  CALL h5Fcreate_f(filename(INDEX(filename,'/',.TRUE.)+1:INDEX(filename,'.',.TRUE.))//'h5', &
       H5F_ACC_EXCL_F, file_id, error)
  IF (error/=0) ERROR STOP 'Cannot create new EOS file; check output path and existing files'
  dim1 = [1]
  CALL h5LTmake_dataset_f(file_id, 'n_layer', 1, dim1, H5T_STD_I32LE, jmax, error)
  CALL h5LTmake_dataset_f(file_id, 'n_species', 1, dim1, H5T_STD_I32LE, NUMBER_SPECIES_ARRAY, error)
  dim1 = [jmax]
  CALL h5LTmake_dataset_f(file_id, 'temp', 1, dim1, H5T_IEEE_F64LE, temp, error)
  CALL h5LTmake_dataset_f(file_id, 'pres', 1, dim1, H5T_IEEE_F64LE, pres, error)
  CALL h5LTmake_dataset_f(file_id, 'rho' , 1, dim1, H5T_IEEE_F64LE, rho , error)
  IF (error/=0) ERROR STOP 'Cannot write rho'
  IF (with_thermo) THEN
     CALL h5LTmake_dataset_f(file_id, 'eint', 1, dim1, H5T_IEEE_F64LE, eint, error)
     IF (error/=0) ERROR STOP 'Cannot write eint'
     CALL h5LTmake_dataset_f(file_id, 'cv', 1, dim1, H5T_IEEE_F64LE, cv, error)
     IF (error/=0) ERROR STOP 'Cannot write cv'
     CALL h5LTmake_dataset_f(file_id, 'gamma1', 1, dim1, H5T_IEEE_F64LE, gamma1, error)
     IF (error/=0) ERROR STOP 'Cannot write gamma1'
  END IF
  dim2 = [NUMBER_SPECIES_ARRAY,jmax]
  CALL h5LTmake_dataset_f(file_id, 'ndens', 2, dim2, H5T_IEEE_F64LE, n, error)

  dim1 = [NUMBER_SPECIES_ARRAY]
  CALL H5Tcopy_f(H5T_FORTRAN_S1, filetype, error)
  CALL H5Tset_size_f(filetype, sdim, error)
  CALL h5screate_simple_f(1, dim1, space_id, error)
  CALL h5dcreate_f(file_id, 'species', filetype, space_id, data_id, error)
  f_ptr = C_LOC(term(1)(1:1))
  CALL H5Dwrite_f(data_id, filetype, f_ptr, error);
  CALL h5Dclose_f(data_id, error)
  CALL h5Sclose_f(space_id, error)
  CALL H5Tclose_f(filetype, error)
  
  CALL h5Fclose_f(file_id, error)
  CALL h5close_f(error)
    
  DEALLOCATE(pres, temp, rho, n, species, id)

  STOP

END PROGRAM convert_FastChem
