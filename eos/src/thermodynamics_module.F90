! Ideal gas in chemical equilibrium. The first FastChem component is e-.
MODULE thermodynamics_module
  USE iso_fortran_env, ONLY: dp => real64, error_unit, iostat_end
  USE ieee_arithmetic, ONLY: ieee_is_finite
  USE const_module, ONLY: amu
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: load_thermo, equilibrium_eos
  REAL(dp), PARAMETER :: kb = 1.3806504e-16_dp ! FastChem CONST_K, erg/K
  REAL(dp), ALLOCATABLE :: grid(:), u(:,:), heat(:,:), a(:,:), mass(:)
CONTAINS
  INTEGER FUNCTION locate(label,names)
    CHARACTER(*), INTENT(IN) :: label,names(:)
    INTEGER :: j
    locate=0
    DO j=1,SIZE(names)
       IF (label==names(j)) THEN
          IF (locate/=0) ERROR STOP 'Duplicate FastChem column'
          locate=j
       END IF
    END DO
  END FUNCTION

  SUBROUTINE load_thermo(names,table,elements)
    CHARACTER(*), INTENT(IN) :: names(:),table,elements
    INTEGER :: ns,nt,nb,f,i,j,k,ios,n
    REAL(dp) :: m
    CHARACTER(64) :: label,mode,word
    CHARACTER(1024) :: line
    CHARACTER(1024), ALLOCATABLE :: composition(:)
    LOGICAL, ALLOCATABLE :: basis(:),relative(:),seen(:)
    ns=SIZE(names)
    IF (names(1)/='e-') ERROR STOP 'Expected FastChem electron column first'
    OPEN(NEWUNIT=f,FILE=table,STATUS='old',ACTION='read')
    READ(f,*) label,nt
    IF (label/='OPTAB1' .OR. nt<2) ERROR STOP 'Invalid thermodynamics table'
    ALLOCATE(grid(nt),u(ns,nt),heat(ns,nt),basis(ns),relative(ns),seen(ns),composition(ns))
    READ(f,*) grid
    IF (.NOT.ALL(ieee_is_finite(grid)) .OR. grid(1)<=0 .OR. ANY(grid(2:)<=grid(:nt-1))) ERROR STOP 'Invalid T grid'
    seen=.FALSE.
    DO
       READ(f,*,IOSTAT=ios) label,mode
       IF (ios==iostat_end) EXIT
       IF (ios/=0) ERROR STOP 'Cannot read thermal data header'
       IF (mode/='basis' .AND. mode/='relative' .AND. mode/='absolute') ERROR STOP 'Invalid thermal data mode'
       IF (mode/='basis') READ(f,'(A)') line
       i=locate(label,names)
       IF (i==0) THEN
          ! The input catalog also contains species outside the chosen mixture.
          READ(f,*)
          READ(f,*)
          CYCLE
       END IF
       IF (seen(i)) ERROR STOP 'Duplicate thermal data'
       seen(i)=.TRUE.
       basis(i)=mode=='basis'
       relative(i)=mode=='relative'
       IF (.NOT.basis(i)) composition(i)=line
       READ(f,*) u(i,:)
       READ(f,*) heat(i,:)
    END DO
    CLOSE(f)
    DO i=1,ns
       IF (.NOT.seen(i)) THEN
          WRITE(error_unit,*) 'Missing thermal data for ',names(i)
          ERROR STOP
       END IF
    END DO
    nb=COUNT(basis)
    IF (nb<2 .OR. .NOT.ALL(basis(:nb))) ERROR STOP 'Expected e- and neutral atoms first'
    ALLOCATE(a(nb,ns),mass(nb))
    mass=0
    OPEN(NEWUNIT=f,FILE=elements,STATUS='old',ACTION='read')
    DO
       READ(f,'(A)',IOSTAT=ios) line
       IF (ios==iostat_end) EXIT
       IF (ios/=0) ERROR STOP 'Cannot read element file'
       line=ADJUSTL(line)
       IF (line=='' .OR. line(1:1)=='#') CYCLE
       READ(line,*) label,word,m
       i=locate(label,names(:nb))
       IF (i<=1) CYCLE
       IF (mass(i)/=0 .OR. .NOT.ieee_is_finite(m) .OR. m<=0) ERROR STOP 'Invalid element mass'
       mass(i)=m*amu
    END DO
    CLOSE(f)
    IF (ANY(mass(2:)<=0)) ERROR STOP 'Missing FastChem element mass'
    a=0
    DO i=1,nb
       a(i,i)=1
    END DO
    DO i=nb+1,ns
       line=ADJUSTL(composition(i))
       DO WHILE (LEN_TRIM(line)>0)
          READ(line,*) label,n
          j=locate(label,names(:nb))
          IF (j==0) ERROR STOP 'Unknown element in stoichiometry'
          IF (a(j,i)/=0 .OR. n==0 .OR. (j>1 .AND. n<0)) ERROR STOP 'Invalid stoichiometry'
          a(j,i)=n
          DO k=1,2
             line=ADJUSTL(line(INDEX(line,' ')+1:))
          END DO
       END DO
       IF (SUM(a(2:,i))<=0) ERROR STOP 'Empty stoichiometry'
       IF (relative(i)) THEN
          ! Convert derivatives of pressure K to single-particle u/kT and cv/k.
          u(i,:)=u(i,:)+MATMUL(a(:,i),u(:nb,:))+SUM(a(:,i))-1
          heat(i,:)=heat(i,:)+MATMUL(a(:,i),heat(:nb,:))+SUM(a(:,i))-1
       END IF
    END DO
    IF (.NOT.ALL(ieee_is_finite(u)) .OR. .NOT.ALL(ieee_is_finite(heat))) ERROR STOP 'Nonfinite thermal data'
  END SUBROUTINE

  SUBROUTINE equilibrium_eos(t,density,rho,e,cv,gamma1)
    REAL(dp), INTENT(IN) :: t,density(:)
    REAL(dp), INTENT(OUT) :: rho,e,cv,gamma1
    INTEGER :: i,j,nb,info
    REAL(dp) :: mat(SIZE(a,1),SIZE(a,1)),rhs(SIZE(a,1),2),scale(SIZE(a,1))
    REAL(dp) :: x(SIZE(density)),dt(SIZE(density)),dr(SIZE(density)),ct,cr,gas,rg
    EXTERNAL dposv
    IF (ANY(density<0) .OR. .NOT.ALL(ieee_is_finite(density))) ERROR STOP 'Invalid number density'
    gas=SUM(density)
    IF (gas<=0 .OR. .NOT.ieee_is_finite(t)) ERROR STOP 'Invalid EOS input'
    i=MINLOC(ABS(grid-t),DIM=1)
    IF (ABS(grid(i)-t)>1.e-10_dp*t) ERROR STOP 'Temperature not on prep_FastChem grid'
    nb=SIZE(a,1)
    x=density/gas
    ! Total mass of conserved neutral elements, independent of ionization.
    rho=DOT_PRODUCT(mass,MATMUL(a,density))
    IF (rho<=0) ERROR STOP 'Invalid conserved mass'
    rg=kb*gas/rho
    ! Differentiate charge and element constraints with respect to ln T and ln rho.
    DO j=1,nb
       mat(:,j)=MATMUL(a,x*a(j,:))
       IF (mat(j,j)<=0) ERROR STOP 'Singular composition constraints'
       scale(j)=SQRT(mat(j,j))
    END DO
    rhs(:,1)=-MATMUL(a,x*u(:,i))
    rhs(:,2)=MATMUL(a,x)
    rhs(1,2)=0
    DO j=1,nb
       mat(:,j)=mat(:,j)/scale/scale(j)
    END DO
    rhs=rhs/SPREAD(scale,2,2)
    CALL dposv('L',nb,2,mat,nb,rhs,nb,info)
    IF (info/=0) ERROR STOP 'Equilibrium derivative solve failed'
    dt=u(:,i)+MATMUL(rhs(:,1)/scale,a)
    dr=MATMUL(rhs(:,2)/scale,a)
    ct=1+DOT_PRODUCT(x,dt)
    cr=DOT_PRODUCT(x,dr)
    e=rg*t*DOT_PRODUCT(x,u(:,i))
    cv=rg*DOT_PRODUCT(x,heat(:,i)+dt*u(:,i))
    IF (cv<=0) ERROR STOP 'Nonpositive equilibrium heat capacity'
    gamma1=cr+rg*ct**2/cv
    IF (.NOT.ALL(ieee_is_finite([rho,e,cv,gamma1])) .OR. gamma1<=0) ERROR STOP 'Invalid EOS result'
  END SUBROUTINE
END MODULE
