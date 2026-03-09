C***********************************************************************
C
C
C    MA41_NEW VERSION 1
C    This Version generated on October 30th 2000
C
C     COPYRIGHT P. R. Amestoy( ENSEEIHT ), I. S. Duff( CERFACS/RAL ),
C               and C. Puglisi 
C
C
C************************************************************************

C      ------------------------------------------------------------
C      DATE Aug. 2000 COPYRIGHT (C) ENSEEIHT-IRIT and HARWELL-RAL
C      -----------------------------------------------------------
CCCCC COPYRIGHT (c) 2000  CNRS and CLRC all rights reserved.
CCCCC PACKAGE MA41_NEW
CCCCC AUTHORS P.R Amestoy (amestoy@enseeiht.fr) and
CCCCC         Iain Duff (i.duff@rl.ac.uk) and
CCCCC         Chiara Puglisi (puglisi@enseeiht.fr)
CCCCC
CCCCC LAST UPDATE 01/8/2000
CCCCC  Unsymmetrized multifrontal code based on the work of :
C        P.R. Amestoy and C. Puglisi [2000], 
C        An unsymmetrized multifrontal {LU} factorization,
C        ENSEEIHT-IRIT RT/APO/00/3 also LBNL report-46474
C
CCCCC
C *** Conditions on external use ***
C
C The user shall acknowledge the contribution of this
C package in any publication of material dependent upon the use of
C the package. The user shall use reasonable endeavours to notify
C the authors of the package of this publication.
C
C The user can modify this code but, at no time
C shall the right or title to all or any part of this package pass
C to the user. The user shall make available free of charge
C to the authors for any purpose all information relating to any
C alteration or addition made to this package for the purposes of
C extending the capabilities or enhancing the performance of this
C package.
C
C The user shall not pass this code directly to a third party without the
C express prior consent of the authors.  Users wanting to licence their
C own copy of these routines should send email to hsl@aeat.co.uk
C
C None of the comments from the Copyright notice up to and including this
C one shall be removed or altered in any way.
C**********************************************************************
       SUBROUTINE MA41AD (JOB, N, NRHS, NE, IRN, JCN, ASPK, 
     *   RHS, LRHS, COLSCA, ROWSCA, KEEP, IS, MAXIS,
     *   S, MAXS, CNTL, ICNTL, INFO, RINFO)
C
C  =======
C  Purpose
C  =======
C
C  TO SOLVE a SPARSE UNSYMMETRIC SYSTEM OF LINEAR EQUATIONS.
C  GIVEN AN UNSYMMETRIC SPARSE MATRIX A AND AN N-VECTOR B, THIS
C  SUBROUTINE SOLVES THE SYSTEM A x = b or ATRANSPOSE x = b
C  The method used is a parallel direct method
C  based on a sparse multifrontal variant
C  of Gaussian elimination. An initial ordering for the pivotal sequence
C  is chosen using the pattern of the matrix {A} + {A SUP T} and is
C  later modified for reasons of numerical stability.  Thus this code
C  performs best on matrices whose pattern is symmetric, or nearly so.
C  For symmetric sparse matrices or for very unsymmetric and
C  very sparse matrices, other software might be more appropriate
C  (for example MA47 and MA48).
C   
C  There is a version of the code for uniprocessors which is in
C  Fortran 77.  The parallel versions are machine dependent but only
C  require simple features like starting parallel tasks and locks.
C  In principle, we can easily supply a code for any shared memory 
C  parallel
C  machine but the only two platforms on which this has been tested
C  extensively are the cray Y-MP and the alliant FX/80.
C
C============================================
C Argument lists and calling sequences
C============================================
C
C There are only two entries:
C
C (a) MA41I/ID sets default values for the components of the
C   arrays that hold control parameters.
C   Normally the user will call MA41I/ID prior to any other call
C   of the package. If non-default values for any
C   of the control parameters are required, they should be set 
C   immediately after the call to MA41I/ID.
C
C (b) A Fortran driver subroutine MA41A/AD has been designed as a user
C   friendly interface to
C   the multifrontal code. This driver, in addition to providing the 
C   normal functionality of a sparse solver, incorporates some
C   pre- and post-processing.
C   This driver enables the user to preprocess the matrix to obtain a 
C   maximum
C   transversal so that the permuted matrix has a zero-free diagonal,
C   to perform prescaling
C   of the original matrix (a choice of scaling strategies is provided),
C   to use iterative refinement to improve the solution,
C   and finally to perform error analysis.
C 
C The driver routine MA41A/AD offers similar functionalities to other 
C sparse direct solvers, depending on the value of one of 
C its parameters (JOB).  These are:
C
C (i) JOB = 1 accepts the pattern of <A and chooses pivots
C from the diagonal using a selection criterion to
C preserve sparsity.  It uses the pattern of {<A _+_ <A SUP T}
C but ignores numerical values. It subsequently constructs subsidiary
C information for the actual factorization by a call with JOB_=_2.  
C An option exists for the user to
C input the pivot sequence, in which case only the necessary
C information for a JOB = 2 entry will be generated.  We call the JOB=1
C entry, the analysis phase.
C
C (ii) JOB = 2 factorizes a matrix <A using the information
C from a previous call with JOB = 1. The actual pivot sequence
C used may differ slightly from that of this earlier call if <A is not
C diagonally dominant.
C
C (iii) JOB = 3 uses the factors generated by a JOB = 2 call to solve
C a system of equations {A x_=_b} or {ATRANSPOSE x _=_b}.
C
C A call with JOB=3 must be preceded by a call with JOB=2,
C which in turn must be preceded by a call with JOB=1.  Since
C the information passed from one call to the next is not
C corrupted by the second, several calls with JOB=2 for matrices
C with the same sparsity pattern but different values may follow
C a single call with JOB=1, and similarly several calls with JOB=3 
C can be used for different right-hand sides  <b.
C Other values for the parameter JOB can invoke combinations of these
C three basic operations.
C 
C  -- Modified version of the original MUPS software
C     P.R. Amestoy  (amestoy@enseeiht.fr)
C     ENSEEIHT (TOULOUSE)
C     and I.S. Duff (isd@letterbox.rl.ac.uk)
C     RAL (England) and CERFACS (TOULOUSE)
C  -- 
C
C********
C
C  ==========
C  Parameters
C  ==========
C
      INTEGER MAXS, JOB, N, NRHS, NE, LRHS, MAXIS
      INTEGER IS(MAXIS), IRN(NE), JCN(NE)
      INTEGER INFO(20), KEEP(50)
      DOUBLE PRECISION    ASPK(NE), RHS(LRHS,NRHS), 
     *        COLSCA(*), ROWSCA(*) 
      DOUBLE PRECISION    S(MAXS)
      DOUBLE PRECISION  RINFO(20)
C     Control parameters: see description in MA41ID 
      DOUBLE PRECISION  CNTL(10)
      INTEGER ICNTL(20)  
C
C  JOB is an INTEGER variable which must be set by the user to
C    characterize the factorization step.  Possible values of JOB
C    are given below
C
C     1   Analysis: Ordering and symbolic factorization steps.
C     2   Scaling and Numerical Factorization
C     3   Solve and Error analysis
C     4   Analysis followed by numerical factorization
C     5   Numerical factorization followed by Solving step
C     6   Analysis, Numerical factorization and Solve
C
C  N is an INTEGER variable which must be set by the user to the
C    order n of the matrix A.  It is not altered by the
C     subroutine.  
C     <Restriction: 0 < N <= {HUGE}/3, where {HUGE} is the largest
C     possible integer value, equivalent to that defined by 
C     Fortran 90 as HUGE(N).
C
C  NRHS is an INTEGER variable which must be set by the user to the
C    number of right hand sides to be solved.
C
C  NE is an INTEGER variable which must be set by the user to the
C    number of entries being input.  It is not altered by the
C    subroutine.
C    Restriction: NE > 0.
C
C  IRN and JCN  are INTEGER  arrays of length NE. 
C    IRN(k) and JCN(k), k=1..NE must be set on entry to hold 
C    the row and column indices respectively.
C    It is not altered by the subroutine except when 
C    ICNTL(6) >= 1 
C    (in which case only the column indices are modified).
C
C  ASPK is a real array of length NE. 
C     The user must set ASPK(k) to the value 
C     of the entry in row IRN(k) and column JCN(k) of the matrix.
C     It is not altered by the subroutine.
C
C  RHS is a real NXNRHS matrix with leading dimension LRHS.
C      LRHS must be >= N.
C      It is only accessed when JOB = 3, 5, or 6. On entry, RHS(i,j)
C     must hold the i-th component of the j-th right-hand side of the
C     equations being solved.
C     On exit, RHS(i,j) will hold the i-th component of the j-th
C     solution vector.  For other values of JOB, RHS is not accessed and
C     can be declared to have size one.
C
C LRHS is the leading dimension of the matrix RHS. LRHS>=1 if
C      JOB = 1, 2 and 4. LRHS>=N if JOB = 3, 5, or 6.
C
C COLSCA, ROWSCA C COLSCA, ROWSCA are real
C     arrays of length N that are used to hold
C     the values used to scale the columns and the rows
C     of the original matrix, respectively.
C     These arrays need to be set by the user
C     only if ICNTL(8) is set to -1. If ICNTL(8)=0,
C     COLSCA and ROWSCA are not accessed and
C     so can be declared to have size one.
C     For any other values of ICNTL(8),
C     the scaling arrays are computed before
C     numerical factorization.  The factors of the scaled matrix
C     diag(ROWSCA(i)) <A diag(COLSCA(i)) are computed.
C 
C KEEP is an an INTEGER array of length 24 that need not be 
C     set by the user.
C     It must not be changed since the call to MA41I/ID and
C     must be preserved between calls to MA41A/AD for the same matrix.
C     (see description in MA41I/ID)
C
C IS is an INTEGER array of length MAXIS.
C    It need not be set by the user unless
C    the ordering is provided by the user (ICNTL(7)=1). In this case,
C    IS(I), I=1, ... N holds the position of 
C    variable I in the pivot order.
C    Note that, even when the ordering is provided by the user,
C    the analysis
C    must be performed before numerical factorization.
C    IS must be preserved between calls to MA41A/AD.
C
C MAXIS is an INTEGER variable  that must be set by the user to the
C    size of the array IS.
C    If the ordering is provided by the user, ICNTL(7)=1, then
C    value of MAXIS to run the analysis phase is
C    "NE+12*N+1".
C    If the ordering is determined by the analysis phase, 
C    then the minimum
C    value of MAXIS to run the analysis phase is "2*NE+12*N+1".
C    For numerical factorization MAXIS must be greater than INFO(7)
C    as output from the analysis phase on the same matrix.
C    It is not altered by the subroutine.
C
C S is a real array of length MAXS.
C    It need not be set by the user but
C    must be preserved between successive calls to MA41A/AD.
C     
C MAXS is an  INTEGER variable  that must be set by the user to the
C    size of the working array S.  
C    It is not accessed in the analysis phase
C    (JOB=1).
C    After the analysis phase,
C    an indication of the minimum space required to run
C    the numerical factorization is available in INFO(8).
C    Increasing the value of
C    MAXS can improve the performance of the factorization phase 
C    in a multiprocessor environment.
C    It is not altered by the subroutine.
C    
C CNTL is a REAL/DOUBLE PRECISION array of length 10
C  that contains control parameters and must be set by the user. Default
C  values for the components may be set by a call to MA41I/ID. 
C  Details of the control parameters are given in MA41I/ID.
C
C ICNTL is an INTEGER array of length 10
C  that contains control parameters and must be set by the user. Default
C  values for the components may be set by a call to MA41I/ID. 
C  Details of the control parameters are given in MA41I/ID.
C
C INFO is an INTEGER array of length 14 that need not be set by the
C  user.  On return from MA41A/AD, a value of zero for INFO(1)
C  indicates that the subroutine has performed successfully. 
C  Details of the control parameters are given in MA41I/ID.
 
C RINFO is a REAL/DOUBLE PRECISION  array of length 20 
C  that need not be set by the
C  user.  This array supplies information on the execution of MA41A/AD.
C  Details of the control parameters are given in MA41I/ID.
C
C
C   ====================
C      .. Error Return ..
C   ====================
C
C  A successful return from MA41F/FD, MA41B/BD, MA41C/BD, 
C  MA41A/AD is indicated by a value of INFO(1) equal to zero.
C  Possible nonzero values for INFO(1) are given below.
C  Negative values of INFO(1) correspond to
C  error message whereas positive values correspond to
C  warning messages. 
C  A negative value of INFO(1) is associated with
C  an error message which will be output on unit ICNTL(1).
C
C -1 Value of N is out-of-range.  Value given is held in INFO(2).
C -2 Value of NE is out-of-range.  Value given is held in INFO(2).
C -3 JOB has a wrong value or analysis was not performed
C      prior to the factorization.  Value given is held in INFO(2).
C -4 Error in permutation array when ICNTL(7)=1.
C -5 Not enough space to preprocess the input matrix. MAXS must be
C    increased to at least INFO(2).
C -6 The matrix is structurally singular.
C -7 Error return from analysis. MAXIS is
C    too small to run the analysis and must be increased.
C    INFO(2) holds the minimum size of the corresponding working array
C    to perform analysis.
C -8 Error return from numerical factorization.
C    MAXIS is too small and must be increased to at least INFO(2).
C -9 Error return from numerical factorization.
C    MAXS is too small and must be increased to at least INFO(2).
C -10 The matrix is numerically singular.
C    INFO(2) holds an estimate of the rank of the matrix.
C -11 Error return from solve phase. 
C    MAXS is too small and must be increased to at least INFO(2).
C -12 Error return from postprocessing of the solution phase. 
C    MAXS is too small and must be increased to at least INFO(2).
C -13 Value of NRHS is out-of-range.  Value given is held in INFO(2).
C -14 Value of LRHS is out-of-range.  Value given is held in INFO(2).
C
C A positive value of INFO(1) is associated with a warning message 
C which * will be output on unit ICNTL(2).
C
C +1 Index in IRN or JCN out-of-range. 
C    Action taken by subroutine is to ignore any such entries
C    and continue. INFO(2) is set to the number of faulty entries.
C    Details of the first ten are printed on unit ICNTL(2).
C +2 During error analysis the max-norm of the
C    computed solution was found to be zero.
C +4 Real working array used during numerical factorization
C    might be increased to at least INFO(2) to
C    improve performance in a parallel environment.
C +8 Warning return from the iterative refinement routine.
C    More than ICNTL(9) iterations are required.
C +x where x =3,5,6,7,9,10,11,12,13,14,15 are combinations of
C    the above warnings corresponding to summing the constituent 
C    warnings.
C
C
C      .. Local variables ..
C
      INTEGER MP
      LOGICAL LANAL, LFACTO, LSOLVE, PROK
C
C     .. External Subroutines ..
C
      EXTERNAL MA41ED 
C
C We initialize the error FLAGS, INFO(1) and INFO(2).
C
       INFO(1) = 0
       INFO(2) = 0
       MP      = ICNTL(2)
       PROK    = ((MP.GE.0).AND.(ICNTL(4).GE.3))
C
C Check N, NE, NRHS and JOB
C
      IF ((N.LE.0).OR.((N+N+N)/3.NE.N)) GO TO 300
      IF (NE.LE.0)                      GO TO 350
      IF (NRHS.LE.0)                    GO TO 352
      IF ((JOB.LT.1).OR.(JOB.GT.6))      GO TO 400
C
C LANAL indicates if analysis must be performed
C LFACTO indicates if factorization must be performed
C LSOLVE indicates if solution must be performed
      LANAL  = .FALSE.
      LFACTO = .FALSE.
      LSOLVE = .FALSE.
      IF ((JOB.EQ.1).OR.(JOB.EQ.4).OR.
     *    (JOB.EQ.6))               LANAL  = .TRUE.
      IF ((JOB.EQ.2).OR.(JOB.EQ.4).OR.
     *    (JOB.EQ.5).OR.(JOB.EQ.6)) LFACTO = .TRUE.
      IF ((JOB.EQ.3).OR.(JOB.EQ.5).OR.
     *    (JOB.EQ.6))               LSOLVE = .TRUE.
C
C Check LRHS.
      IF ((LRHS.LE.0).OR.((LRHS.LT.N).AND. LSOLVE)) GO TO 353
C
C********
C MaxTrans-Analysis, Scale-factorize, and Solve-IR-Error_Anal
C (depending on the value of JOB)
C********
        IF (PROK) WRITE(MP,99996) JOB,N,NE,MAXIS,MAXS
        CALL MA41ED(N,NRHS,NE,IRN,JCN,ASPK,IS,MAXIS,
     *   S,MAXS,RHS,LRHS,COLSCA,ROWSCA,
     *   LANAL,LFACTO,LSOLVE,CNTL,ICNTL, 
     *   INFO,RINFO,KEEP)
        IF (INFO(1).LT.0) GO TO 499
        GO TO 500
C
C=================
C ERROR section
C=================
  300  INFO(1) = -1
       INFO(2) = N
       GO TO 499
  350  INFO(1) = -2
       INFO(2) = NE
       GO TO 499
  352  INFO(1) = -14
       INFO(2) = NRHS
       GO TO 499
  353  INFO(1) = -15
       INFO(2) = LRHS
       GO TO 499
  400  INFO(1) = -3
       INFO(2) = JOB
  499  PROK  = ((ICNTL(1).GE.0).AND.(ICNTL(4).GE.1))
C      Print error message if PROK
       IF (PROK) WRITE (ICNTL(1),99995) INFO(1)
       IF (PROK) WRITE (ICNTL(1),99994) INFO(2)
C
500   RETURN
C
99996 FORMAT (/'Entering driver (MA41AD) with ...........'/
     * '   JOB       N         NE       MAXIS          MAXS'/,
     * 4X, I2, I8, I11, I12, I14)
99995 FORMAT (/'** Error return ** from MA41AD   INFO(1)=', I3)
99994 FORMAT ('INFO(2)=', I10)
      END
C      ------------------------------------------------------------
C      DATE Aug. 2000 COPYRIGHT (C) ENSEEIHT-IRIT and HARWELL-RAL
C      -----------------------------------------------------------
CCCCC COPYRIGHT (c) 2000  CNRS and CLRC all rights reserved.
CCCCC PACKAGE MA41_NEW
CCCCC AUTHORS P.R Amestoy (amestoy@enseeiht.fr) and
CCCCC         Iain Duff (i.duff@rl.ac.uk) and
CCCCC         Chiara Puglisi (puglisi@enseeiht.fr)
CCCCC LAST UPDATE 01/8/2000
CCCCC  Unsymmetrized multifrontal code based on the work of :
C        P.R. Amestoy and C. Puglisi [2000],
C        An unsymmetrized multifrontal {LU} factorization,
C        ENSEEIHT-IRIT RT/APO/00/3 also LBNL report-46474
CCCCC
C *** Conditions on external use ***
C
C The user shall acknowledge the contribution of this
C package in any publication of material dependent upon the use of
C the package. The user shall use reasonable endeavours to notify
C the authors of the package of this publication.
C
C The user can modify this code but, at no time
C shall the right or title to all or any part of this package pass
C to the user. The user shall make available free of charge
C to the authors for any purpose all information relating to any
C alteration or addition made to this package for the purposes of
C extending the capabilities or enhancing the performance of this
C package.
C
C The user shall not pass this code directly to a third party without the
C express prior consent of the authors.  Users wanting to licence their
C own copy of these routines should send email to hsl@aeat.co.uk
C
C None of the comments from the Copyright notice up to and including this
C one shall be removed or altered in any way.
C**********************************************************************
      SUBROUTINE MA41BD(N, NZ, NSTEPS, IRN, ICN, ASPK,
     * A, LA, IW, LIW, IKEEP,NFSIZ, FILS, FRERE, PTRAR, PTRIST,
     * PTLUST, IW1, NPROCS, IW2, IW3, LIW3, LSCAL,COLSCA, ROWSCA, 
     * IPTA, CNTL, ICNTL, INFO, RINFO, KEEP)
C
C Purpose
C =======
C
C
C THIS SUBROUTINE COMPUTES THE FACTORIZATION OF THE MATRIX INPUT IN
C     A/IW,IRN,ICN USING INFORMATION (IN IKEEP) FROM MA41F/FD.
C
      INTEGER NBUD
      PARAMETER (NBUD=29)
      INTEGER N,NZ,NSTEPS,LA,LIW,LIW3,NPROCS
      DOUBLE PRECISION A(LA),ASPK(NZ)
      DOUBLE PRECISION ROWSCA(*),COLSCA(*)
      DOUBLE PRECISION  RINFO(20)
      LOGICAL LSCAL
C
C     Control parameters: see description in MA41I/ID
      DOUBLE PRECISION  CNTL(10)
      INTEGER ICNTL(20), IPTA(NBUD)
      INTEGER   INFO(20), KEEP(50)
      INTEGER   IRN(NZ), ICN(NZ), IW(LIW), IKEEP(N,3), FILS(N),
     *          FRERE(N), NFSIZ(N)
      INTEGER   PTRAR(N,4), PTRIST(N), PTLUST(NSTEPS)
      INTEGER   IW1(4*N), IW2(N,NPROCS), IW3(LIW3)
C
C Parameters
C ==========
C
C N is an INTEGER variable which must be set by the user to the
C    order {n} of the matrix A. It must be unchanged since the
C    last call to MA41F/FD and is not altered by the
C    subroutine.  Restriction: N >= 1
C
C NZ is an INTEGER variable which must be set by the user to the
C    number of    entries in the matrix A.  It is not altered by
C    the subroutine.  Restriction: NZ > 0.
C
C NSTEPS is an INTEGER variable which must be set by the user to the
C    number of nodes in the tree
C
C IRN and ICN are INTEGER  arrays of length NZ, see the
C    next argument description.
C    They are not altered by the subroutine.
C
C ASPK is a real array of length NZ.
C   It is not altered by the subroutine.
C   
C    The arguments IRN, ICN and ASPK must be set by the
C    user to hold the entries of the matrix.
C    A nonzero entry {aspk SUB ij} is
C    held as ASPK(k) = aspk_ij, IRN(k) = i, ICN(k)= j}.
C    Multiple entries are summed and any with IRN(k) or ICN(k) 
C    out-of-range are ignored.
C   
C A is a real
C      array of length LA. It need not
C      be set by the user. On exit, entries 1 to INFO(9) of A hold
C      the real part of the factors and should be passed unchanged to
C      MA41C/CD.
C
C LA is an INTEGER variable that must be set by the user to
C      the size of array A.
C      LA must be at least greater than KEEP(30).
C      It should be passed unchanged to MA41C/CD.
C
C IW is an INTEGER array of length LIW. It need not
C      be set by the user. On exit, entries 1 to INFO(10) of IW hold
C      the integer part of the factors and should be passed unchanged to
C      MA41C/CD.
C
C LIW is an INTEGER variable that must be set by the user to
C      the size of array IW.
C      LIW must be at least as great as KEEP(15).
C      It should be passed unchanged to MA41C/CD.
C
C IKEEP is an INTEGER  array of length 3"*"N which must be
C       passed unchanged since the last call to MA41F/FD.  It is not
C       altered by MA41B/BD.
C      
C NFSIZ, FILS, and FRERE
C       are INTEGER  arrays of length N which
C       must be passed unchanged since the last call to MA41F/FD.
C       They are not altered by MA41B/BD.
C      
C PTRAR is an INTEGER  array
C         of length 4"*"N which
C         must be passed unchanged since the last call to MA41F/FD.
C
C PTRIST  is an INTEGER  array of length N that need not be 
C    set on entry.
C    PTRIST(INODE) is set to the position of the indices describing
C    the frontal matrix of node INODE. It must be passed unchanged to 
C    subroutine  MA41C/CD
C      
C PTLUST  is an INTEGER  array of length NSTEPS that need 
C    not be set on entry.
C    PTLUST(ISTEP) is set to the position of the indices describing
C    the frontal matrix factorize at step ISTEP. 
C    It must be passed unchanged to subroutine  MA41C/CD
C      
C IW1 is an INTEGER  array
C         of length 4"*"N used as workspace by MA41B/BD.
C      
C NPROCS is an INTEGER which must be set by the user
C        to the maximum number of parallel processes that will 
C        be activated during numerical factorization.
C        It is not altered by the subroutine. *n
C        <Restriction> NPROCS {GE} 1.
C      
C IW2 is an INTEGER  array of length N"*"NPROCS used
C         as workspace by MA41B/BD.
C      
C IW3 is an INTEGER  array of length N"+"KEEP(28)+1 ( {LE} 2"*"N"+"1 )
C      used as workspace by MA41B/BD.
C      
C LSCAL  is a LOGICAL variable that is true when scaling 
C      must be performed.
C      
C COLSCA and ROWSCA are real 
C      arrays of length N. If NOT LSCAL
C      then they are never used and
C      can be declared as real
C      arrays of size one.
C      If LSCAL then  COLSCA and ROWSCA must hold on entry
C      the values used to scale respectively the columns  and
C      the rows of the original matrix.
C      Let us denote by <Drow> the diagonal matrix such that
C      { drow SUB i,i _ = _ ROWSCA(i)} 
C      and by <Dcol> the diagonal matrix such that
C      { dcol SUB i,i _ = _ COLSCA(i)}.
C      We then compute the factors of the scaled matrix
C        aij(scale) = ROWSCA(i)*aij*COLSCA(j)
C        This is done when putting the original matrix in arrowhead.
C      Note that the scaling arrays
C      might be modified by the user each time the matrix
C      changes numerically.
C      
C IPTA is an INTEGER array of size NBUD that need not be set on entry.
C      It is used to manage the active area 
C      (buddy system and fixed block)
C RINFO is a REAL/DOUBLE PRECISION array of
C         length 20 which need not be set by the user. 
C         It must be passed unchanged
C         to MA41C/CD.
C         We describe below the components of this array modified
C         in the subroutine.
C         
C    ______(2)  Number of floating point operations involved
C         during the assembly process
C         
C    ______(3)  Number of floating point operations involved
C         during the elimination process
C         
C    ______(4)  CPU time for factorization (in seconds)
C         
C    ______(5) Elapsed time for factorization (in seconds)
C         
C CNTL is a REAL/DOUBLE PRECISION array of length 10
C            that contains control parameters and must be set 
C            by the user. 
C            Default values for the components may be set by a call 
C            to MA41I/ID. Details
C            of the control parameters are given in MA41I/ID
C         
C ICNTL is an INTEGER array of length 11
C            that contains control parameters and must be set 
C            by the user. 
C            Default values for the components may be set by a call 
C            to MA41I/ID. Details
C            of the control parameters are given in MA41I/ID
C         
C
C      .. Error Return ..
C         ============
C
C  A successful return from MA41F/FD, MA41B/BD, MA41C/CD,
C  MA41A/AD is indicated by a value of INFO(1) positive.
C  Possible nonzero values for INFO(1) are described in the
C  header of MA41A/AD.
C  Negative values of INFO(1) correspond to
C  error message whereas positive values correspond to
C  warning messages. A negative value of INFO(1) is associated with
C  an error message which will be output on unit ICNTL(1).
C
C
C
C       .. Local variables ..
C          ===============
C
      DOUBLE PRECISION UULOC 
      INTEGER MPRINT, LP, MP, LDIAG
      INTEGER NSTK,PTRAST,TLKJ, PERMW,
     *        KZ,K,I,KBLK,IPOS,IBLK,NCOLS,NROW,LPOOL
      INTEGER NPIV,IAPOS,JJ,J1,J2,LEN,IPIV,IROW,
     *        NIRBDU
C     NIRBDU is set to the space reserved to store the integer part of
C            the factors.
      LOGICAL PROK
C LPOOL is set to KEEP(28) + 1, and will be used to
C     determine the maximum size of the pool of tasks used
C     during parallel numerical factorization.
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO = 0.0D0)
      INTEGER IDES
      PARAMETER (IDES = 6)
C
C External Subroutines
C ====================
C
      EXTERNAL MA41HD, MA41ZD 
C
C  This has been checked in MA41E/ED
C   LIW must be greater than KEEP(15)
C   LA must be greater than KEEP(30)
C   NPROCS > 0.
C
C     IF (LIW.LT.KEEP(15)) GO TO 85
C     IF (LA.LT.KEEP(30))  GO TO 95
C     IF (NZ.LE.0) GO TO 30
C     NPROCS must be > 0 on entry       
C
C
C initialisation of error and control variables
C                and variables used for statistics
      KEEP(17)= 0
      KEEP(22)= 0
      INFO(11)= 0
      INFO(12)= 0
      INFO(13)= 0
      INFO(14)  = 0
      RINFO(2) = DBLE(NZ)
      RINFO(3) = ZERO
      MPRINT = ICNTL(3)
      LP     = ICNTL(1)
      MP     = ICNTL(2)
      LDIAG  = ICNTL(4)
      PROK   = (ICNTL(3).GE.0)
C
C     check if analysis has been effectively performed
      IF ( (KEEP(26)+KEEP(14).GT.KEEP(15)) .OR.
     *   (KEEP(25).GT.KEEP(16)) .OR. 
     *   (KEEP(16).LE.0) ) GO TO 50
      IF (KEEP(12).LT.0) KEEP(12)=10
C
C    threshold value for pivoting must be between 0 and 1
C
      UULOC = CNTL(1)
      IF (UULOC.GT.1.0)   UULOC=1.0
      IF (UULOC.LT.ZERO)  UULOC=ZERO
C
C     COMPUTE THE STORAGE COUNTS TO ALLOW FOR THE USE OF THE real
C     AND INTEGER STORAGE FOR the factors.
C
C     The working array IW1 of size 4*N
C     is subdivided as follows
C    
      PTRAST = 1
      NSTK   = PTRAST + N
C     IW1(TLKJ) is used a working array of size 2*N in MA41H/HD
      TLKJ   = NSTK   + N
      PERMW  = TLKJ   + N
C 
C PRINTING OF INPUT PARAMETERS
C*****************************
      IF (PROK) THEN
        WRITE (MPRINT,99999) N, NZ, 
     *           KEEP(25), KEEP(26), LA, LIW, KEEP(16),
     *           KEEP(28), ICNTL(8), UULOC
         WRITE(MPRINT,99979) NPROCS
      ENDIF
      IF (LDIAG.GT.2 .AND. MP.GE.0) THEN
C PRINT INPUT PARAMETERS.
        IF (.NOT.PROK)
     *  WRITE (MP,99999) N, NZ, 
     *           KEEP(25), KEEP(26), LA, LIW, KEEP(16),
     *           KEEP(28), ICNTL(8), UULOC
        KZ = MIN0(10,NZ)
        IF (LDIAG.EQ.4) KZ = NZ
        IF (NZ.GT.0) WRITE (MP,99998) 
     *                 (ASPK(K),IRN(K),ICN(K),K=1,KZ)
        K = MIN0(10,N)
        IF (LDIAG.EQ.4) K = N
        IF (K.GT.0) WRITE (MP,99997) (IKEEP(I,1),I=1,K)
        IF (K.GT.0) WRITE (MP,99996) (IKEEP(I,2),I=1,K)
        IF (K.GT.0) WRITE (MP,99995) (IKEEP(I,3),I=1,K)
        IF (K.GT.0) WRITE (MP,99966) (PTRAR(I,1),I=1,K)
        IF (K.GT.0) WRITE (MP,99965) (PTRAR(I,2),I=1,K)
        IF (K.GT.0) WRITE (MP,99964) (PTRAR(I,3),I=1,K)
        IF (K.GT.0) WRITE (MP,99963) (PTRAR(I,4),I=1,K)
        IF (K.GT.0) WRITE (MP,99967) (NFSIZ(I),I=1,K)
      ENDIF
C
C
C
      CALL MA41HD(N,NZ,KEEP(13),ASPK,A, LA,IRN, ICN, IW, LIW,
     *  IKEEP, IW1(TLKJ), PTRAR, PTRAR(1,4),
     *  PTRAR(1,3), LSCAL, COLSCA, ROWSCA)
C
      LPOOL   = KEEP(28)+1
      NIRBDU  = LIW - KEEP(14)
      CALL MA41ZD(N, KEEP(13), NSTEPS, A, LA, IW,
     * LIW, IKEEP(1,2), IKEEP(1,3), IW1(NSTK),
     * INFO(11),INFO(1),INFO(2), NFSIZ,FILS,FRERE,
     * PTRAR(1,4),PTRAR(1,3),IW1(PTRAST),PTRIST,PTLUST,
     * IW1(TLKJ),IW1(PERMW),NPROCS,IW2,NIRBDU,
     * IPTA, IW3(1), LPOOL ,IW3(LPOOL+1),
     * UULOC,ICNTL, INFO, RINFO, KEEP)
      GO TO 100
C************************
C **** ERROR RETURNS ****
C************************
C  30 INFO(1) = -2
C     INFO(2) = NZ
C     GO TO 100
   50 INFO(1) = -3
C      JOB has wrong value and/or analysis was probably not performed
C      prior to the factorization INFO(2) = 1
C      Space reserved for Lu factors is negative
C      (Analysis has not been done)
C     GO TO 100
C  85 INFO(1) = -8
C     INFO(2) = KEEP(15) - LIW
C     GO TO 100
C  95 INFO(1) = -9
C     INFO(2) = KEEP(30) - LA
C****************
C Printing section
C****************
 100  IF (PROK) THEN
        WRITE (MPRINT,99980) INFO(1), INFO(2),
     *       KEEP(28), INFO(9), INFO(10), INFO(11), INFO(12),
     *       INFO(13), INFO(14), RINFO(2), RINFO(3)
      ENDIF
      IF (INFO(1).LT.0) GO TO 500
      IF (LDIAG.LE.0 .OR. MP.LT.0) GO TO 500
      IF (LDIAG.LE.2) GO TO 500
      IF (.NOT.PROK) THEN
        WRITE (MP,99980) INFO(1), INFO(2),
     *       KEEP(28), INFO(9), INFO(10), INFO(11), INFO(12),
     *       INFO(13), INFO(14),  RINFO(2), RINFO(3)
      ENDIF
C PRINT OUT MATRIX FACTORS FROM MA41B/BD.
      KBLK = KEEP(28)
      IF (LDIAG.EQ.3) KBLK = 1
      DO 120 IBLK=1,KBLK
        IPOS  = PTLUST(IBLK) 
        NCOLS = IW(IPOS+2)
        NPIV  = IW(IPOS+3)
        IAPOS = IW(IPOS+4)
        NROW  = IW(IPOS+5)
        J1 = IPOS + IDES
        WRITE (MP,99985) IBLK,NPIV,NCOLS,NROW,IAPOS
        J2 = J1 + NROW - 1
        WRITE (MP,99984) (IW(JJ),JJ=J1,J2)
        J1 = J2 + 1
        J2 = J1 + NCOLS - 1
        WRITE (MP,99983) (IW(JJ),JJ=J1,J2)
        WRITE (MP,99982)
        LEN  = NCOLS
        IROW = 1
        IF (NPIV.EQ.0) GO TO 120
C       factors are stored by rows
        DO 110 IPIV=1,NPIV
          J1 = IAPOS
          J2 = IAPOS + LEN - 1
          WRITE (MP,99981) (A(JJ),JJ=J1,J2)
          LEN = LEN - 1
          IAPOS = J2 + IROW
          IROW  = IROW + 1
          J1 = IAPOS
          J2 = IAPOS + (LEN - 1)*NROW
          IF (J2.GE.J1) WRITE(MP,99981)(A(JJ),JJ=J1,J2,NCOLS)
          IAPOS = IAPOS + 1
  110   CONTINUE
  120 CONTINUE
  500 RETURN
99999 FORMAT (/'Entering factorization step (MA41BD) with ...'/
     1        'Order of input matrix (N)                     =',I12/
     2        'Entries in input matrix (NE)                  =',I12/
     3        'Entries   in factors (forecast)               =',I12/
     3        'Integers  in factors (forecast)               =',I12/
     4        'Size of real working space (LA)            =',I12/
     5        'Size of integer working space (LIW)           =',I12/
     6        'Estimated size  OF LU area                    =',I12/
     7        'Number nodes in elimination tree              =',I12/
     8        'Scaling parameter (ICNTL(8))                  =',I12/
     9        'Value of threshold parameter                  =',F12.5)
99998 FORMAT ('Matrix entries:   ASPK() IRN() ICN()'/,
     * (1PD14.4, 2I8, 5X, 1PD14.4, 2I8))
99997 FORMAT ('IKEEP(.,1)=', 10I6/(12X, 10I6))
99996 FORMAT ('IKEEP(.,2)=', 10I6/(12X, 10I6))
99995 FORMAT ('IKEEP(.,3)=', 10I6/(12X, 10I6))
99967 FORMAT ('NFSIZ(.)  =', 10I6/(12X, 10I6))
99966 FORMAT ('PTRAR(.,1)=', 10I6/(12X, 10I6))
99965 FORMAT ('PTRAR(.,2)=', 10I6/(12X, 10I6))
99964 FORMAT ('PTRAR(.,3)=', 10I6/(12X, 10I6))
99963 FORMAT ('PTRAR(.,4)=', 10I6/(12X, 10I6))
99994 FORMAT (/'*** Warning message from routine MA41BD **',
     *         '   INFO(1) =',I2/5X, 'Matrix is singular, rank=', I5)
99992 FORMAT ('Value of N out-of-range ... =', I10)
99991 FORMAT ('Value of NZ out-of-range .. =', I10)
99985 FORMAT (/'Block pivot =', I7, '   NPIV =', I7, '  NFRONT =', I7/
     *        '        NROW =', I7, '  IAPOS =', I7)
99984 FORMAT ('Row indices    =', 9I6/(17X, 9I6))
99983 FORMAT ('Column indices =', 9I6/(17X, 9I6))
99982 FORMAT ('Real entries',
     *        ' .. each row and column starts on a new line')
99981 FORMAT (1P,5D14.6)
99980 FORMAT (/'Leaving factorization phase (MA41BD) with ...'/
     1      'INFO (1)                                      =',I12/
     2      ' --- (2)                                      =',I12/
     5      '          Number of nodes in the tree         =',I12/
     6      'INFO (9)  Real space for factors              =',I12/
     7      ' --- (10) Integer space for factors           =',I12/
     8      ' --- (11) Maximum size of frontal matrices    =',I12/
     9      ' --- (12) Number of off diagonal pivots       =',I12/
     1      ' --- (13) Number of delayed pivots            =',I12/
     2      ' --- (14) Number of memory compresses         =',I12/
     3  'RINFO(2)  Operations during node assembly     =  ',1PD10.3/
     4  '-----(3)  Operations during node elimination  =  ',1PD10.3)
99979 FORMAT( 'Number of parallel tasks                      =',I12)
      END
C      ------------------------------------------------------------
C      DATE Aug. 2000 COPYRIGHT (C) ENSEEIHT-IRIT and HARWELL-RAL
C      -----------------------------------------------------------
CCCCC COPYRIGHT (c) 2000  CNRS and CLRC all rights reserved.
CCCCC PACKAGE MA41_NEW
CCCCC AUTHORS P.R Amestoy (amestoy@enseeiht.fr) and
CCCCC         Iain Duff (i.duff@rl.ac.uk) and
CCCCC         Chiara Puglisi (puglisi@enseeiht.fr)
CCCCC LAST UPDATE 01/8/2000
CCCCC  Unsymmetrized multifrontal code based on the work of :
C        P.R. Amestoy and C. Puglisi [2000],
C        An unsymmetrized multifrontal {LU} factorization,
C        ENSEEIHT-IRIT RT/APO/00/3 also LBNL report-46474
CCCCC
C *** Conditions on external use ***
C
C The user shall acknowledge the contribution of this
C package in any publication of material dependent upon the use of
C the package. The user shall use reasonable endeavours to notify
C the authors of the package of this publication.
C
C The user can modify this code but, at no time
C shall the right or title to all or any part of this package pass
C to the user. The user shall make available free of charge
C to the authors for any purpose all information relating to any
C alteration or addition made to this package for the purposes of
C extending the capabilities or enhancing the performance of this
C package.
C
C The user shall not pass this code directly to a third party without the
C express prior consent of the authors.  Users wanting to licence their
C own copy of these routines should send email to hsl@aeat.co.uk
C
C None of the comments from the Copyright notice up to and including this
C one shall be removed or altered in any way.
C**********************************************************************
      SUBROUTINE MA41CD(N, NRHS, A, LA, IW, LIW, W, MAXFRT, 
     * RHS, LRHS, PTLUST, NSTEPS, W2, MTYPE, ICNTL)
C
C   .. Purpose ..
C      =======
C
C THIS SUBROUTINE USES THE FACTORISATION OF THE MATRIX IN A,IW TO
C     SOLVE A SYSTEM OF EQUATIONS.
C   BLAS-2 (DGEMV , DTRSV ) Based version of Solve if NRHS=1
C   BLAS-3 (DGEMM , DTRSM ) Based version of Solve if NRHS>1
C   The multifrontal LU factorization of A is done: A = LU
C   We solve either A x = b or A^T x  = b
C       MA41C/CD (driver to solving step) LU x =b or (LU)^T x =b
C    MTYPE = 1
C       MA41R/RD :   L y = b 
C       MA41S/SD :   U x = y
C    MTYPE /= 1  
C       MA41T/TD :   UT y = b
C       MA41U/UD :   LT x = y
C     
C************************
C
C
C     .. Parameters  ..
C        ==========
C
      INTEGER LA,MAXFRT,N,NRHS,LIW,LRHS,NSTEPS,MTYPE
      INTEGER PTLUST(NSTEPS), ICNTL(20)
      INTEGER IW(LIW)
      DOUBLE PRECISION    A(LA), W(MAXFRT,NRHS), RHS(LRHS,NRHS), 
     *        W2(N,NRHS)
C N MUST BE SET TO THE ORDER OF THE MATRIX.  IT IS NOT ALTERED.
C NRHS MUST BE SET TO THE NUMBER OF rhs to be solved. NOT ALTERED.
C A,IW HOLD INFORMATION ON THE FACTORS AND MUST BE UNCHANGED SINCE
C     THE CALL TO MA41B/BD. THEY ARE NOT ALTERED BY MA41C/CD.
C     EACH block of factors (associated to a frontal matrix)
C     is stored as follows (see MC51G/GD):
C       Let NPIV be the number of pivots eliminated in the 
C       current block, NCOL the column size of the current
C       front and NRASS the row size of the current.
C       The npiv first rows of the factors are stored
C       by row (length of the row is NCOL).
C       Then the remaining NRASS-NPIV rows of the L factor
C       are stored by row (length of the row is NPIV).
C LA,LIW MUST BE SET TO THE LENGTHS OF A,IW RESPECTIVELY.  THEY
C     ARE NOT ALTERED.
C W USED AS A WORK ARRAY.
C MAXFRT IS THE LENGTH OF W AND MUST BE PASSED UNCHANGED FROM THE
C     CALL TO MA41B/BD.  IT IS NOT ALTERED.
C RHS must be set to a matrix  of size (NxNRHS), with leading 
C     dimension LRHS (LRHS>=N) containing the right hand sides for 
C     the equations being solved. ON EXIT, this array will hold the
C     solution.
C NRHS is the number of right hand sides to be solved.
C LRHS is the leading dimension of the matrix RHS.
C      RESTRICTION: LRHS >= N.
C PTLUST  is an INTEGER  array of length NSTEPS that must 
C    be set on entry.
C    PTLUST(ISTEP) holds the position of the indices describing
C    the frontal matrix factorize at step ISTEP.
C    It is not altered in this routine.
C NSTEPS IS THE NUMBER OF NODES IN THE TREE. IT IS NOT ALTERED.
C W2 USED AS A WORK ARRAY.
C MTYPE MUST BE SET TO 1 IF THE USER WISHES TO SOLVE A*X=B.  ANY
C     OTHER VALUE WILL CAUSE ATRANSPOSE*X=B TO BE SOLVED.
C
C
C Local Variables
C ===============
C 
      INTEGER MP, LDIAG
      INTEGER IPOS,IBLK,NCOLS,NPIV,NROW,IAPOS,JJ,J1,J2
      INTEGER KBLK, LEN,K,KK,I,J,KL,IPIV,IROW
      INTEGER IDES
      PARAMETER (IDES = 6)
C
C External Subroutines
C ====================
      EXTERNAL MA41RD, MA41SD, MA41TD, MA41UD,DCOPY 
C  
C initialise control parameters
      MP      = ICNTL(2)
      LDIAG   = ICNTL(4)
C Check SIZE OF N
      IF (LDIAG.GT.2 .AND. MP.GE.0) THEN
C***************************************************
C BEGIN PRINT INPUT PARAMETERS.
C***************************************************
        WRITE (MP,99999) N, LA, LIW, NRHS,MAXFRT, NSTEPS
C PRINT OUT MATRIX FACTORS FROM MA41B/BD.
        KBLK = NSTEPS
        IF (LDIAG.EQ.3) KBLK = 1
        DO 20 IBLK=1,KBLK
          IPOS  = PTLUST(IBLK)
          NCOLS = IW(IPOS+2)
          NPIV  = IW(IPOS+3)
          IAPOS = IW(IPOS+4)
          NROW  = IW(IPOS+5)
          J1 = IPOS + IDES
          WRITE (MP,99998) IBLK, NPIV, NCOLS,NROW,IAPOS
          J2 = J1 + NROW - 1
          WRITE (MP,99997) (IW(JJ),JJ=J1,J2)
          J1 = J2 + 1
          J2 = J1 + NCOLS - 1
          WRITE (MP,99996) (IW(JJ),JJ=J1,J2)
          WRITE (MP,99995)
          LEN = NCOLS
          IROW = 1
          IF (NPIV.EQ.0) GO TO 20
C         factors are stored by rows
          DO 10 IPIV=1,NPIV
            J1 = IAPOS
            J2 = IAPOS + LEN - 1
            WRITE (MP,99994) (A(JJ),JJ=J1,J2)
            LEN = LEN - 1
            IAPOS = J2 + IROW
            IROW  = IROW + 1
            J1 = IAPOS
            J2 = IAPOS + (LEN - 1)*NROW
            IF (J2.GE.J1) WRITE(MP,99994)(A(JJ),JJ=J1,J2,NCOLS)
            IAPOS = IAPOS + 1
   10     CONTINUE 
   20   CONTINUE
        K = MIN0(10,N)
        KK = MIN0(10,NRHS)
        IF (LDIAG.EQ.4) THEN
           K = N
           KK = NRHS
        ENDIF
        IF (N.GT.0) THEN
         DO 15 J=1,KK
          WRITE (MP,99993) (RHS(I,J),I=1,K)
 15      CONTINUE
        ENDIF
      ENDIF
C*************
C End printing
C*************
      IF (MTYPE.EQ.1) THEN
        CALL MA41RD(A, LA, IW(1), LIW, W, MAXFRT, RHS, 
     *             LRHS,NRHS,PTLUST, NSTEPS )
        CALL MA41SD(N, A, LA, IW(1), LIW, W, MAXFRT, RHS, 
     *             LRHS,NRHS,PTLUST, NSTEPS, W2)
      ELSE
        CALL MA41TD(A, LA, IW(1), LIW, W, MAXFRT, RHS, 
     *             LRHS,NRHS, PTLUST, NSTEPS )
        CALL MA41UD(N, A, LA, IW(1), LIW, W, MAXFRT, RHS, 
     *             LRHS,NRHS, PTLUST, NSTEPS, W2)
      ENDIF
      DO 100 KL=1,NRHS
        CALL DCOPY (N, W2(1,KL),1,RHS(1,KL),1)
  100 CONTINUE
      IF (LDIAG.GT.2 .AND. MP.GT.0) THEN
       K = MIN0(10,N)
       KK = MIN0(10,NRHS)
       IF (LDIAG.EQ.4) THEN
          K = N
          KK = NRHS
       ENDIF
       WRITE (MP,99992)
       IF (N.GT.0) THEN
        DO 25 J=1,KK
         WRITE (MP,99993) (RHS(I,J),I=1,K)
 25     CONTINUE
       ENDIF
      ENDIF
      RETURN
99999 FORMAT (/'Entering solve phase (MA41CD) with ......'/
     * '       N        LA        LIW    NRHS    MAXFRT    NSTEPS'/,
     * 1X, I7, I10, I11, I7, 2I10)
99998 FORMAT (/'Block pivot =', I7, '   NPIV =', I7, '  NFRONT =', I7/
     *        '        NROW =', I7, '  IAPOS =', I7)
99997 FORMAT ('Row indices    =', 9I6/(17X, 9I6))
99996 FORMAT ('Column indices =', 9I6/(17X, 9I6))
99995 FORMAT ('Real entries .. each row/column starts on a new line')
99994 FORMAT (1P,5D14.6)
99993 FORMAT ('RHS'/(1P,5D14.6))
99992 FORMAT (//'Leaving solve (MA41CD) with')
      END
      SUBROUTINE MA41DD(N, IPE, IW, LW, IWFR,NCMPA)
      INTEGER N,LW,IWFR,NCMPA
      INTEGER IPE(N)
C
      INTEGER   IW(LW)
C
      INTEGER I,K1,LWFR,IR,K,K2
      NCMPA = NCMPA + 1
      DO 10 I=1,N
        K1 = IPE(I)
        IF (K1.LE.0) GO TO 10
        IPE(I) = IW(K1)
        IW(K1) = -I
   10 CONTINUE
C
      IWFR = 1
      LWFR = IWFR
      DO 60 IR=1,N
        IF (LWFR.GT.LW) GO TO 70
        DO 20 K=LWFR,LW
          IF (IW(K).LT.0) GO TO 30
   20   CONTINUE
        GO TO 70
   30   I = -IW(K)
        IW(IWFR) = IPE(I)
        IPE(I) = IWFR
        K1 = K + 1
        K2 = K + IW(IWFR)
        IWFR = IWFR + 1
        IF (K1.GT.K2) GO TO 50
        DO 40 K=K1,K2
          IW(IWFR) = IW(K)
          IWFR = IWFR + 1
   40   CONTINUE
   50   LWFR = K2 + 1
   60 CONTINUE
   70 RETURN
      END
C
C
C
C
      SUBROUTINE MA41ED(N,NRHS,NZ,IRN,ICN,ASPK,
     *   IS, MAXIS, S, MAXS, RHS,LRHS,COLSCA,ROWSCA,
     *   LANAL, LFACTO, LSOLVE, CNTL, ICNTL, 
     *   INFO, RINFO, KEEP)
C
C
C
C
C
      INTEGER NBUD
      PARAMETER (NBUD=29)
      INTEGER N,NRHS,NZ,MAXIS,MAXS, LRHS
      INTEGER IRN(NZ), ICN(NZ), INFO(20),
     *        IS(MAXIS), ICNTL(20)
      LOGICAL LANAL, LFACTO, LSOLVE
      DOUBLE PRECISION S(MAXS),ASPK(NZ),RHS(LRHS,NRHS),
     *     COLSCA(*),ROWSCA(*), RSOL(1)
      DOUBLE PRECISION  RINFO(20)
      DOUBLE PRECISION  CNTL(10)
      INTEGER KEEP(50)
C
C
C
C
C
      INTEGER FILS, FRERE, PTRIST, PTRWB, PTRAR, 
     *        PTLUST, IKEEP, ND, LA, LIW, IPTA
      INTEGER I, K, KK, JJ, JPERM, LENA, NPROCS,
     *        ISTIW, IPOOL, LPOOL, ITLOC, IRW1,
     *        IRW2, ISTW1, ISTW3, NSTEPS, MAXFRT
      INTEGER IBEG1, IAV1, IPTBEG, IPT, IRSP,
     *        LREQ, LSIZ, IPTEND, NBACTI, IRES
      INTEGER LCKS(20)
      INTEGER MPRINT,LP,MP
      DOUBLE PRECISION  SPMAX
      LOGICAL GIVSOL, ERANAL, LSCAL
      LOGICAL PROK, PB, PBSOLV, PBIR
      INTRINSIC INT
      EXTERNAL MA41BD, MA41CD, MA41FD, MA41OD, MA41QD, MA41VD,
     *         MC51AD, MC51UD, MC51ZD, DCOPY , DSCAL 
C
      MPRINT = ICNTL(3)
      LP     = ICNTL(1)
      MP     = ICNTL(2)
      PROK   = (MPRINT.GE.0)
      NPROCS = ICNTL(5)
      IF (ICNTL(5).LE.0) NPROCS=1
C
C
      IF (LANAL) THEN
C
C
       IF (PROK) WRITE(MPRINT,101)
 101    FORMAT(/'****** Analysis step ********'/)
C
       KEEP(23) = ICNTL(6)
       IF (KEEP(23).LT.0.OR.KEEP(23).GT.6) KEEP(23) = 0
       IF ((KEEP(23).NE.0).AND.(ICNTL(7).EQ.1)) KEEP(23) = 0
C
 1234  CONTINUE
       IF ( (KEEP(23).NE.0) .AND. (KEEP(23).NE.6) )THEN
C
          LIW = MAXIS - N
          IF (MAXIS.LT.7*N+NZ+1) THEN
            INFO(1) = -7
            INFO(2) = 7*N+1+NZ
            GOTO 500
          ENDIF
          CALL MA41OD(N, NZ, KEEP(23), IS(1), 
     *       IRN, ICN, ASPK, COLSCA, ROWSCA, 
     *       IS(N+1), LIW, S, MAXS, ICNTL, INFO)
          IF (INFO(1).LT.0) GOTO 500
       ENDIF
C
       IF ((KEEP(23).NE.0).AND.(KEEP(23).NE.6)) THEN
        IKEEP = N + 1
       ELSE
        IKEEP = 1
       ENDIF
C
       FILS  = 3*N+IKEEP
       FRERE = FILS+N
       PTRAR = FRERE + N
       ISTIW = PTRAR + 4*N
       LIW    = MAXIS - ISTIW + 1
C
C
       IF ((ICNTL(7).EQ.1).AND.(LIW.LT.NZ+3*N+1)) GO TO 475
       IF ((ICNTL(7).NE.1).AND.(LIW.LT.2*NZ+2*N+1)) GO TO 480
C
C
        CALL MA41FD(N,NZ,IRN,ICN,IS(ISTIW),LIW,
     1   IS(IKEEP),IS(PTRAR),ICNTL(7), IS(ISTIW), IS(FILS),
     3   IS(FRERE), ICNTL, INFO, RINFO, KEEP)
C
        IF ( (KEEP(23).LE.-1).AND.(KEEP(23).GE.-5) ) THEN
            KEEP(23) = -KEEP(23)
            GOTO 1234
        ENDIF
         IF ( ICNTL(8).EQ.7 ) THEN
            ICNTL(8) = 4
         ENDIF
        KEEP(25) = INFO(3)
        KEEP(26) = INFO(4)
        KEEP(27) = INFO(5)
        KEEP(28) = INFO(6)
C
        IF (INFO(1).LT.0) GO TO 500
C
        LPOOL      = INFO(6)+N+1
        INFO(7) = ISTIW-1 + INFO(6)+ 6*N+ N*NPROCS 
     *               + LPOOL + KEEP(15) + NBUD 
        KEEP(29) = INFO(7)
        KEEP(30) = INFO(8)
        IF (PROK) WRITE(MPRINT,99989) INFO(7), INFO(8)
C
C
C
C
      ENDIF
C
C
      IF (LFACTO) THEN
        IF (PROK) WRITE(MPRINT,102)
 102    FORMAT(/'****** Factorization step ********'/)
        IF (MAXS.LT.KEEP(30))  GO TO 485
        IF (MAXIS.LT.KEEP(29)) GO TO 490
        IF (PROK) 
     *    WRITE(MPRINT,99990) MAXS, MAXIS
C
C
        IF (KEEP(23).NE.0) THEN
          IKEEP = N+1
        ELSE
          IKEEP = 1
        ENDIF
        LSCAL = ((ICNTL(8).GT.0).AND.(ICNTL(8).LE.6))
        IF (LSCAL) THEN
C
C
         CALL MC51AD(N, NZ, ICNTL(8), ASPK, IRN, ICN,
     *       COLSCA, ROWSCA, S, MAXS, ICNTL, INFO)
         IF (INFO(1).LT.0) GO TO 500
C
C
        ENDIF
C
        LSCAL = (LSCAL.OR.(ICNTL(8).EQ.-1))
        NSTEPS = KEEP(28)
        LPOOL  = NSTEPS+1+N
        FILS   = IKEEP+ 3*N
        FRERE  = FILS  + N
        PTRAR  = FRERE + N
        ND     = PTRAR + 4*N
        PTLUST = ND + N
        IPTA   = PTLUST + NSTEPS
        PTRIST = IPTA + NBUD  
        PTRWB  = PTRIST  + N
        ITLOC  = PTRWB + 4*N
        IPOOL  = ITLOC + N*NPROCS
        ISTIW  = IPOOL + LPOOL
        KEEP(24) = ISTIW
        LIW    = MAXIS - ISTIW + 1
        CALL MA41BD(N,NZ,NSTEPS,IRN,ICN,ASPK,
     1       S,MAXS,IS(ISTIW),LIW,IS(IKEEP),
     2       IS(ND),IS(FILS),IS(FRERE),IS(PTRAR),
     3       IS(PTRIST),IS(PTLUST),IS(PTRWB),
     4       NPROCS,IS(ITLOC),IS(IPOOL),LPOOL,
     5       LSCAL,COLSCA,ROWSCA,IS(IPTA),
     6       CNTL,ICNTL,INFO,RINFO,KEEP)
        IF (INFO(1).EQ.-9)  INFO(2)=INFO(2)+MAXS
        IF (INFO(1).EQ.-8)  INFO(2)=INFO(2)+MAXIS
        KEEP(31) = INFO(9)
        KEEP(32) = INFO(10)
        KEEP(33) = INFO(11)
        IF (INFO(1).LT.0) GO TO 500
C
C
      ENDIF
C
C
      IF (LSOLVE) THEN
        IF (PROK) WRITE(MPRINT,99998)
        IF (PROK) WRITE(MPRINT,99999) 
     *      MAXS, NRHS, ICNTL(9), ICNTL(10),
     *            ICNTL(11)
C
C
       ERANAL = ((ICNTL(11).GT.0).OR.(ICNTL(10).GT.0))
       IF (LRHS.LT.N) GO TO  495
       IF (ERANAL.AND.(NRHS.GT.1)) THEN
         IF ((MP.GE.0).AND.(ICNTL(4).GE.2)) THEN
           IF (ICNTL(11).GT.0)  THEN
             WRITE(MP,'(A)') 
     *   ' WARNING: ICNTL(11) treated as if set to zero'
           ENDIF
           IF (ICNTL(10).GT.0)  THEN
             WRITE(MP,'(A)') 
     *  ' WARNING: ICNTL(10) treated as if set to zero'
           ENDIF
       ENDIF
        ERANAL = .FALSE.
       ENDIF
       NSTEPS = KEEP(28)
       MAXFRT = KEEP(33)
       LA     = KEEP(31)-KEEP(22)
       LIW    = KEEP(32)
       IF (KEEP(23).NE.0) THEN
         IKEEP = N+1
       ELSE
         IKEEP = 1
       ENDIF
C
C
C
       PBSOLV =  .FALSE.
       PBIR   =  .FALSE.
       IF (KEEP(22).EQ.0) THEN
        IBEG1   = LA + 1
       ELSE
        LA      = MAXS
        IBEG1   = KEEP(18) + KEEP(19) + KEEP(20) + 1
       ENDIF
C
       IAV1   = MAXS - IBEG1  + 1
       IRW1   = IBEG1
       IRW2   = IRW1 + N*NRHS
C
       IF ((N+MAXFRT)*NRHS.GT.IAV1) PBSOLV = .TRUE.
       IF (ERANAL) THEN
         IRSP= MAX(5*N,(N+MAXFRT)*NRHS) + N*NRHS
          IF (IAV1.GE.IRSP) THEN
             ISTW3 = IBEG1
             IRW1  = ISTW3 + N*NRHS
             IRW2  = IRW1 + N*NRHS
          ELSE
             PBIR  = .TRUE.
          ENDIF
       ENDIF
       PB = (PBSOLV.OR.PBIR)
       IF ((KEEP(22).NE.0).AND.(PB)) THEN
         NBACTI = 0
         IPTA   = 10*N+IKEEP+NSTEPS
         LENA   = KEEP(21)
         IPTBEG = KEEP(18)
         IPTEND = IPTBEG+KEEP(19)+1
C
         IF (PBIR) THEN
           SPMAX= MAX(5*N,(N+MAXFRT)*NRHS)
C
           IRW1 = -1
           ISTW3= -1 
           IF (KEEP(13).GE.SPMAX) THEN
            IRW1 = MAXS - KEEP(13) + 1
            IRW2 = IRW1 + N*NRHS
            LREQ = N*NRHS
           ELSE
            IF (KEEP(13).GE.N*NRHS) THEN
              ISTW3= MAXS - KEEP(13) + 1
              LREQ  = SPMAX
            ELSE
              LREQ = SPMAX+ N*NRHS
            ENDIF
           ENDIF
            
          CALL MC51ZD(S, MAXS, IS(IPTA), LREQ, IPT,
     *                  LSIZ, IRES,
     *                  LENA,NBACTI,LCKS)
          IF (IRES.GE.0) THEN 
           IF ((ISTW3.EQ.-1).AND.(IRW1.EQ.-1)) THEN
              ISTW3 = IPT
              IRW1  = ISTW3 + N*NRHS
              IRW2  = IRW1 + N*NRHS
           ELSE
              IF (ISTW3.EQ.-1) THEN
                ISTW3 = IPT
              ENDIF
              IF (IRW1.EQ.-1) THEN
               IRW1  = IPT
               IRW2  = IRW1 + N*NRHS
              ENDIF
           ENDIF
              
           CALL MC51UD(S, MAXS, IS(IPTA), IPT,
     *       IPTEND, IPTBEG, LCKS)
           PBIR  = .FALSE.
           PBSOLV = .FALSE.
          ENDIF
         ENDIF
         IF (PBSOLV) THEN 
C
           IRW1 = -1
           IRW2 = -1
           IF (KEEP(13).GE.N*NRHS) THEN
            IRW1 = MAXS - KEEP(13) + 1
            LREQ = MAXFRT*NRHS
           ELSE
            IF (KEEP(13).GE.MAXFRT*NRHS) THEN
              IRW2 = MAXS - KEEP(13) + 1
              LREQ = N*NRHS
            ELSE
              LREQ = (MAXFRT+N)*NRHS
            ENDIF
           ENDIF
          CALL MC51ZD(S, MAXS, IS(IPTA), LREQ, IPT,
     *                  LSIZ, IRES,
     *                  LENA,NBACTI,LCKS)
          IF (IRES.GE.0) THEN 
           IF ((IRW2.EQ.-1).AND.(IRW1.EQ.-1)) THEN
              IRW1 = IPT
              IRW2 = IRW1 + N*NRHS
           ELSE
             IF (IRW2.EQ.-1) THEN
               IRW2 = IPT
             ENDIF
             IF (IRW1.EQ.-1) THEN
               IRW1 = IPT
             ENDIF
           ENDIF
           CALL MC51UD(S, MAXS, IS(IPTA), IPT,
     *       IPTEND, IPTBEG, LCKS)
           PBSOLV = .FALSE.
          ENDIF
         ENDIF
C
C
       ENDIF
       IF (PBSOLV) GO TO 450
C
       LSCAL = ( ((ICNTL(8).GT.0).AND.(ICNTL(8).LE.6)).OR.
     *          (ICNTL(8).EQ.-1) )
       PTLUST = 10*N+IKEEP
       IPTA   = PTLUST+NSTEPS
       ISTIW  = KEEP(24)
       IF (KEEP(23).NE.0) THEN
         IF (ICNTL(9).NE.1) THEN
           JJ = IRW1
           DO 110 I =1, NRHS
             CALL DCOPY (N,RHS(1,I),1,S(JJ),1)
             JJ    = JJ +N
 110       CONTINUE
           JJ = IRW1-1
           DO 112 I=1,N
             JPERM = IS(I)
             IF (JPERM.EQ.I) GOTO 112
             CALL DCOPY (NRHS,S(JJ+JPERM),N,RHS(I,1),LRHS)
 112       CONTINUE
         ENDIF
       ENDIF
       IF ( (ERANAL).AND.(.NOT.PBIR) ) THEN
          JJ = ISTW3
          DO 52 K=1,NRHS
            CALL DCOPY (N,RHS(1,K),1,S(JJ),1)
            JJ = JJ + N
  52      CONTINUE
       ENDIF
C
C
       IF (LSCAL) THEN
         IF (ICNTL(9).EQ.1) THEN
           DO 55 K=1,N
            CALL DSCAL (NRHS, ROWSCA(K),RHS(K,1),LRHS)
  55       CONTINUE
         ELSE
           DO 56 K=1,N
            CALL DSCAL (NRHS,COLSCA(K),RHS(K,1),LRHS)
  56       CONTINUE
         ENDIF
       ENDIF
       CALL MA41CD(N, NRHS, S, LA, IS(ISTIW), LIW, S(IRW2),
     1            MAXFRT, RHS, LRHS,IS(PTLUST), NSTEPS,
     2            S(IRW1), ICNTL(9), ICNTL)
        IF (LSCAL) THEN
         IF (ICNTL(9).EQ.1) THEN
           DO 213 I=1,N
            CALL DSCAL (NRHS,COLSCA(I),RHS(I,1),LRHS)
  213      CONTINUE
         ELSE
           DO 214 I=1,N
            CALL DSCAL (NRHS,ROWSCA(I),RHS(I,1),LRHS)
  214      CONTINUE
         ENDIF
        ENDIF
C
       IF (ERANAL) THEN
        IF (PBIR) THEN 
         INFO(1) = -12
         INFO(2) = MAX( INFO(2),MAXS+6*N-IAV1)
        ELSE
C
C
        ISTW1  = ISTIW - 2*N
        IF ((ICNTL(10).GT.0).AND.(ICNTL(11).GT.0)) THEN 
         GIVSOL = .FALSE.
         IF (MPRINT.GE.0) WRITE(MPRINT,99991)
         CALL MA41QD(ICNTL(9),INFO(1),N,NZ,ASPK,IRN,ICN,
     *         RHS,S(ISTW3),S(IRW1),S(IRW2),GIVSOL,RSOL,
     *         RINFO(4), RINFO(5), RINFO(6), MPRINT, CNTL, ICNTL)
        ENDIF
        CALL MA41VD (ICNTL(9), ASPK, NZ, N, IRN, ICN,
     *      S(ISTW3), RHS,
     *      S, LA, IS(ISTIW), LIW, S(IRW1), IS(ISTW1),
     *      IS(PTLUST), NSTEPS, MAXFRT, RINFO,
     *      LSCAL, COLSCA, ROWSCA, CNTL, ICNTL, INFO)
C
        ENDIF
C
       ENDIF
 440   IF ((ICNTL(9).EQ.1).AND.(KEEP(23).NE.0)) THEN
        JJ = IRW1
        DO 211 I =1, NRHS
         CALL DCOPY (N,RHS(1,I),1,S(JJ),1)
         JJ    = JJ +N
 211    CONTINUE
        JJ = IRW1-1
        DO 212 I=1,N
         JPERM = IS(I)
         IF (JPERM.EQ.I) GO TO 212
         CALL DCOPY (NRHS, S(JJ+I),N,RHS(JPERM,1),LRHS)
 212    CONTINUE
       ENDIF
        IF (PROK) WRITE(MPRINT,99987) INFO(1), INFO(2)
        IF ((INFO(1).GE.0).AND.(ICNTL(4).GE.3).AND. 
     *      (ICNTL(2).GT.0)) THEN
         K = MIN0(10,N)
         KK = MIN0(10,NRHS)
         IF (ICNTL(4).EQ.4) THEN
           K = N
           KK = NRHS
         ENDIF
         WRITE (ICNTL(2),99992)
         IF (N.GT.0) THEN
          DO 15 JJ=1,KK
           WRITE (MP,99993) (RHS(I,JJ),I=1,K)
 15       CONTINUE
         ENDIF
        ENDIF
C
C
      ENDIF
      GO TO 500
 450  INFO(1) = -11
      INFO(2) = MAXS + NRHS*(N + MAXFRT) - IAV1
      GO TO 500
 460  INFO(1) = -7
      INFO(2) = 2*NZ+12*N+1
      GO TO 500
 475  INFO(1) = -7
      INFO(2) = NZ+12*N+1
      GO TO 500
 480  INFO(1) = -7
      INFO(2) = 2*NZ+11*N+IKEEP
      GO TO 500
 485  INFO(1) = -9
      INFO(2) = KEEP(30) 
      IF (LP.GT.0) THEN
        WRITE(LP,99997) MAXS, MAXIS, KEEP(30), KEEP(29),
     *      KEEP(13),KEEP(14), KEEP(25), KEEP(26), KEEP(27)
      ENDIF
      GO TO 500
 490  INFO(1) = -8
      INFO(2) = KEEP(29) 
      IF (LP.GT.0) THEN
        WRITE(LP,99997) MAXS, MAXIS, KEEP(30), KEEP(29),
     *      KEEP(13),KEEP(14), KEEP(25), KEEP(26), KEEP(27)
       ENDIF
      GO TO 500
 495  INFO(1) = -13
      INFO(2) = LRHS
 500  RETURN
99999 FORMAT (/'Statistics prior to the solve phase     ...........'/
     1        'MAXS                                          =',I12/
     2        'NRHS                                          =',I12/
     3        'ICNTL (9)                                     =',I12/
     4        ' --- (10)                                     =',I12/
     5        ' --- (11)                                     =',I12)
99998 FORMAT(//'****** Solve & check step ********'/)
99997 FORMAT(/'Statistics prior to the numerical factorization ...'/
     1        'MAXS                                 =',I12/
     2        'MAXIS                                =',I12/
     3        'Minimum (estimated) value of MAXS    =',I12/
     4        'Minimum (estimated) value of MAXIS   =',I12/
     5        'Real space for original matrix       =',I12/
     6        'Integer space for original matrix    =',I12/
     7        'Real space for factors               =',I12/
     8        'Integer space for factors            =',I12/
     1        'Maximum frontal size (estimated)     =',I12)
99993 FORMAT ('RHS'/(1X,1P,5D14.6))
99992 FORMAT (//'Leaving solver with solution' )
99991 FORMAT (//'Error analysis' )
99990 FORMAT(/'Size of working arrays for factorization:'/
     1        'MAXS                                 =',I12/
     2        'MAXIS                                =',I12)
99989 FORMAT('INFO (7) minimum value of MAXIS    (estimated) =',I12/
     1       'INFO (8) minimum value of MAXS     (estimated) =',I12)
99987 FORMAT(//'Leaving solver with:  INFO(1) ............ =',I12/
     1         '                      INFO(2) ............ =',I12)
      END
C
C
C
C
       SUBROUTINE MA41FD(N, NZ, IRN, ICN, IW, LIW, IKEEP, PTRAR,
     *            IORD, NFSIZ, FILS, FRERE,
     *            ICNTL, INFO, RINFO, KEEP)
C
C
C
C
C
      INTEGER N,NZ,LIW,IORD
      INTEGER PTRAR(N,4), NFSIZ(N), FILS(N), FRERE(N)
      INTEGER   IRN(NZ), ICN(NZ), IW(LIW), IKEEP(N,3)
      DOUBLE PRECISION  RINFO(20)
      INTEGER INFO(20), ICNTL(20), KEEP(50)
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
      INTEGER K,I,L1,L2,IWFR,NCMPA,LLIW
      INTEGER NEMIN, MPRINT, LP, MP, LDIAG
      LOGICAL PROK
      EXTERNAL MC47BD , MA41GD, MA41JD, MA41KD, MA41LD, MA41MD, MA41ND
C
C
      MPRINT= ICNTL(3)
      PROK  = (MPRINT.GE.0)
      LP    = ICNTL(1)
      MP    = ICNTL(2)
      LDIAG = ICNTL(4)
      IF (KEEP(1).LT.1) KEEP(1) = 1
      NEMIN = KEEP(1)
      IF (LDIAG.LE.2 .OR. MP.LT.0) GO TO 10
      WRITE (MP,99999) N, NZ, LIW, INFO(1)
      K = MIN0(10,NZ)
      IF (LDIAG.EQ.4) K = NZ
      IF (K.GT.0) WRITE (MP,99998) (IRN(I),ICN(I),I=1,K)
      K = MIN0(10,N)
      IF (LDIAG.EQ.4) K = N
      IF (IORD.EQ.1 .AND. K.GT.0) THEN
        WRITE (MP,99997) (IKEEP(I,1),I=1,K)
      ENDIF
   10 LLIW = LIW - 2*N
      L1 = LLIW + 1
      L2 = L1 + N
      IF (IORD.NE.1) THEN
        CALL MA41GD(N, NZ, IRN, ICN, IW, LLIW, PTRAR, PTRAR(1,2), 
     *              IW(L2), IW(L1), IWFR, KEEP(34),
     *              KEEP(13), KEEP(14), 
     *              INFO(1), INFO(2), ICNTL)
C
        IF ((KEEP(23).EQ.6).and.(KEEP(34).LT.KEEP(35))) THEN
C
           KEEP(23) = -5
           RETURN
        ELSE IF (KEEP(23) .EQ. 6) THEN
           KEEP(23) = 0
        ENDIF
C
        CALL MC47BD (N, LLIW, PTRAR, IWFR, PTRAR(1,2), IW, 
     *   IW(L1), IKEEP, 
     *   IKEEP(1,2), NCMPA, FILS, IKEEP(1,3), IW(L2), PTRAR(1,3))
      ELSE
       DO 14 K=1,N
         IW(K) = 0
 14    CONTINUE
       DO 15 K=1,N
         IF ((IKEEP(K,1).LE.0).OR.(IKEEP(K,1).GT.N)) 
     *    GO TO 40
         IF (IW(IKEEP(K,1)).EQ.1) THEN
          GOTO 40
         ELSE
          IW(IKEEP(K,1)) = 1
         ENDIF
 15    CONTINUE
C
       CALL MA41JD(N, NZ, IRN, ICN, IKEEP, IW, LLIW, PTRAR, 
     *             PTRAR(1,2), IW(L1), IWFR, 
     *             INFO(1),INFO(2), MP)
       CALL MA41KD(N, PTRAR, IW, LLIW, IWFR, IKEEP, 
     *    IKEEP(1,2), IW(L1),
     *    IW(L2), NCMPA)
      ENDIF
      CALL MA41LD(N, PTRAR, IW(L1), IKEEP, IKEEP(1,2), IKEEP(1,3),
     *          NFSIZ, INFO(6), FILS, FRERE, PTRAR(1,3), NEMIN)
      CALL MA41MD(N, NZ, IRN, ICN, IKEEP(1,3), IKEEP(1,2),
     * PTRAR(1,3), INFO(6), PTRAR(1,2), IORD,
     * KEEP(13), KEEP(14), INFO(3), INFO(4),
     * KEEP(16), INFO(8),KEEP(15),INFO(5), RINFO(1),
     * KEEP(12))
      CALL MA41ND(N, NZ, IKEEP(1,1), FILS, FRERE,
     *      IKEEP(1,3), IKEEP(1,2), 
     *      IRN, ICN, PTRAR(1,3), PTRAR(1,4), PTRAR)
      IF (PROK) THEN
        WRITE (MPRINT,99992) INFO(1), INFO(2), INFO(3), INFO(4), 
     *      INFO(5), INFO(6), ICNTL(6), ICNTL(7), RINFO(1)
      ENDIF
      IF (LDIAG.GT.2 .AND. MP.GE.0) THEN
       IF (.NOT.PROK) THEN
        WRITE (MP,99992) INFO(1), INFO(2), INFO(3), INFO(4), 
     *      INFO(5),INFO(6), ICNTL(6), ICNTL(7), RINFO(1)
       ENDIF
       K = MIN0(10,N)
       IF (LDIAG.EQ.4) K = N
       IF (K.GT.0) WRITE (MP,99997) (IKEEP(I,1),I=1,K)
       IF (K.GT.0) WRITE (MP,99991) (IKEEP(I,2),I=1,K)
       IF (K.GT.0) WRITE (MP,99990) (IKEEP(I,3),I=1,K)
       IF (K.GT.0) WRITE (MP,99986) (PTRAR(I,1),I=1,K)
       IF (K.GT.0) WRITE (MP,99985) (PTRAR(I,2),I=1,K)
       IF (K.GT.0) WRITE (MP,99984) (PTRAR(I,3),I=1,K)
       IF (K.GT.0) WRITE (MP,99983) (PTRAR(I,4),I=1,K)
       IF (K.GT.0) WRITE (MP,99987) (NFSIZ(I),I=1,K)
       IF (K.GT.0) WRITE (MP,99989) (FILS(I),I=1,K)
       IF (K.GT.0) WRITE (MP,99988) (FRERE(I),I=1,K)
      ENDIF
      GO TO 90
   40 INFO(1) = -4
      INFO(2) = K
      IF ((LP.GT.0).AND.(ICNTL(4).GE.1)) WRITE (LP,99996) INFO(1)
      IF ((LP.GT.0).AND.(ICNTL(4).GE.1)) WRITE (LP,99982) INFO(2)
   90 RETURN
C
C
99999 FORMAT (/'Entering analysis phase (MA41FD) with ...'/
     * '                N         NZ         LIW       INFO(1)'/,
     * 9X, I8, I11, I12, I14)
99998 FORMAT ('Matrix entries:    IRN()   ICN()'/
     * (I12, I7, I12, I7, I12, I7))
99997 FORMAT ('IKEEP(.,1)=', 10I6/(12X, 10I6))
99996 FORMAT (/'** Error return ** from MA41FD *  INFO(1)=', I3)
99994 FORMAT ('Value of NZ out-of-range .. =', I10)
99993 FORMAT ('LIW too small, must be increased from', I10, ' to at ',
     * 'least', I10)
99992 FORMAT(/'Leaving analysis phase (MA41FD) with  ...'/
     1       'INFO (1)                                       =',I12/
     2       'INFO (2)                                       =',I12/
     3       ' --  (3) Real space for factors    (estimated) =',I12/
     4       ' --  (4) Integer space for factors (estimated) =',I12/
     5       ' --  (5) Maximum frontal size      (estimated) =',I12/
     6       ' --  (6) Number of nodes in the tree           =',I12/
     7       'ICNTL(6) Maximum transversal option            =',I12/
     8       'ICNTL(7) Pivot order option                    =',I12/
     9   'RINFO(1) Operations during elimination (estim) =  ',1PD10.3)
99991 FORMAT ('IKEEP(.,2)=', 10I6/(12X, 10I6))
99990 FORMAT ('IKEEP(.,3)=', 10I6/(12X, 10I6))
99989 FORMAT ('FILS (.)  =', 10I6/(12X, 10I6))
99988 FORMAT ('FRERE(.)  =', 10I6/(12X, 10I6))
99987 FORMAT ('NFSIZ(.)  =', 10I6/(12X, 10I6))
99986 FORMAT ('PTRAR(.,1)=', 10I6/(12X, 10I6))
99985 FORMAT ('PTRAR(.,2)=', 10I6/(12X, 10I6))
99984 FORMAT ('PTRAR(.,3)=', 10I6/(12X, 10I6))
99983 FORMAT ('PTRAR(.,4)=', 10I6/(12X, 10I6))
99982 FORMAT ('Error in permutation array        INFO(2)=', I3)
      END
      SUBROUTINE MA41GD(N,NZ, IRN, ICN, IW, LW, IPE, LEN,
     *  IQ, FLAG, IWFR, SYMM, 
     * NRORM, NIORM, IFLAG,IERROR, ICNTL)
C
      IMPLICIT NONE
C
C
C
      INTEGER N,NZ,LW,IFLAG,IERROR,NRORM,NIORM,IWFR
      INTEGER IRN(NZ), ICN(NZ), IW(LW), FLAG(N), LEN(N)
      INTEGER IPE(N), IQ(N), ICNTL(20)
      INTEGER SYMM
      INTEGER MP
C
      INTEGER I,K,J,N1,LAST,NDUP,K1,K2,L
      INTEGER NBERR
      INTEGER NDIAGA, NZOFFA
      DOUBLE PRECISION RSYM
C
      MP = ICNTL(2)
      NIORM  = 3*N
      NDIAGA = 0
      IERROR = 0
      DO 10 I=1,N
        IPE(I) = 0
   10 CONTINUE
      DO 50 K=1,NZ
        I = IRN(K)
        J = ICN(K)
        IF ((I.GT.N).OR.(J.GT.N).OR.(I.LT.1)
     *                          .OR.(J.LT.1)) THEN
           IERROR = IERROR + 1
        ELSE
          IF (I.NE.J) THEN
           IPE(I) = IPE(I) + 1
           IPE(J) = IPE(J) + 1
           NIORM  = NIORM + 1
          ELSE 
           NDIAGA = NDIAGA + 1
          ENDIF
        ENDIF
   50 CONTINUE
      NZOFFA  = NIORM - 3*N
      IF (IERROR.GE.1) THEN
         NBERR  = 0
         IFLAG  = IFLAG+1
         IF ((MP.GE.0).AND.(ICNTL(4).GE.2))  THEN 
          WRITE (MP,99999) 
          DO 70 K=1,NZ
           I = IRN(K)
           J = ICN(K)
           IF ((I.GT.N).OR.(J.GT.N).OR.(I.LT.1)
     *                            .OR.(J.LT.1)) THEN
            NBERR = NBERR + 1
            IF (NBERR.LE.10)  THEN
               IF (MOD(K,10).GT.3 .OR. MOD(K,10).EQ.0 .OR.
     *             (10.LE.K .AND. K.LE.20)) THEN
                 WRITE (MP,'(I8,A,I8,A,I8,A)')
     *             K,'th entry (in row',I,' and column',J,') ignored'
               ELSE
                 IF (MOD(K,10).EQ.1) WRITE(MP,'(I8,A,I8,A,I8,A)')
     *             K,'st entry (in row',I,' and column',J,') ignored'
                 IF (MOD(K,10).EQ.2) WRITE(MP,'(I8,A,I8,A,I8,A)')
     *             K,'nd entry (in row',I,' and column',J,') ignored'
                 IF (MOD(K,10).EQ.3) WRITE(MP,'(I8,A,I8,A,I8,A)')
     *             K,'rd entry (in row',I,' and column',J,') ignored'
               ENDIF
            ELSE
               GO TO 100
            ENDIF
           ENDIF
   70     CONTINUE
         ENDIF
      ENDIF
C
  100 NRORM = NIORM - 2*N
      IQ(1) = 1
      N1 = N - 1
      IF (N1.GT.0) THEN
        DO 110 I=1,N1
            IQ(I+1) = IPE(I) + IQ(I) 
  110   CONTINUE
      ENDIF
      LAST = MAX(IPE(N)+IQ(N)-1,IQ(N))
      DO 115 I = 1,N
         FLAG(I) = 0
         IPE(I)  = IQ(I)
  115 CONTINUE
      DO 130 K=1,LAST
        IW(K) = 0
  130 CONTINUE
      IWFR = LAST + 1
C
      DO 200 K=1,NZ
         I = IRN(K)
         J = ICN(K)
         IF (I.NE.J) THEN
          IF (I.LT.J) THEN
            IF ((I.GE.1).AND.(J.LE.N)) THEN
             IW(IQ(I)) = -J
             IQ(I)     = IQ(I) + 1 
            ENDIF
          ELSE
            IF ((J.GE.1).AND.(I.LE.N)) THEN
             IW(IQ(J)) = -I
             IQ(J)     = IQ(J) + 1
            ENDIF
          ENDIF
         ENDIF
  200 CONTINUE
C
      NDUP = 0
      DO 260 I=1,N
        K1 = IPE(I) 
        K2 = IQ(I) -1
        IF (K1.GT.K2) THEN
         LEN(I) = 0
         IPE(I) = 0
         IQ(I)  = 0
        ELSE
         DO 240 K=K1,K2
           J     = -IW(K)
           IF (J.LE.0) GO TO 250
           L     = IQ(J) 
           IQ(J) = L + 1
           IF (FLAG(J).EQ.I) THEN
            NDUP = NDUP + 1
            IW(L) = 0
            IW(K) = 0
           ELSE
            IW(L)   = I
            IW(K)   = J
            FLAG(J) = I
           ENDIF
  240    CONTINUE
  250    IQ(I) = IQ(I) - IPE(I)
         IF (NDUP.EQ.0) LEN(I) = IQ(I)
        ENDIF
  260 CONTINUE
      IF (NDUP.NE.0) THEN
C
       IWFR = 1
       DO 280 I=1,N
         K1 = IPE(I) 
         IF (K1.EQ.0) GO TO 280
         K2 = K1 + IQ(I) - 1
         L = IWFR
         IPE(I) = IWFR
         DO 270 K=K1,K2
           IF (IW(K).NE.0) THEN
            IW(IWFR) = IW(K)
            IWFR     = IWFR + 1
           ENDIF
  270    CONTINUE
         LEN(I) = IWFR - L 
  280  CONTINUE
      ENDIF
      IF ((NZOFFA+NDIAGA).EQ.0) THEN
       RSYM =0
      ELSE
       RSYM =  DBLE(NDIAGA+2*NZOFFA - (IWFR-1))/
     *            DBLE(NZOFFA+NDIAGA)
      ENDIF
      SYMM = NINT (100.0*RSYM)
      IF (ICNTL(3).GT.0) 
     & WRITE(ICNTL(3),'(A,I3)') 
     &       ' ... Structural symmetry (%) =', SYMM
      
      RETURN
99999 FORMAT (/'*** Warning message from subroutine MA41FDD ***')
      END
      SUBROUTINE MA41HD(N, NZ, NZ1, ASPK, A, LA, IRN, ICN, IW,
     *   LIW ,PERM, IW4, PTRAR, PTRARW, PTRAIW,
     *   LSCAL,COLSCA,ROWSCA)
C
C
      INTEGER N,NZ,LA,LIW
      DOUBLE PRECISION A(LA), ASPK(NZ), COLSCA(*), ROWSCA(*)
      INTEGER IW4(N,2), NZ1(2), PTRAR(N,2), PTRARW(N), PTRAIW(N)
      LOGICAL LSCAL
C
      INTEGER   IRN(NZ), ICN(NZ), IW(LIW), PERM(N), ISR, ISI
C
C
C
      INTEGER IOLD,IA,IIW,I,I1,K,JOLD,INEW,JNEW
      INTEGER IS1,ISHIFT,IS,IAS
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
C
      DO 10 IOLD=1,N
        IW4(IOLD,1) = PTRAR(IOLD,1)
        IW4(IOLD,2) = PTRAR(IOLD,2)
   10 CONTINUE
C
C
C
C
      IA  = LA - NZ1(1) + 1
      IIW = LIW - NZ1(2) + 1
      ISR = IA - PTRARW(1)
      ISI = IIW - PTRAIW(1)
      IF ((ISR.NE.0).OR.(ISI.NE.0)) THEN
        DO 90 I=1,N
         PTRARW(I) = PTRARW(I) + ISR
         PTRAIW(I) = PTRAIW(I) + ISI
  90    CONTINUE
      ENDIF
C
C
      DO 100 I=1,N
       I1       = PTRAIW(I)
       IA       = PTRARW(I)
       IW(I1)   = IW4(I,1)
       IW(I1+1) = -IW4(I,2)
       IW(I1+2) = I
       A(IA)    = ZERO
  100 CONTINUE
      DO 120 K=1,NZ
        IOLD = IRN(K)
        JOLD = ICN(K)
        IF ( (IOLD.GT.N).OR.(JOLD.GT.N).OR.(IOLD.LT.1)
     *                 .OR.(JOLD.LT.1) ) GOTO 120
        IF (IOLD.EQ.JOLD) THEN
         IA = PTRARW(IOLD)
         IF (LSCAL) THEN
          A(IA) = A(IA)+ASPK(K)*ROWSCA(IOLD)*COLSCA(JOLD)
         ELSE
          A(IA) = A(IA)+ASPK(K)
         ENDIF
        ELSE
         INEW = PERM(IOLD)
         JNEW = PERM(JOLD)
         IF (INEW.LT.JNEW) THEN
           IS1         = PTRAIW(IOLD)
           ISHIFT      = IW(IS1) + IW4(IOLD,2)
           IW4(IOLD,2) = IW4(IOLD,2) - 1
           IIW         = IS1 + ISHIFT + 2
           IW(IIW)     = JOLD
           IS          = PTRARW(IOLD)
           IAS         = IS + ISHIFT
           IF (LSCAL) THEN
             A(IAS)      = ASPK(K)*ROWSCA(IOLD)*COLSCA(JOLD)
           ELSE
             A(IAS)      = ASPK(K)
           ENDIF
         ELSE
           ISHIFT      = PTRAIW(JOLD)+IW4(JOLD,1)+2
           IW(ISHIFT)  = IOLD
           IAS         = PTRARW(JOLD)+IW4(JOLD,1)
           IW4(JOLD,1) = IW4(JOLD,1) - 1
           IF (LSCAL) THEN
             A(IAS)    = ASPK(K)*ROWSCA(IOLD)*COLSCA(JOLD)
           ELSE
             A(IAS)    = ASPK(K)
           ENDIF
         ENDIF
        ENDIF
  120 CONTINUE
C
C
C
      RETURN
      END
C
C
C
C
      SUBROUTINE MA41ID(CNTL, ICNTL, KEEP)
C
C
C
C
      DOUBLE PRECISION  CNTL(10)
      INTEGER ICNTL(20), KEEP(50)
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
      INTEGER I
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
      CNTL(1)   = 0.01
      CNTL(2)   = 0.1D-9
      ICNTL(1)  = 6
      ICNTL(2)  = -1
      ICNTL(3)  = -1
      ICNTL(4)  = 2
      ICNTL(5)  = 1
      ICNTL(6)  = 6
      ICNTL(7)  = 0
      ICNTL(8)  = 7
      ICNTL(9)  = 1
      ICNTL(10)  = 0
      ICNTL(11)  = 0
      DO 110 I=12,20
        ICNTL(I) = 0
  110 CONTINUE
      DO 111 I=3,10
        CNTL(I) = ZERO
  111 CONTINUE
      KEEP(2) = -1
      KEEP(12)  = 10
      KEEP(23) = 0
C
      KEEP(34) = 70
      KEEP(35) = 50
      KEEP(36) = 90
      
C
      KEEP(1) = 8
      KEEP(3)  = 96
      KEEP(4)  = 32
      KEEP(5)  = 16
      KEEP(6) = 32
      KEEP(7) = 32 
      KEEP(8) = 16
      KEEP(9) = 96
      KEEP(10) = 32
C
      RETURN
      END
      SUBROUTINE MA41JD(N, NZ, IRN, ICN, PERM, IW, LW, IPE, IQ, FLAG,
     * IWFR, IFLAG, IERROR, MP)
C
C
C
      INTEGER N,NZ,LW,IWFR,IFLAG,IERROR
      INTEGER IRN(NZ), ICN(NZ), IW(LW), PERM(N), FLAG(N)
      INTEGER IPE(N), IQ(N)
      INTEGER MP
C
      INTEGER I,J,K,LBIG,L,ID,IN,LEN,JDUMMY,K1,K2
C
      IERROR = 0
      DO 10 I=1,N
        IQ(I) = 0
   10 CONTINUE
C
      DO 80 K=1,NZ
        I = IRN(K)
        J = ICN(K)
        IW(K) = -I
        IF (I-J) 20, 40, 30
   20   IF (I.GE.1 .AND. J.LE.N) GO TO 60
        GO TO 50
   30   IF (J.GE.1 .AND. I.LE.N) GO TO 60
        GO TO 50
   40   IW(K) = 0
        IF (I.GE.1 .AND. I.LE.N) GO TO 80
   50   IERROR = IERROR + 1
        IW(K) = 0
        IF (IERROR.LE.1 .AND. MP.GE.0) WRITE (MP,99999) 
        IF (IERROR.LE.10 .AND. MP.GE.0) THEN
          IF (MOD(K,10).GT.3 .OR. MOD(K,10).EQ.0 .OR.
     *      (10.LE.K .AND. K.LE.20)) THEN
            WRITE (MP,'(I8,A,I8,A,I8,A)')
     *             K,'th entry (in row',I,' and column',J,') ignored'
          ELSE
            IF (MOD(K,10).EQ.1) WRITE(MP,'(I8,A,I8,A,I8,A)')
     *             K,'st entry (in row',I,' and column',J,') ignored'
            IF (MOD(K,10).EQ.2) WRITE(MP,'(I8,A,I8,A,I8,A)')
     *             K,'nd entry (in row',I,' and column',J,') ignored'
            IF (MOD(K,10).EQ.3) WRITE(MP,'(I8,A,I8,A,I8,A)')
     *             K,'rd entry (in row',I,' and column',J,') ignored'
          ENDIF
        ENDIF
        GO TO 80
   60   IF (PERM(J).GT.PERM(I)) GO TO 70
        IQ(J) = IQ(J) + 1
        GO TO 80
   70   IQ(I) = IQ(I) + 1
   80 CONTINUE
      IF (IERROR.GE.1) IFLAG = IFLAG+1
C
      IWFR = 1
      LBIG = 0
      DO 100 I=1,N
        L = IQ(I)
        LBIG = MAX0(L,LBIG)
        IWFR = IWFR + L
        IPE(I) = IWFR - 1
  100 CONTINUE
C
      DO 140 K=1,NZ
        I = -IW(K)
        IF (I.LE.0) GO TO 140
        L = K
        IW(K) = 0
        DO 130 ID=1,NZ
          J = ICN(L)
          IF (PERM(I).LT.PERM(J)) GO TO 110
          L = IPE(J)
          IPE(J) = L - 1
          IN = IW(L)
          IW(L) = I
          GO TO 120
  110     L = IPE(I)
          IPE(I) = L - 1
          IN = IW(L)
          IW(L) = J
  120     I = -IN
          IF (I.LE.0) GO TO 140
  130   CONTINUE
  140 CONTINUE
C
      K = IWFR - 1
      L = K + N
      IWFR = L + 1
      DO 170 I=1,N
        FLAG(I) = 0
        J = N + 1 - I
        LEN = IQ(J)
        IF (LEN.LE.0) GO TO 160
        DO 150 JDUMMY=1,LEN
          IW(L) = IW(K)
          K = K - 1
          L = L - 1
  150   CONTINUE
  160   IPE(J) = L
        L = L - 1
  170 CONTINUE
      IF (LBIG+N.LE.LBIG) GO TO 190
C
      DO 180 I=1,N
        K = IPE(I)
        IW(K) = IQ(I)
        IF (IQ(I).EQ.0) IPE(I) = 0
  180 CONTINUE
      GO TO 230
C
C
  190 IWFR = 1
      DO 220 I=1,N
        K1 = IPE(I) + 1
        K2 = IPE(I) + IQ(I)
        IF (K1.LE.K2) GO TO 200
        IPE(I) = 0
        GO TO 220
  200   IPE(I) = IWFR
        IWFR = IWFR + 1
        DO 210 K=K1,K2
          J = IW(K)
          IF (FLAG(J).EQ.I) GO TO 210
          IW(IWFR) = J
          IWFR = IWFR + 1
          FLAG(J) = I
  210   CONTINUE
        K = IPE(I)
        IW(K) = IWFR - K - 1
  220 CONTINUE
  230 RETURN
99999 FORMAT (/'*** Warning message from subroutine MA41JD ***')
      END
C
      SUBROUTINE MA41KD(N, IPE, IW, LW, IWFR, IPS, IPV, NV, FLAG,
     *                  NCMPA)
      INTEGER N,LW,IWFR,NCMPA
      INTEGER IPE(N)
      INTEGER IW(LW), IPS(N), IPV(N), NV(N), FLAG(N)
C
C
C
      INTEGER I,J,ML,MS,ME,IP,MINJS,IE,KDUMMY,JP
      INTEGER LN,JP1,JS,LWFR,JP2,JE
      EXTERNAL MA41DD 
C
      DO 10 I=1,N
        FLAG(I) = 0
        NV(I) = 0
        J = IPS(I)
        IPV(J) = I
   10 CONTINUE
      NCMPA = 0
C
C
      DO 100 ML=1,N
        MS = IPV(ML)
        ME = MS
        FLAG(MS) = ME
C
        IP = IWFR
        MINJS = N
        IE = ME
        DO 70 KDUMMY=1,N
          JP = IPE(IE)
          LN = 0
          IF (JP.LE.0) GO TO 60
          LN = IW(JP)
C
          DO 50 JP1=1,LN
            JP = JP + 1
            JS = IW(JP)
            IF (FLAG(JS).EQ.ME) GO TO 50
            FLAG(JS) = ME
            IF (IWFR.LT.LW) GO TO 40
            IPE(IE) = JP
            IW(JP) = LN - JP1
            CALL MA41DD(N, IPE, IW, IP-1, LWFR,NCMPA)
            JP2 = IWFR - 1
            IWFR = LWFR
            IF (IP.GT.JP2) GO TO 30
            DO 20 JP=IP,JP2
              IW(IWFR) = IW(JP)
              IWFR = IWFR + 1
   20       CONTINUE
   30       IP = LWFR
            JP = IPE(IE)
   40       IW(IWFR) = JS
            MINJS = MIN0(MINJS,IPS(JS)+0)
            IWFR = IWFR + 1
   50     CONTINUE
   60     IPE(IE) = -ME
          JE = NV(IE)
          NV(IE) = LN + 1
          IE = JE
          IF (IE.EQ.0) GO TO 80
   70   CONTINUE
   80   IF (IWFR.GT.IP) GO TO 90
        IPE(ME) = 0
        NV(ME) = 1
        GO TO 100
   90   MINJS = IPV(MINJS)
        NV(ME) = NV(MINJS)
        NV(MINJS) = ME
        IW(IWFR) = IW(IP)
        IW(IP) = IWFR - IP
        IPE(ME) = IP
        IWFR = IWFR + 1
  100 CONTINUE
      RETURN
      END
      SUBROUTINE MA41LD(N, IPE, NV, IPS, NE, NA, NFSIZ, NSTEPS,
     *                  FILS, FRERE,NDD,NEMIN)
C
C
      INTEGER N,NSTEPS
      INTEGER NDD(N)
      INTEGER IPE(N), FILS(N), FRERE(N)
C
      INTEGER NV(N), IPS(N), NE(N), NA(N), NFSIZ(N)
      INTEGER NEMIN
C
      INTEGER I,IF,IS,NR,NR1,INS,INL,INB,INF,INFS,INSW
      INTEGER K,L,ISON,IN,INP,IFSON,INC,INO
      INTEGER INOS,IB,IL,INT
C
      DO 10 I=1,N
        IPS(I) = 0
        NE(I) = 0
   10 CONTINUE
C
      DO 20 I=1,N
        IF (NV(I).GT.0) GO TO 20
        IF = -IPE(I)
        IS = -IPS(IF)
        IF (IS.GT.0) IPE(I) = IS
        IPS(IF) = -I
   20 CONTINUE
      NR = N + 1
      DO 50 I=1,N
        IF (NV(I).LE.0) GO TO 50
        IF = -IPE(I)
        IF (IF.NE.0) THEN
         IS = -IPS(IF)
         IF (IS.GT.0) IPE(I) = IS
         IPS(IF) = -I
        ELSE
         NR = NR - 1
         NE(NR) = I
        ENDIF
   50 CONTINUE
C
C
      DO 999 I=1,N
       FILS(I) = IPS(I)
 999  CONTINUE
      NR1 = NR
      INS = 0
 1000 IF (NR1.GT.N) GO TO 1151
      INS = NE(NR1)
      NR1 = NR1 + 1
 1070 INL = FILS(INS)
      IF (INL.LT.0) THEN
       INS = -INL
       GO TO 1070
      ENDIF
 1080 IF (IPE(INS).LT.0) THEN
       INS       = -IPE(INS)
       FILS(INS) = 0
       GO TO 1080
      ENDIF
      IF (IPE(INS).EQ.0) THEN
       INS = 0
       GO TO 1000
      ENDIF
      INB = IPE(INS)
      IF (NV(INB).EQ.0) THEN
       INS = INB
       GO TO 1070
      ENDIF
      IF (NV(INB).GE.NV(INS)) THEN
       INS = INB
       GO TO 1070
      ENDIF
C
C
      INF = INB
 1090 INF = IPE(INF)
      IF (INF.GT.0) GO TO 1090
      INF  = -INF
      INFS = -FILS(INF)
      IF (INFS.EQ.INS) THEN
       FILS(INF) = -INB
       IPS(INF)  = -INB
       IPE(INS)  = IPE(INB)
       IPE(INB)  = INS
       INS       = INB
       GO TO 1070
      ENDIF
      INSW = INFS
 1100 INFS = IPE(INSW)
      IF (INFS.NE.INS) THEN
       INSW = INFS
       GO TO 1100
      ENDIF
      IPE(INS) = IPE(INB)
      IPE(INB) = INS
      IPE(INSW)= INB
      INS      =INB
      GO TO 1070
 1151 CONTINUE
      DO 51 I=1,N
       FRERE(I) = IPE(I)
       FILS(I) = IPS(I)
 51   CONTINUE
C
      IS = 1
      I = 0
      IL = 0
      DO 160 K=1,N
        IF (I.GT.0) GO TO 60
        I = NE(NR)
        NE(NR) = 0
        NR = NR + 1
        IL = N
        NA(N) = 0
   60   DO 70 L=1,N
          IF (IPS(I).GE.0) GO TO 80
          ISON = -IPS(I)
          IPS(I) = 0
          I = ISON
          IL = IL - 1
          NA(IL) = 0
   70   CONTINUE
   80   IPS(I) = K
        NE(IS) = NE(IS) + 1
        IF (NV(I).GT.0) GO TO 89
      IN = I
 81   IN =  FRERE(IN)
      IF (IN.GT.0) GO TO 81
      IF = -IN
      IN = IF
 82   INL = IN
      IN = FILS(IN)
      IF (IN.GT.0) GO TO 82
      IFSON = -IN
      FILS(INL) = I
      IN = I
 83   INP = IN
      IN = FILS(IN)
      IF (IN.GT.0) GO TO 83
      IF (IFSON .EQ. I) GO TO 86
      FILS(INP) = -IFSON
      IN = IFSON
 84   INC =IN
      IN = FRERE(IN)
      IF (IN.NE.I) GO TO 84
      FRERE(INC) = FRERE(I)
      GO TO 120
 86   IF (FRERE(I).LT.0) FILS(INP) = 0
      IF (FRERE(I).GT.0) FILS(INP) = -FRERE(I)
      GO TO 120
   89   IF (IL.LT.N) NA(IL+1) = NA(IL+1) + 1
        NA(IS) = NA(IL)
        NDD(IS) = NV(I)
        NFSIZ(I) = NV(I)
        IF (NA(IS).LT.1) GO TO 110
        IF (NDD(IS-1)-NE(IS-1).EQ.NDD(IS)) GO TO 100
        IF (NE(IS).GE.NEMIN) GO TO 110
        IF (NE(IS-1).GE.NEMIN) GO TO 110
  100   NA(IS-1) = NA(IS-1) + NA(IS) - 1
        NDD(IS-1) = NDD(IS) + NE(IS-1)
        NE(IS-1) = NE(IS) + NE(IS-1)
        NE(IS) = 0
      IN=I
 101  INL = IN
      IN = FILS(IN)
      IF (IN.GT.0) GO TO 101
      IFSON = -IN
      IN = IFSON
 102  INO = IN
      IN =  FRERE(IN)
      IF (IN.GT.0) GO TO 102
      FILS(INL) = INO
      NFSIZ(I) = NDD(IS-1)
      IN = INO
 103  INP = IN
      IN = FILS(IN)
      IF (IN.GT.0) GO TO 103
      INOS = -IN
      IF (IFSON.EQ.INO) GO TO 107
      IN = IFSON
      FILS(INP) = -IFSON
 105  INS = IN
      IN =  FRERE(IN)
      IF (IN.NE.INO) GO TO 105
      IF (INOS.EQ.0) FRERE(INS) = -I
      IF (INOS.NE.0) FRERE(INS) =  INOS
      IF (INOS.EQ.0) GO TO 109
 107  IN = INOS
      IF (IN.EQ.0) GO TO 109
 108  INT = IN
      IN =  FRERE(IN)
      IF (IN.GT.0) GO TO 108
      FRERE(INT) = -I
 109  CONTINUE
        GO TO 120
  110   IS = IS + 1
  120   IB = IPE(I)
        IF (IB) 150, 140, 130
  130   NA(IL) = 0
  140   I = IB
        GO TO 160
  150   I = -IB
        IL = IL + 1
  160 CONTINUE
      NSTEPS = IS - 1
      DO 170 I=1,N
        K = FILS(I)
        IF (K.GT.0) THEN
          FRERE(K)  = N + 1
          NFSIZ(K)  = 0
        ENDIF
 170  CONTINUE
      RETURN
      END
      SUBROUTINE MA41MD(N, NZ, IRN, ICN, NA, NE, ND, NSTEPS,
     * LSTKR, IORD,
     * NRORM, NIORM, NRLADU, NIRADU, NRLNEC, NRLTOT, NIRTOT,
     * MAXFR, OPSA, PERLU)
C
C
C
      INTEGER  N,NZ,NSTEPS,IORD
      INTEGER  NRORM, NIORM, NRLADU, NIRADU, NRLNEC
      INTEGER  NRLTOT, NIRTOT, MAXFR, PERLU
      INTEGER  NA(NSTEPS), NE(NSTEPS), ND(NSTEPS), 
     *         IRN(NZ), ICN(NZ)
      INTEGER  LSTKR(N)
C
      INTEGER  NRLBDU, NIRBDU
      INTEGER I,IOLD,JOLD,ISTKR,ITOP,ITREE,NELIM,NFR
      INTEGER K,LSTK,NSTK
      INTEGER IDES
      PARAMETER (IDES =6)
C
      DOUBLE PRECISION OPSA
C
C
      INTRINSIC MIN,INT,REAL
      IF (IORD.EQ.1) THEN
        NIORM = N*3
        DO 40 I=1,NZ
         IOLD = IRN(I)
         JOLD = ICN(I)
         IF (MIN(IOLD,JOLD).LT.1 .OR. IOLD.GT.N 
     *    .OR. JOLD.GT.N .OR. IOLD.EQ.JOLD) GO TO 40
         NIORM = NIORM + 1
   40   CONTINUE
        NRORM = NIORM - 2*N
      ENDIF
      ISTKR = 0
      OPSA = 0.0D0
      NRLADU = 0
      NIRADU = 0
      MAXFR  = 0
      NRLTOT = 0
      NRLNEC = 0
      ITOP = 0
C
      DO 90 ITREE=1,NSTEPS
        NELIM = NE(ITREE)
        NFR = ND(ITREE)
        IF (NFR.GT.MAXFR) MAXFR = NFR
        NSTK = NA(ITREE)
        IF (NSTK.GT.0) THEN
         DO 70 K=1,NSTK
          LSTK = LSTKR(ITOP)
          ISTKR = ISTKR - LSTK
          ITOP = ITOP - 1
   70    CONTINUE
        ENDIF
        NRLADU = NRLADU + NELIM*(2*NFR-NELIM)
        NRLNEC = MAX0(NRLNEC,NRLADU+ISTKR)
        NIRADU = NIRADU + IDES + 2*NFR
        OPSA = OPSA + DBLE(2*NFR*NELIM)*DBLE(NFR-NELIM-1)+
     *         DBLE(NELIM*(NELIM+1))*DBLE(2*NELIM+1)/DBLE(3)
        OPSA = OPSA + DBLE(((2*NFR-NELIM-1)*NELIM)/2)
        IF (ITREE.EQ.NSTEPS) GO TO 90
        IF (NFR.EQ.NELIM) GO TO 90
        ITOP = ITOP + 1
        LSTKR(ITOP) = (NFR-NELIM)*(NFR-NELIM)+4
        ISTKR = ISTKR + LSTKR(ITOP)
        NRLNEC = MAX0(NRLNEC,NRLADU+ISTKR)
   90 CONTINUE
C
C
      NIRADU = MAX(NIRADU,2*N)
      NRLBDU = NRLNEC + PERLU*(NRLNEC/100)
      NIRBDU = NIRADU + PERLU*(NIRADU/100)
      NRLTOT = NRORM  + MAX(NRLBDU+MAXFR*MAXFR+3,N)
C
C
      NIRTOT = NIRBDU + NIORM 
      RETURN
      END
      SUBROUTINE MA41ND( N, NZ, PERM, FILS, FRERE,
     * NSTK, NA, IRN, ICN, 
     * PTRAIW, PTRARW, IW4)
C
C
C
      INTEGER N,NZ
      INTEGER FILS(N), FRERE(N), PERM(N)
      INTEGER NSTK(N), NA(N)
      INTEGER PTRAIW(N), PTRARW(N), IRN(NZ), ICN(NZ), IW4(N,2)
      INTEGER NBLEAF
C
C
C
C
      INTEGER NBROOT,ILEAF,I,IN,ISON
      INTEGER IOLD,K,JOLD,INEW,JNEW,ISHIFT
C
C
      DO 10 I =1, N
       NA(I) = 0
       NSTK(I) = 0
 10   CONTINUE
      NBROOT  = 0
      ILEAF   = 1
C
      DO 11 I=1,N
      IF (FRERE(I).EQ. N+1) GO TO 11
      IF (FRERE(I).EQ.0) NBROOT = NBROOT + 1
      IN = I
 12   IN = FILS(IN)
      IF (IN.GT.0) GO TO 12
      IF (IN.EQ.0) THEN
        NA(ILEAF) = I
        ILEAF     = ILEAF + 1
        GOTO 11
      ENDIF
      ISON = -IN
 13   NSTK(I) = NSTK(I) + 1
      ISON = FRERE(ISON)
      IF (ISON.GT.0) GO TO 13
 11   CONTINUE
C
      NBLEAF = ILEAF-1
      CALL MC51DD(N, PERM,
     &      NA, NBLEAF, IW4(1,1))
C
C
      IF (N.GT.1) THEN
       IF (NBLEAF.GT.N-2) THEN
        IF (NBLEAF.EQ.N-1) THEN
         NA(N-1) = -NA(N-1)-1
         NA(N)   = NBROOT
        ELSE
         NA(N) = -NA(N)-1
        ENDIF
       ELSE
        NA(N-1) = NBLEAF
        NA(N)   = NBROOT
       ENDIF
      ENDIF
C
C
C
C
C
C
C
      DO 50 IOLD=1,N
        IW4(IOLD,1) = 0
        IW4(IOLD,2) = 0
   50 CONTINUE
      DO 70 K=1,NZ
        IOLD = IRN(K)
        JOLD = ICN(K)
        IF ( (IOLD.GT.N).OR.(JOLD.GT.N).OR.(IOLD.LT.1)
     *                 .OR.(JOLD.LT.1) ) GO TO 70
        IF (IOLD.NE.JOLD) THEN
         INEW = PERM(IOLD)
         JNEW = PERM(JOLD)
         IF (INEW.LT.JNEW) THEN
           IW4(IOLD,2) = IW4(IOLD,2) + 1
         ELSE
           IW4(JOLD,1) = IW4(JOLD,1) + 1
         ENDIF
        ENDIF
   70 CONTINUE
      PTRARW(1) = 1
      PTRAIW(1) = 1
      IF (N.GT.1) THEN
      DO 90 I=1,N-1
       ISHIFT = IW4(I,1) + IW4(I,2)
       PTRARW(I+1) = PTRARW(I) + ISHIFT + 1
       PTRAIW(I+1) = PTRAIW(I) + ISHIFT + 3
  90  CONTINUE
      ENDIF
      RETURN
      END
      SUBROUTINE MA41OD (N, NZ, MTRANS, PERM,
     *      IRN, ICN, ASPK, COLSCA, ROWSCA, 
     *      IW, LIWG, S, MAXS, ICNTL, INFO)
C
C
C
C
      INTEGER N, NZ, LIWG, PERM(N), MTRANS
      INTEGER IRN(NZ),ICN(NZ), IW(LIWG)
      INTEGER ICNTL(20), INFO(20), MAXS
      DOUBLE PRECISION    ASPK(NZ), S(MAXS), COLSCA(*), ROWSCA(*)
      INTEGER ICNTL64(10), INFO64(10) 
      INTEGER LDW, LDWMIN, DW
      INTEGER MPRINT,LP, MP, IPIW, LIW, LIWMIN
      INTEGER JPERM 
      INTEGER NUMNZ, I, J, JPOS, K, NZREAL
      INTEGER PLENR, IP, IRNW 
      LOGICAL PROK, IDENT, DUPPLI
      EXTERNAL MC21AD 
      MPRINT = ICNTL(3)
      LP     = ICNTL(1)
      MP     = ICNTL(2)
      PROK = (MPRINT.GE.0)
      IF (PROK) WRITE(MPRINT,101)
 101    FORMAT(/'****** Preprocessing of original matrix '/)
C
C
      IF (N.EQ.1) THEN
        MTRANS=0
        GO TO 500
      ENDIF
      CALL MC64ID (ICNTL64)
      ICNTL64(1) = ICNTL(1)
      ICNTL64(2) = ICNTL(2)
      ICNTL64(3) = ICNTL(2)
      IF (ICNTL(4).NE.4) ICNTL64(3) = -1
      ICNTL64(4) = -1
      PLENR = 1
      IP    = PLENR + N
      IRNW  = IP + N + 1
      IF (PROK) THEN
         WRITE(MPRINT,'(A)') 
     *     'Compute column permutation (Maximum Transversal):'
         IF (MTRANS.EQ.1)
     *   WRITE(MPRINT,'(A,I3,A)')' ... ICNTL(6)=',MTRANS,': MC21AD'
         IF (MTRANS.EQ.2)
     *   WRITE(MPRINT,'(A,I3,A)')
     *     ' ... ICNTL(6)=',MTRANS,': BOTTLENECK THESIS'
         IF (MTRANS.EQ.3)
     *   WRITE(MPRINT,'(A,I3,A)')
     *     ' ... ICNTL(6)=',MTRANS,': BOTTLENECK SIMAX'
         IF (MTRANS.EQ.4)
     *   WRITE(MPRINT,'(A,I3,A)')
     *     ' ... ICNTL(6)=',MTRANS,': MAXIMIZE SUM DIAGIONAL'
         IF (MTRANS.EQ.5)
     *   WRITE(MPRINT,'(A,I3,A)')
     *     ' ... ICNTL(6)=',MTRANS,
     *     ': MAXIMIZE PRODUCT DIAGONAL AND SCALE'
      ENDIF
C
      NZREAL = 0
      DO 5 J=1,N
        IW(PLENR+J-1) = 0
  5   CONTINUE
      DO 10 K=1,NZ
         I = IRN(K)
         J = ICN(K)
         IF ( (J.LE.N).AND.(J.GE.1).AND.
     *           (I.LE.N).AND.(I.GE.1) ) THEN
             IW(PLENR+J-1) = IW(PLENR+J-1) + 1
             NZREAL = NZREAL + 1
         ENDIF
 10   CONTINUE
      IW(IP)   = 1
      DO 20 J=1,N
        IW(IP+J)   = IW(IP+J-1)+IW(PLENR+J-1)
  20  CONTINUE
C
      DO 25 J=1, N
        IW(PLENR+J-1 ) = IW(IP+J-1 )
  25  CONTINUE
C
      IF (MTRANS.EQ.1) THEN
        DO 30 K=1,NZ
         I = IRN(K)
         J = ICN(K)
         IF ( (J.LE.N).AND.(J.GE.1) .AND.
     *           (I.LE.N).AND.(I.GE.1)) THEN
           JPOS            = IW(PLENR+J-1)
           IW(IRNW+JPOS-1) = I
           IW(PLENR+J-1)   = IW(PLENR+J-1) + 1
         ENDIF
  30    CONTINUE
      ELSE
        DO 35 K=1,NZ
         I = IRN(K)
         J = ICN(K)
         IF ( (J.LE.N).AND.(J.GE.1) .AND.
     *           (I.LE.N).AND.(I.GE.1)) THEN
          JPOS            = IW(PLENR+J-1)
          IW(IRNW+JPOS-1) = I
          S(JPOS)         = ASPK(K)
          IW(PLENR+J-1)   = IW(PLENR+J-1) + 1
         ENDIF
  35    CONTINUE
      ENDIF
C
C
      DUPPLI = .FALSE.
      DO 50 I =1, N
        PERM(I) = 0
 50   CONTINUE
      DO 55 J=1,N
        DO 60 K=IW(IP+J-1), IW(IP+J) - 1
         I = IW(IRNW+K-1)
         IF (PERM(I).EQ.J) THEN 
           DUPPLI=.TRUE.
           GOTO 65
         ELSE
           PERM(I) = J
         ENDIF
 60     CONTINUE
 55   CONTINUE
 65   IF (DUPPLI) THEN
C
C
C
C
        IF (MP.GT.0 .AND. ICNTL(4).GE.2) THEN
        WRITE(MP,'(A)') 
     *     ' *** WARNING during Numerical Max. transversal', 
     *     ' *** Col permutation not computed because of', 
     *     ' *** duplicate entries in the input matrix'
        ENDIF
        MTRANS=0
        GOTO 390
      ENDIF
         
      
C
      IPIW  = IRNW + NZREAL
      LIW   = LIWG - (NZREAL + 2*N + 1)
C
      IF (MTRANS.EQ.1) LIWMIN = 5*N
      IF (MTRANS.EQ.2) LIWMIN = 4*N
      IF (MTRANS.EQ.3) LIWMIN = 10*N + NZ
      IF (MTRANS.EQ.4) LIWMIN = 5*N
      IF (MTRANS.EQ.5) LIWMIN = 5*N
      IF (LIW .LT. LIWMIN) GOTO 410
C
      DW  = NZ + 1
      LDW = MAXS-NZ
      IF (MTRANS.EQ.1) THEN 
        LDWMIN = 0
        DW  = 1
        LDW = 1
      ENDIF
      IF (MTRANS.EQ.2) LDWMIN = N
      IF (MTRANS.EQ.3) LDWMIN = NZ
      IF (MTRANS.EQ.4) LDWMIN = 2*N + NZ
      IF (MTRANS.EQ.5) LDWMIN = 3*N + NZ
      IF (LDW .LT. LDWMIN) GOTO 420
      CALL MC64AD  (MTRANS ,N, NZREAL, IW(IP), IW(IRNW), S, 
     *            NUMNZ, PERM, LIW, IW(IPIW), LDW, S(DW), 
     *            ICNTL64, INFO64)
C
      IF (INFO64(1).LT.0) THEN
       IF (LP.GT.0 .AND. ICNTL(4).GE.1) 
     * WRITE(LP,'(A,I5)') ' ERROR in MC64AD INFO(1)=',INFO(1)
       GO TO 500
      ENDIF
      IF (INFO64(1).GT.0) THEN 
        IF (MP.GT.0 .AND. ICNTL(4).GE.2) 
     *WRITE(MP,'(A,I5)') ' WARNING in MC64AD INFO(1)=',INFO(1)
      ENDIF
      IF (NUMNZ.LT.N) GO TO 400
      IDENT = .TRUE.
      DO 80 J=1,N
        JPERM = PERM(J)
        IW(PLENR+JPERM-1) = J
        IF (JPERM.NE.J) IDENT = .FALSE.
 80   CONTINUE
      IF (.NOT. IDENT) THEN
C
       IF (LIWG.LT.2*NZ+11*N+1) THEN
         INFO(1) = -7
         INFO(2) = 2*NZ+12*N+1
         GO TO 500
       ENDIF
       DO 100 K=1,NZ 
         J = ICN(K)
         IF ((J.LE.0).OR.(J.GT.N)) GO TO 100
         ICN(K) = IW(PLENR+J-1)
 100   CONTINUE
       IF (MP.GT.0 .AND. ICNTL(4).GE.2) 
     * WRITE(MP,'(/A)') 
     * ' WARNING input matrix data modified'
      ENDIF
C
      IF ( (MTRANS.EQ.5) .AND. (ICNTL(8).EQ.7) )
     *     THEN
        ICNTL(8)=-1
        DO 105 J=1,N
          ROWSCA(J)            = EXP(S(DW+J-1))
          COLSCA(IW(PLENR+J-1))= EXP(S(DW+N+J-1))
 105    CONTINUE
      ENDIF
      IF (IDENT) MTRANS=0
 390  IF (PROK .AND. (MTRANS.EQ.0)) THEN
        WRITE (MPRINT,'(A)') 
     *  'Column permutation of original matrix is the identity matrix'
      ENDIF
      GO TO 500
 400  IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) 
     *   WRITE (LP,'(/A)') '** Error: Matrix is structurally singular'
      INFO(1) = -6
      INFO(2) = NUMNZ
      GOTO 500
 410  IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) THEN
       WRITE (LP,'(/A)') '** Error in MC64 driver'
       WRITE (LP,'(A)') '** INTEGER working array should be increased'
      ENDIF
      INFO(1) = -7
      INFO(2) = LIWG + N + LIWMIN - LIW
      GOTO 500
 420  IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) THEN
       WRITE (LP,'(/A)') '** Error in MC64 driver'
       WRITE (LP,'(A)') '** REAL working array should be increased'
      ENDIF
      INFO(1) = -9
      INFO(2) = MAXS+LDWMIN - LDW
 500  RETURN
      END
      SUBROUTINE MA41PD(N, R, W)
      INTEGER N, I
      DOUBLE PRECISION  R(N), W(N)
      DO 100 I = 1, N
        R(I) = R(I) * W(I)
 100  CONTINUE
      RETURN
      END
      SUBROUTINE MA41QD(MTYPE,IFLAG,N,NZ,ASPK,IRN,ICN,LHS,WRHS,
     *           W,RHS,GIVSOL,SOL,
     *           ANORM, XNORM, SCLNRM, MPRINT, CNTL, ICNTL)
C
C
C
C
C
C
C
      INTEGER MTYPE,N,NZ,IFLAG,ICNTL(20)
      INTEGER IRN(NZ),ICN(NZ)
      DOUBLE PRECISION ASPK(NZ),RHS(N),LHS(N)
      DOUBLE PRECISION  CNTL(10)
      DOUBLE PRECISION WRHS(N),SOL(*)
      DOUBLE PRECISION ANORM,RESMAX,RESL2,
     *     XNORM,ZERO,
     *     ERMAX,ERL2,MAXSOL,EPSI,
     *     COMAX,ERREL,SCLNRM,W(N)
      LOGICAL GIVSOL,PROK
      INTEGER MPRINT, MP
      INTEGER I,J,K
      INTRINSIC ABS, MAX, SQRT
      PARAMETER (ZERO = 0.0D0)
      MP = ICNTL(2)
      PROK = (MPRINT.GE.0)
      EPSI = CNTL(2)
      DO 10 K=1,N
      W(K)    = ZERO
      RHS(K)  = WRHS(K)
   10 CONTINUE
      IF (MTYPE.EQ.1) THEN
        DO 20 K=1,NZ
        I     = IRN(K)
        J     = ICN(K)
        IF ((I.LE.0).OR.(I.GT.N).OR.
     *      (J.LE.0).OR.(J.GT.N)) GO TO 20
        RHS(I)= RHS(I)-ASPK(K)*LHS(J)
        W(I)  = W(I)+ABS(ASPK(K))
   20   CONTINUE
      ELSE
        DO 25 K=1,NZ
          I     = IRN(K)
          J     = ICN(K)
          IF (I.LE.0 .OR. I.GT.N .OR.
     *        J.LE.0 .OR. J.GT.N) GO TO 25
          RHS(J)= RHS(J)-ASPK(K)*LHS(I)
          W(J)  = W(J)+ABS(ASPK(K))
   25   CONTINUE
      ENDIF
      ANORM=ZERO
      RESMAX= ZERO
      RESL2 = ZERO
      DO 65 K=1,N
        RESMAX= MAX(RESMAX,ABS(RHS(K)))
        RESL2 = RESL2+ABS(RHS(K)*RHS(K))
        ANORM = MAX(ANORM,W(K))
   65 CONTINUE
      XNORM =ZERO
      DO 67 K=1,N
        XNORM  = MAX(XNORM,ABS(LHS(K)))
   67 CONTINUE
      IF (XNORM.GT.EPSI) THEN
        SCLNRM=RESMAX/(ANORM*XNORM)
      ELSE
       IFLAG = IFLAG+ 2
       IF (( MP.GE.0).AND.(ICNTL(4).GE.2)) 
     * WRITE(MP,'(/A)') 'Max-norm of computed solution is zero'
       SCLNRM = RESMAX/ANORM
      ENDIF
      RESL2=SQRT(RESL2)
      ERMAX=ZERO
      COMAX=ZERO
      ERL2=ZERO
      IF (.NOT.GIVSOL) THEN
        IF (PROK) WRITE(MPRINT,104) RESMAX,RESL2,ANORM,XNORM,SCLNRM
      ELSE
C
C
        MAXSOL=ZERO
        DO 68 K=1,N
          MAXSOL = MAX(MAXSOL,ABS(SOL(K)))
   68   CONTINUE
        DO 70 K=1,N
          ERL2=(ABS(LHS(K)-SOL(K)))**2+ERL2
          ERMAX=MAX(ERMAX,ABS(LHS(K)-SOL(K)))
   70   CONTINUE
        DO 71 K=1,N
          IF (ABS(SOL(K)).GT.EPSI) THEN
            COMAX=MAX(COMAX,(ABS(LHS(K)-SOL(K))/
     *                      ABS(SOL(K))))
          ENDIF
   71   CONTINUE
        ERL2=SQRT(ERL2)
        IF (MAXSOL.GT.EPSI) THEN
          ERREL = ERMAX/MAXSOL
        ELSE
          IFLAG = IFLAG+2
          IF ((MP.GE.0).AND.(ICNTL(4).GE.2)) 
     *         WRITE(MP,'(/A)') 'Max-norm of exact solution is zero'
          ERREL = ERMAX
        ENDIF
        IF (PROK) WRITE(MPRINT,103)
     *                 ERMAX,ERL2,ERREL,COMAX,RESMAX,RESL2,ANORM,
     *                 XNORM,SCLNRM
      ENDIF
 103   FORMAT (/'Error is     ............ (max-norm)       =',1PD9.2/
     *       '             ............ (2-norm)         =',1PD9.2/
     *       'Relative error........... (max-norm)       =',1PD9.2/
     *       'Component wise error..... (max-norm)       =',1PD9.2/
     *       'and residual is ......... (max-norm)       =',1PD9.2/
     *       '                       .. (2-norm)         =',1PD9.2/
     *       'Norm of input  matrix ... (max-norm)       =',1PD9.2/
     *       'Norm of computed soln ... (max-norm)       =',1PD9.2/
     *       'Scaled residual ......... (max-norm)       =',1PD9.2)
 104   FORMAT (/
     *       'Residual is ............        (max-norm) =',1PD9.2/
     *       '                      ..        (2-norm)   =',1PD9.2/
     *       'RINFO(4):norm of input  matrix  (max-norm) =',1PD9.2/
     *       'RINFO(5):norm of computed soln  (max-norm) =',1PD9.2/
     *       'RINFO(6):scaled residual ...... (max-norm) =',1PD9.2)
      RETURN
      END
      SUBROUTINE MA41RD(A, LA, IW, LIW, W, MAXFRT, RHS, 
     *                 LRHS, NRHS, PTLUST, NBLK)
C
      INTEGER LA,LIW,MAXFRT,NBLK, LRHS, NRHS
      DOUBLE PRECISION A(LA), RHS(LRHS,NRHS), W(NRHS,MAXFRT)
C
      INTEGER PTLUST(NBLK)
      INTEGER   IW(LIW)
C
      INTEGER APOS,APOS1,IBLK,IPOS,IFR,JJ
      INTEGER J1,J2,J3,J,K,NCOL 
      INTEGER NPIV,NCB,IRHS,IPIV
      INTEGER IDES, NROW
      PARAMETER (IDES = 6)
      DOUBLE PRECISION W1
      DOUBLE PRECISION ALPHA,ONE
      PARAMETER (ONE=1.0D0, ALPHA=-1.0D0)
C
      EXTERNAL DCOPY , DGEMV , DGEMM , DTRSV , DTRSM 
C
      DO 70 IBLK=1,NBLK
        IPOS = PTLUST(IBLK) 
        NCOL= IW(IPOS+2)
        NPIV = IW(IPOS+3)
        IF (NPIV.EQ.0) GO TO 70
        APOS = IW(IPOS+4)
        NROW = IW(IPOS+5)
        IPOS = IPOS + (IDES-1)
        J1   = IPOS + 1 
        J2   = IPOS + NROW
        J3   = IPOS + NPIV
C
        IF ((NRHS.EQ.1).AND.
     *  ((NPIV.LT.10).OR.(NROW.LT.16))) THEN
C
C
          APOS = APOS + NCOL
          DO 40 IPIV = 1, NPIV
            IRHS = IW(J1)
            W1   = RHS(IRHS,1)
            J1   = J1 + 1
            K    = APOS
            IF (J1.LE.J3) THEN
             DO 30 J=J1,J3
              IRHS      = IW(J)
              RHS(IRHS,1) = RHS(IRHS,1) - A(K)*W1
              K         = K + NCOL
   30        CONTINUE
            ENDIF
            IF (J3.LT.J2) THEN
              DO 35 J=J3+1,J2
               IRHS      = IW(J)
               RHS(IRHS,1) = RHS(IRHS,1) - A(K)*W1
               K         = K + NPIV
   35         CONTINUE
            ENDIF
            APOS = APOS + NCOL + 1
   40     CONTINUE
        ELSE
C
C
      IF (NRHS.EQ.1)  THEN
C
          IFR = 0
          DO 10 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            W(1,IFR) = RHS(J,1)
   10     CONTINUE
C
          CALL DTRSV ('U','T','U', NPIV, A(APOS), NCOL,
     *           W(1,1),NRHS)
C
          IF (NPIV.LT.NROW) THEN
             APOS1 = APOS + NPIV*NCOL
             NCB   = NROW - NPIV
             CALL DGEMV ('T', NPIV, NCB, ALPHA, A(APOS1),NPIV,
     *           W(1,1), NRHS, ONE, W(1,NPIV+1), NRHS)
          ENDIF
C
          IFR = 0
          DO 20 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            RHS(J,1) = W(1,IFR)
   20     CONTINUE
        ELSE
C
          IFR = 0
          DO 50 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS,  RHS(J,1), LRHS, W(1,IFR), 1)
   50     CONTINUE
C
          CALL DTRSM ('R','U','N','U', NRHS, NPIV, ONE, 
     *           A(APOS), NCOL, W(1,1), NRHS)
C
          IF (NPIV.LT.NROW) THEN
             APOS1 = APOS + NPIV*NCOL
             NCB   = NROW - NPIV
             CALL DGEMM ('N','N', NRHS, NCB, NPIV, ALPHA, 
     *           W(1,1), NRHS,  A(APOS1), NPIV, ONE,
     *           W(1,NPIV+1), NRHS)
          ENDIF
C
          IFR = 0
          DO 60 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS, W(1,IFR), 1, RHS(J,1), LRHS) 
   60     CONTINUE
        ENDIF
        ENDIF
   70 CONTINUE
      RETURN
      END
      SUBROUTINE MA41SD(N, A, LA, IW, LIW, W, MAXFRT, RHS, 
     *                 LRHS,NRHS, PTLUST, NBLK,W2)
C
      INTEGER N,LA,LIW,MAXFRT,LRHS,NRHS,NBLK
      DOUBLE PRECISION A(LA), RHS(LRHS,NRHS), W(NRHS,MAXFRT), W2(N,NRHS)
      INTEGER PTLUST(NBLK)
      INTEGER   IW(LIW)
C
C
      INTEGER APOS,APIV,NPIV,IPIV,K
      INTEGER IBLK,IPOS,NCOL,IFR,JJ,J1,J2,J
      INTEGER IST,NCB,JPOS,IPSPIV,IIRHS,IRHS
      INTEGER IDES, NROW
      PARAMETER (IDES = 6)
      DOUBLE PRECISION W1
      DOUBLE PRECISION ALPHA,ONE
      PARAMETER (ONE=1.0D0, ALPHA=-1.0D0)
C
C
      EXTERNAL DCOPY , DGEMV , DGEMM , DTRSV , DTRSM 
C
      DO 110 IBLK=NBLK,1,-1
C
        IPOS  = PTLUST(IBLK)
        NCOL = IW(IPOS+2)
        NPIV  = IW(IPOS+3)
        IF (NPIV.EQ.0) GO TO 110
        APOS = IW(IPOS+4) 
        NROW = IW(IPOS+5) 
        IPOS = IPOS + (IDES-1)
C
        IF ((NRHS.EQ.1).AND.
     *     ((NPIV.LT.10).OR.(NCOL.LT.16))) THEN
C
C
          JPOS = IPOS + NPIV + NROW
          J2   = IPOS + NROW + NCOL
          APIV = APOS + (NCOL+1)*(NPIV-1) 
          DO 50 IPIV=NPIV,1,-1
           IPSPIV = JPOS - NROW
           IIRHS  = IW(IPSPIV)
           W1     = RHS(IIRHS,NRHS)
           J1     = JPOS + 1
           IF (J1.LE.J2) THEN
            K = APIV + 1
            DO 40 J=J1,J2
             IRHS = IW(J)
             W1   = W1 - A(K)*W2(IRHS,NRHS)
             K    = K + 1
   40       CONTINUE
           ENDIF
           IIRHS     = IW(JPOS)
           W2(IIRHS,NRHS) = W1/A(APIV)
           JPOS      = JPOS - 1
           APIV      = APIV - NCOL - 1
   50     CONTINUE
C
        ELSE
C
        IF (NRHS.EQ.1) THEN
C
          J1 = IPOS +  1
          J2 = IPOS +  NPIV
          IFR = 0
          DO 10 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            W(1,IFR) = RHS(J,1)
   10     CONTINUE
          IF (NCOL.GT.NPIV) THEN
           J1 = IPOS + NROW + NPIV + 1
           J2 = IPOS + NROW + NCOL
           DO 20 JJ=J1,J2
             J = IW(JJ)
             IFR = IFR + 1
             W(1,IFR) = W2(J,1)
   20      CONTINUE
           NCB   = NCOL - NPIV
           IST   = APOS + NPIV
           CALL DGEMV ('T',NCB,NPIV, ALPHA, A(IST),NCOL,
     *            W(1,NPIV+1),1,ONE, W(1,1), 1)
          ENDIF
C
          CALL DTRSV ('L','T','N',NPIV,A(APOS),NCOL,
     *           W(1,1),1)
C
          IFR = 0
          J1 = IPOS + NROW + 1
          J2 = IPOS + NROW + NPIV
          DO 30 JJ=J1,J2
            J     = IW(JJ)
            IFR   = IFR + 1
            W2(J,1) = W(1,IFR)
   30     CONTINUE
      ELSE
          J1 = IPOS +  1
          J2 = IPOS +  NPIV
          IFR = 0
          DO 60 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS, RHS(J,1),LRHS,W(1,IFR),1)
   60     CONTINUE
          IF (NCOL.GT.NPIV) THEN
           J1 = IPOS + NROW + NPIV + 1
           J2 = IPOS + NROW + NCOL
           DO 70 JJ=J1,J2
             J = IW(JJ)
             IFR = IFR + 1
             CALL DCOPY (NRHS, W2(J,1),N,W(1,IFR),1)
   70      CONTINUE
           NCB   = NCOL - NPIV
           IST   = APOS + NPIV
           CALL DGEMM ('N','N',NRHS, NPIV,NCB,ALPHA,
     *       W(1,NPIV+1),NRHS,A(IST),NCOL,ONE, W(1,1),NRHS)
          ENDIF
C
          CALL DTRSM ('R','L','N','N',NRHS,NPIV,ONE,
     *          A(APOS),NCOL,W(1,1),NRHS)
C
          IFR = 0
          J1 = IPOS + NROW + 1
          J2 = IPOS + NROW + NPIV
          DO 80 JJ=J1,J2
            J     = IW(JJ)
            IFR   = IFR + 1
            CALL DCOPY (NRHS, W(1,IFR),1,W2(J,1),N)
   80     CONTINUE
      ENDIF
       ENDIF
  110 CONTINUE
C
      RETURN
      END
      SUBROUTINE MA41TD(A, LA, IW, LIW, W, MAXFRT, RHS,
     *              LRHS,NRHS, PTLUST, NBLK)
      INTEGER LA,LIW,MAXFRT, LRHS,NRHS,NBLK
      INTEGER PTLUST(NBLK), IW(LIW)
      DOUBLE PRECISION A(LA), RHS(LRHS,NRHS), W(MAXFRT,NRHS)
C
C
C
      INTEGER APOS, APOS1,IBLK,IPOS,NCOL,IFR
      INTEGER JJ,J1,J2,J,NCB,NPIV
      INTEGER IDES, NROW
      PARAMETER (IDES = 6)
      DOUBLE PRECISION ALPHA, ONE
      PARAMETER (ONE=1.0D0, ALPHA=-1.0D0)
C
C
      EXTERNAL DCOPY ,DGEMV ,DGEMM ,DTRSV
C
      DO 70 IBLK=1,NBLK
        IPOS = PTLUST(IBLK) 
        NCOL = IW(IPOS+2)
        NPIV = IW(IPOS+3)
        IF (NPIV.EQ.0) GO TO 70
        APOS = IW(IPOS+4)
        NROW = IW(IPOS+5)
        J1 = IPOS + IDES + NROW 
        J2 = J1 + NCOL -1
C
C
        IFR = 0
        IF (NRHS.EQ.1) THEN
          DO 10 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            W(IFR,NRHS) = RHS(J,NRHS)
   10     CONTINUE
        ELSE
          DO 15 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS, RHS(J,1),LRHS,W(IFR,1),MAXFRT)
   15     CONTINUE
        ENDIF
        IF (NRHS.EQ.1) THEN
           CALL DTRSV ('L','N','N', NPIV, A(APOS), NCOL,
     *         W(1,1),NRHS)
        ELSE
           CALL DTRSM ('L','L','N','N',NPIV,NRHS,ONE,
     *         A(APOS),NCOL,W(1,1),MAXFRT)
        ENDIF
        IF (NPIV.LT.NCOL) THEN
           APOS1 = APOS + NPIV
           NCB   = NCOL - NPIV
           IF (NRHS.EQ.1) THEN
             CALL DGEMV ('N', NCB, NPIV, ALPHA, A(APOS1),
     *         NCOL, W(1,1), NRHS, ONE, W(NPIV+1,1), NRHS)
           ELSE
             CALL DGEMM ('N','N',NCOL-NPIV,NRHS,NPIV,ALPHA,
     *              A(APOS1),NCOL, W(1,1),MAXFRT, ONE,
     *              W(NPIV+1,1),MAXFRT)
           ENDIF
        ENDIF
        IFR = 0
        IF (NRHS.EQ.1) THEN
          DO 40 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            RHS(J,NRHS) = W(IFR,NRHS)
   40     CONTINUE
        ELSE
          DO 45 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS,W(IFR,1),MAXFRT,RHS(J,1),LRHS)
   45     CONTINUE
        ENDIF
   70 CONTINUE
      RETURN
      END
      SUBROUTINE MA41UD(N, A, LA, IW, LIW, W, MAXFRT, RHS,
     *        LRHS, NRHS, PTLUST, NBLK, W2)
C
      INTEGER N,LA,LIW,MAXFRT,NRHS,LRHS,NBLK
      DOUBLE PRECISION A(LA), RHS(LRHS,NRHS), W(MAXFRT,NRHS), W2(N,NRHS)
      INTEGER PTLUST(NBLK), IW(LIW)
C
C
C
      INTEGER APOS, IBLK,IPOS,NCOL,IFR
      INTEGER JJ,J1,J2,J,IST,NPIV, NCB
      INTEGER IDES, NROW
      PARAMETER (IDES = 6)
      DOUBLE PRECISION ALPHA, ONE
      PARAMETER (ONE=1.0D0, ALPHA=-1.0D0)
C
C
      EXTERNAL DCOPY , DGEMV ,DGEMM ,DTRSV
C
      DO 110 IBLK=NBLK,1,-1
C
        IPOS = PTLUST(IBLK)
        NCOL = IW(IPOS+2)
        NPIV = IW(IPOS+3)
        IF (NPIV.EQ.0) GO TO 110
        APOS = IW(IPOS+4) 
        NROW = IW(IPOS+5) 
        IPOS = IPOS + (IDES-1)
C
C
        J1 = IPOS + 1 + NROW
        J2 = IPOS + NROW + NPIV 
        IFR = 0
        IF (NRHS.EQ.1) THEN
          DO 10 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            W(IFR,NRHS) = RHS(J,NRHS)
 10       CONTINUE
        ELSE
          DO 11 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS,RHS(J,1),LRHS,W(IFR,1),MAXFRT)
   11     CONTINUE
        ENDIF
        IF (NROW.GT.NPIV) THEN
          J1 = IPOS + NPIV + 1
          J2 = IPOS + NROW
          IF (NRHS.EQ.1) THEN
            DO 20 JJ=J1,J2
              J = IW(JJ)
              IFR = IFR + 1
              W(IFR,NRHS) = W2(J,NRHS)
   20       CONTINUE
          ELSE
            DO 25 JJ=J1,J2
              J = IW(JJ)
              IFR = IFR + 1
              CALL DCOPY (NRHS,W2(J,1),N,W(IFR,1),MAXFRT)
   25       CONTINUE
          ENDIF
          NCB   = NROW - NPIV
          IST   = APOS + NPIV*NCOL
          IF (NRHS.EQ.1) THEN
              CALL DGEMV ('N',NPIV,NCB, ALPHA, A(IST),NPIV,
     *           W(NPIV+1,1),1,ONE, W(1,1), 1)
          ELSE
              CALL DGEMM ('N','N',NPIV,NRHS,NCB,ALPHA,
     *              A(IST),NPIV,W(NPIV+1,1),MAXFRT,
     *              ONE, W(1,1), MAXFRT)
          ENDIF
        ENDIF
C
        IF (NRHS.EQ.1) THEN
           CALL DTRSV ('U','N','U',NPIV,A(APOS),NCOL,
     *         W(1,1),1)
        ELSE
           CALL DTRSM ('L','U','N','U',NPIV,NRHS,ONE,
     *         A(APOS),NCOL,W(1,1),MAXFRT)
        ENDIF
C
        IFR = 0
        J1 = IPOS + 1
        J2 = IPOS + NPIV
        IF (NRHS.EQ.1) THEN
          DO 70 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            W2(J,NRHS) = W(IFR,NRHS)
   70     CONTINUE
        ELSE
          DO 75 JJ=J1,J2
            J = IW(JJ)
            IFR = IFR + 1
            CALL DCOPY (NRHS,W(IFR,1),MAXFRT,W2(J,1),N)
   75     CONTINUE
        ENDIF
C
  110 CONTINUE
C
      RETURN
      END
        SUBROUTINE MA41VD (MTYPE, ASPK, NZ, N, IRN, ICN,
     *    RHS, RHSO, A, LA, IW, LIW, W1, IW1, PTLUST, 
     *    NSTEPS, MAXFRT, RINFO, 
     *    LSCAL, COLSCA, ROWSCA, CNTL, ICNTL, INFO)
C
C
C
C
      INTEGER INFO(20)
      INTEGER MTYPE, NZ, N, LA,LIW,NSTEPS,MAXFRT
      INTEGER PTLUST(NSTEPS), IW(LIW)
      INTEGER IRN(NZ), ICN(NZ), IW1(2*N), ICNTL(20)
      DOUBLE PRECISION A(LA), ASPK(NZ), RHS(N), 
     *     RHSO(N), W1(5*N),
     *     COLSCA(*), ROWSCA(*), SOL(1)
      DOUBLE PRECISION  RINFO(20)
      DOUBLE PRECISION  CNTL(10)
      LOGICAL LSCAL
C
C
      LOGICAL GIVSOL, LPROK
      DOUBLE PRECISION COND(2)
      INTEGER JOB,NOITER
      INTEGER MPRINT, LP, MP, NITREF
      INTEGER I,KASE,K,SOLVET,NRHS
      DOUBLE PRECISION ONE
      PARAMETER (ONE=1.0D0)
C
      EXTERNAL MA41CD, MA41QD, MA41WD
C
      MPRINT = ICNTL(3)
      LP     = ICNTL(1)
      MP     = ICNTL(2)
      NITREF = ICNTL(10)
      JOB    = ICNTL(11)
      LPROK  = (LP.GT.0)
      NRHS = 1
C
C
        IF ((MPRINT.GE.0).AND.(NITREF.GT.0)) THEN
              WRITE(MPRINT,99992) 
              WRITE(MPRINT,99995)
     *    'Maximum number of steps                   =',NITREF
        ENDIF
        DO 10 I=1,N
          W1(N+I) = ONE
  10    CONTINUE
        KASE   = 0
C
C
C
C
 1012   CONTINUE
C
         IF (MTYPE.EQ.1) THEN
            CALL MA41WD(ASPK, NZ, N, IRN, ICN, RHS, RHSO,
     *             W1(1), W1(N+1), W1(2*N+1), IW1, KASE, 
     *             RINFO(7), RINFO(9), JOB,
     *             COND, NITREF, NOITER, CNTL(2))
         ELSE
            CALL MA41WD(ASPK, NZ, N, ICN, IRN, RHS, RHSO,
     *             W1(1), W1(N+1), W1(2*N+1), IW1, KASE, 
     *             RINFO(7), RINFO(9), JOB,
     *             COND, NITREF, NOITER, CNTL(2))
         ENDIF
         IF (KASE.GT.0) THEN
           IF (MTYPE.EQ.1) THEN
             SOLVET = KASE -1
           ELSE
             SOLVET = KASE
           ENDIF
           IF (SOLVET.EQ.1) THEN
C
C
C
            IF (LSCAL) THEN
             DO 555 K=1,N
              W1(K)     = W1(K)*ROWSCA(K)
 555         CONTINUE
            ENDIF
            CALL MA41CD(N,NRHS,A,LA,IW,LIW,W1(2*N+1),MAXFRT,
     1          W1(1),N,PTLUST,NSTEPS,W1(3*N+1),SOLVET,ICNTL)
C
C
            IF (LSCAL) THEN
             DO 556 K=1,N
              W1(K)     = W1(K)*COLSCA(K)
 556         CONTINUE
            ENDIF
           ELSE
C
C
C
C
            IF (LSCAL) THEN
             DO 557 K=1,N
              W1(K)     = W1(K)*COLSCA(K)
 557         CONTINUE
            ENDIF
            CALL MA41CD(N,NRHS,A,LA,IW,LIW,W1(2*N+1),MAXFRT,
     1         W1(1),N,PTLUST,NSTEPS,W1(3*N+1),SOLVET,ICNTL)
C
C
            IF (LSCAL) THEN
             DO 558 K=1,N
              W1(K)     = W1(K)*ROWSCA(K)
 558         CONTINUE
            ENDIF
           ENDIF
           GO TO 1012
         ELSEIF (KASE.LT.0) THEN
           INFO(1) = INFO(1) + 8
         ENDIF
C
C
C
C
       INFO(15) = NOITER
       IF ((MPRINT.GE.0).AND.(NITREF.GT.0)) THEN
          WRITE(MPRINT,99994)
          WRITE(MPRINT,99995) 
     *    'Number of steps of iterative refinement =',NOITER
          WRITE(MPRINT,99993)
       ENDIF
C
C
       IF (ICNTL(11).GT.0) THEN
        IF ((MPRINT.GE.0).AND.(NITREF.GT.0)) WRITE(MPRINT,99990)
        IF ((MPRINT.GE.0).AND.(NITREF.LE.0)) WRITE(MPRINT,99991)
        GIVSOL = .FALSE.
        CALL MA41QD(MTYPE,INFO(1),N,NZ,ASPK,IRN,ICN,RHSO,RHS,
     *     W1(1),W1(N+1),GIVSOL,SOL,RINFO(4),RINFO(5),RINFO(6), 
     *     MPRINT, CNTL, ICNTL)
        IF (MPRINT.GE.0) THEN
          WRITE(MPRINT, 2100) 
     *    'RINFO(7):componentwise scaled residual(w1) =',RINFO(7)
          WRITE(MPRINT, 2100) 
     *    '-----(8):---------------------------- (w2) =',RINFO(8)
          WRITE(MPRINT, 2100) 
     *    '-----(9):Upper bound error ................=',RINFO(9)
          WRITE(MPRINT, 2100) 
     *    'Condition number (1) ......................=',COND(1)
          WRITE(MPRINT, 2100) 
     *    'Condition number (2) ......................=',COND(2)
        ENDIF
       ENDIF
 500  RETURN
 2100 FORMAT(A44,1P,D9.2)
99990 FORMAT (//'Error analysis after iterative refinement')
99991 FORMAT (//'Error analysis')
99992 FORMAT (//'Begin iterative refinement')
99993 FORMAT (/'End   iterative refinement')
99994 FORMAT (/'Statistics after iterative refinement')
99995 FORMAT(A42,I4)
      END
       SUBROUTINE MA41WD ( A, NZ, N, IRN, ICN, RHS, X,
     *                    Y, D, W, IW, KASE, OMEGA, ERX, JOB, 
     *                    COND, MAXIT, NOITER, ARRET)
C
C
C
C
C
C
C
      INTEGER NZ, N, KASE
      INTEGER IW(N,2), JOB
      INTEGER IRN(NZ), ICN(NZ)
      DOUBLE PRECISION A(NZ), RHS(N)
      DOUBLE PRECISION X(N), Y(N), D(N), W(N,3)
      INTEGER MAXIT, NOITER
      DOUBLE PRECISION COND(2), OMEGA(2)
C
C
C
C
      DOUBLE PRECISION CGCE, CTAU, ARRET
      PARAMETER (CTAU = 1.0D3, CGCE=0.20D0)
C
C
      LOGICAL LCOND1, LCOND2
      INTEGER IFLAG, JUMP, I, IMAX
      DOUBLE PRECISION ERX, DXMAX, DXIMAX 
      DOUBLE PRECISION CONVER, DD, OM1, OM2, 
     *     TAU, ZERO, ONE
      PARAMETER (ZERO=0.0D0, ONE = 1.0D0)
      DOUBLE PRECISION OLDOMG(2)
      INTEGER IDAMAX 
      EXTERNAL MA41XD, MA41YD, MA41PD, MC51BD, IDAMAX 
C
      INTRINSIC     ABS, MAX
C
      SAVE LCOND1, LCOND2, JUMP,  DXIMAX, DXMAX, CONVER, 
     *     OM1, OLDOMG, IFLAG
C
C
      IF ( KASE .EQ. 0 ) THEN
        LCOND1  = .FALSE.
        LCOND2  = .FALSE.
        COND(1) = ONE
        COND(2) = ONE
        ERX    = ZERO
        OM1    = ZERO
        IFLAG  = 0
        NOITER = 0
        JUMP   = 1
C
C
        CALL MA41XD ( A, NZ, N, IRN, W(1,2) )
      ENDIF
C
C
      GO TO ( 1000, 2000, 3000, 4000 ) JUMP
C
C
 2000   CONTINUE
C
C
        DO 110 I=1,N
          X(I) = X(I) + Y(I)
  110   CONTINUE
      IF ( NOITER .GT. MAXIT ) THEN
C
C
        IFLAG  = IFLAG+8
        GO TO 150
      ENDIF
C
C
 1000 CONTINUE
C
C
        IMAX = IDAMAX  ( N, X, 1 )
        DXMAX = ABS(X(IMAX))
C
C
        CALL MA41YD ( A, NZ, N, IRN, ICN, RHS, X, Y, W )
C
C
        OMEGA(1) = ZERO
        OMEGA(2) = ZERO
        DO 90 I=1,N
          TAU = ( DBLE(W(I,2))*DXMAX + ABS(RHS(I)) ) * N * CTAU
          DD  = DBLE(W(I,1)) + ABS(RHS(I))
          IF ( ( DD + TAU ) .GT. TAU ) THEN
            OMEGA(1) = MAX(OMEGA(1),ABS(Y(I)/DD))
            IW(I,1) = 1
          ELSE
            IF ( TAU .GT. ZERO ) THEN
              OMEGA(2) = MAX(OMEGA(2),ABS(Y(I)/
     &        (DD+DBLE(W(I,2))*DXMAX)))
            ENDIF
            IW(I,1) = 2
          ENDIF
   90   CONTINUE
C
C
        OM2 = OMEGA(1) + OMEGA(2)
        IF ( ( OM2 + ONE ) .LE. ONE ) GO TO 150
        IF ( OM2 .LE. ARRET ) GO TO 150
        IF ( MAXIT .EQ. 0 ) GO TO 150
C
C
        IF ( NOITER .GT. 1 .AND. OM2 .GT. OM1*CGCE ) THEN
          CONVER = OM2 / OM1
          IF ( OM2 .GT. OM1 ) THEN
            OMEGA(1) = OLDOMG(1)
            OMEGA(2) = OLDOMG(2)
            DO 130 I = 1, N
              X(I) = W(I,3)
  130       CONTINUE
          ENDIF
          GO TO 150
        ENDIF
        DO 120 I = 1, N
          W(I,3) = X(I)
  120   CONTINUE
        OLDOMG(1) = OMEGA(1)
        OLDOMG(2) = OMEGA(2)
        OM1 = OM2
C
C
        NOITER = NOITER + 1
        KASE   = 2
        JUMP   = 2
        RETURN
C
C
  150 KASE = 0
      IF ( JOB .LE. 0 ) GO TO 160
C
C
      DO 100 I = 1, N
        IF ( IW(I,1) .EQ. 1 ) THEN
          W(I,1) = W(I,1) + ABS( RHS(I) )
          W(I,2) = DBLE(ZERO)
          LCOND1 = .TRUE.
        ELSE
          W(I,2) = W(I,2) * DXMAX + W(I,1)
          W(I,1) = DBLE(ZERO)
          LCOND2 = .TRUE.
        ENDIF
  100 CONTINUE
C
C
      DO 200 I = 1, N
          W(I,3) = X(I) * D(I)
  200 CONTINUE
      IMAX = IDAMAX  ( N, W(1,3), 1 )
      DXIMAX = ABS(W(IMAX,3))
C
C
C
      IF ( .NOT. LCOND1 ) GO TO 155
 300    CALL MC51BD ( N, KASE, Y, COND(1), W(1,3), IW(1,2) )
        IF (KASE .EQ. 0) GO TO 500
        IF (KASE .EQ. 1)  CALL MA41PD ( N, Y, D )
        IF (KASE .EQ. 2)  CALL MA41PD ( N, Y, W )
          JUMP = 3
          RETURN
C
C
 3000     CONTINUE
        IF (KASE .EQ. 1)  CALL MA41PD ( N, Y, W )
        IF (KASE .EQ. 2)  CALL MA41PD ( N, Y, D )
        GO TO 300
 500  IF ( DXIMAX .GT. ZERO )    COND(1) = COND(1) / DXIMAX
      ERX = OMEGA(1) * COND(1)
C
C
 155  IF ( .NOT. LCOND2 ) GO TO 160
      KASE = 0
 400    CALL MC51BD ( N, KASE, Y, COND(2), W(1,3), IW(1,2) )
        IF (KASE .EQ. 0) GO TO  800
        IF (KASE .EQ. 1)  CALL MA41PD ( N, Y, D )
        IF (KASE .EQ. 2)  CALL MA41PD ( N, Y, W(1,2) )
          JUMP = 4
          RETURN
C
C
 4000     CONTINUE
        IF (KASE .EQ. 1)  CALL MA41PD ( N, Y, W(1,2) )
        IF (KASE .EQ. 2)  CALL MA41PD ( N, Y, D )
        GO TO 400
  800 IF ( DXIMAX .GT. ZERO )    THEN
        COND(2) = COND(2) / DXIMAX
      ENDIF
      ERX = ERX + OMEGA(2) * COND(2)
C
C
  160 KASE = -IFLAG
      RETURN
      END
      SUBROUTINE MA41XD(A, NZ, N, IRN, Z)
      INTEGER NZ, N, I, K
      INTEGER IRN(NZ)
      DOUBLE PRECISION A(NZ), Z(N) 
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO = 0.0D0)
C
      INTRINSIC     ABS
C
C
      DO 100 I = 1, N
        Z(I) = DBLE(ZERO)
  100 CONTINUE
      DO 300 K = 1, NZ
        I = IRN(K)
        IF (I.GE.1 .AND. I.LE.N) Z(I) = Z(I) + ABS(A(K))
  300 CONTINUE
      RETURN
      END
      SUBROUTINE MA41YD(A, NZ, N, IRN, ICN, RHS, X, R, W)
      INTEGER NZ, N, I, K, J
      INTEGER IRN(NZ), ICN(NZ)
      DOUBLE PRECISION A(NZ), RHS(N), X(N), R(N), W(N), D
      DOUBLE PRECISION  ZERO
C
      INTRINSIC ABS
      PARAMETER (ZERO = 0.0D0)
C
C
      DO 100 I=1,N
        R(I) = RHS(I)
        W(I) = DBLE(ZERO)
  100 CONTINUE
      DO 300 K = 1, NZ
        I = IRN(K)
        J = ICN(K)
        IF (I.GT.N .OR. J.GT.N .OR. I.LT.1 .OR. J.LT.1) GO TO 300
        D = A(K)*X(J)
        R(I) = R(I) - D
        W(I) = W(I) + ABS(D)
  300 CONTINUE
      RETURN
      END
      SUBROUTINE MA41ZD(N, NZ, NSTEPS, A, LA, IW, LIW, NA, NE,
     * NSTK, MAXFRT, IFLAG, IERROR, ND, FILS, FRERE, PTRARW, PTRAIW,
     * PTRAST, PTRIST, PTLUST, TLKJ, PERMW,NPROCS, ITLOC, 
     * NIRBDU, IPTA, IPOOL, LPOOL, IPOOLB, 
     * UULOC, ICNTL, INFO, RINFO, KEEP)
C
C
C
C
      INTEGER NBUD
      PARAMETER(NBUD=29)
C
C
      INTEGER N, LIW, LA, IPTA(NBUD)
      INTEGER NZ, NSTEPS, LPOOL, KEEP(50)
      DOUBLE PRECISION A(LA)
      INTEGER IW(LIW)
      INTEGER NA(N), NE(N), NSTK(N), MAXFRT, 
     *        IFLAG, IERROR, ND(N), FILS(N), FRERE(N),
     *        PTRARW(N), PTRAIW(N),PTLUST(NSTEPS),
     *        PTRAST(N), PTRIST(N), TLKJ(N), PERMW(N),
     *        NPROCS, ITLOC(N,NPROCS) 
      INTEGER INFO(20), IPOOL(LPOOL), IPOOLB(N), 
     *        NIRBDU
      DOUBLE PRECISION  RINFO(20)
      INTEGER ICNTL(20)
      DOUBLE PRECISION  UULOC
C
C
C
      INTEGER NPROCW, ASTK, ISTEP, PERLU, NRLBDU
      INTEGER LENBUD,IPTEND
      INTEGER MPRINT,LP,MMP
      INTEGER I, ISP, LMAX, NBLEAF, MAXSZ, LFRONT, IPT
      INTEGER SIZFB, IPTOLD, IASS, LMIN, IPTINI
      INTEGER ISPSTK, ISPTOT
      LOGICAL ALOCLU,AGAIN
      DOUBLE PRECISION ZERO
C
C
C
      INTEGER LCKS(20)
      LOGICAL ENDTAG
      INTEGER NBACTI, NTOTPV, NBNODE
      INTEGER LRLU, IPTRLU, LRLUS,
     *    ISPON1, ISPON2, ISPON3, ISPON4,LENA,
     *    NBLEC, III, IIIB, LEAF, LEAFB, NBROOT
C
C
C
C
C
      INTRINSIC DBLE, INT, LOG
      PARAMETER (ZERO=0.0D0)
      EXTERNAL MC51ED 
C
      MPRINT = ICNTL(3)
      LP     = ICNTL(1)
      ASTK = LA - NZ
      IF (KEEP(4).LE.0) KEEP(4)=32
      IF (KEEP(5).LE.0) KEEP(5)=16
      IF (KEEP(6).LE.0) KEEP(6)=24
      IF (KEEP(3).LE.KEEP(4)) KEEP(3)=KEEP(4)*2
      IF (NPROCS.EQ.1) THEN
         ISPON1 = 99999
         ISPON2 = 99999
         ISPON3 = 99999
         ISPON4 = 99999
      ELSE
         ISPON1 = KEEP(7)
         ISPON2 = KEEP(8)
         ISPON3 = KEEP(9)
         ISPON4 = KEEP(10)
         IF (ISPON2.LE.0) ISPON2 = 16
         IF (ISPON4.LE.0) ISPON4 = 16
         IF (ISPON1.LE.ISPON2) ISPON1 = ISPON2*2
         IF (ISPON3.LE.ISPON4) ISPON3 = ISPON4*2
      ENDIF
      ENDTAG = .FALSE.
C
      NBACTI = 0
      NBNODE = 0
C
      NPROCW = NPROCS
C
C
      INFO(9)   = 1
      INFO(10)  = 1
      MAXFRT = 0
      ALOCLU = .FALSE.
      AGAIN  = .FALSE.
      IF (NPROCS.EQ.1) THEN
        LRLU     = ASTK
        IPTRLU   = LRLU
C
        ISPSTK = ASTK
        ISPTOT = ASTK
C
        NRLBDU   = LRLU
        PERLU    = 0
        SIZFB  = 0
        LENA   = 0
        LENBUD = 0
      ELSE
      PERLU  = KEEP(12)
C
C
      IF ((LA.GT.4*KEEP(30)).AND.(PERLU.NE.0)) THEN
C
C
          PERLU = 200
          IF (LA.GT.10*KEEP(30)) PERLU = 400
          PERLU = MAX(PERLU,KEEP(12))
      ENDIF
      NRLBDU   = KEEP(16) + PERLU*(KEEP(16)/100)
      LRLU   = NRLBDU 
      IPTINI = NRLBDU
      IPTRLU = IPTINI
      LRLUS  = LRLU
      NBLEC  = 0
      IF (KEEP(2).LE.4) THEN
         LENBUD = -1
      ELSE
         LENBUD = KEEP(2)
      ENDIF
      DO 9 I=1,NBUD
        IPTA(I)=0
   9  CONTINUE
C
      MAXSZ  = KEEP(27)*KEEP(27)+3
      LENA   =  MAXSZ/16 +3
      ISP    = ASTK - NRLBDU
      NPROCW = MIN0(NPROCW,MAX(1,ISP/MAXSZ))
      IF (LENBUD.GT.4) THEN
        LMAX   = INT(LOG(DBLE(LENBUD+1))/LOG(2.0))
        LENBUD = 2**LMAX
        ISP    = MIN0(ASTK - NRLBDU ,LENBUD)
      ENDIF
      IF (ISP.NE.LENBUD) THEN
        LMAX = INT(LOG(DBLE(ISP))/LOG(2.0))
      ENDIF
       LMAX = MIN0(NBUD-1,LMAX)
       A(NRLBDU+1) = DBLE(LMAX)
       IPTA(LMAX) = NRLBDU+1
       A(NRLBDU+2) = 0
       A(NRLBDU+3) = 0
       LENBUD = 2**LMAX
       LFRONT =  INT(LOG(DBLE(MAXSZ+1))/LOG(2.0))  + 1
       LMIN   = LFRONT+INT(LOG(DBLE(NPROCS+1))/LOG(2.0))
C
       IF ((LENBUD.LT.2*NRLBDU).OR.(LMAX.LT.LMIN+1)) ALOCLU=.TRUE.
C
       IF (LMAX.LT.LMIN)  THEN
         LENA   = MAX (LENA, (ASTK-NRLBDU-LENBUD)/NPROCS)
         LENA   = MIN0(MAXSZ+KEEP(12)*(MAXSZ/100),LENA)
       ELSE
         IF (LENA*(NSTEPS/2+1).LT.
     *                      (ASTK-NRLBDU-LENBUD)) 
     *     LENA = (ASTK-NRLBDU-LENBUD)/(NSTEPS/2+1)
       ENDIF
C
       LENA   = MIN0(ASTK-NRLBDU-LENBUD,LENA)
       IF (LMAX.LT.LMIN) THEN
        IF ((ICNTL(2).GE.0).AND.(ICNTL(4).GE.2))  THEN
         MMP = ICNTL(2)
         WRITE(MMP,'(/A)') 'Warning from factorization phase:'
         WRITE(MMP,'(A)') 
     *     'The size of the real working array might be increased'
         WRITE(MMP,'(A)') 
     *     'to improve performance'
        ENDIF
        IFLAG  = IFLAG+4
        IERROR = 2**LMIN-2**LMAX+1
        ALOCLU = .TRUE.
        IF (LMAX.LT.LFRONT+1) THEN
         LENBUD = 0
         IPTA(LMAX) = 0
         LMAX = 0
         AGAIN  = .TRUE.
        ENDIF
        IPTEND = NRLBDU + LENBUD + 1
        IPT   = IPTEND
        SIZFB = ASTK - IPT +1
        IF (LENBUD.EQ.0) THEN
         IF (SIZFB.GE.(MAXSZ+KEEP(12)*(MAXSZ/100)) ) THEN
            LENA = MAXSZ+KEEP(12)*(MAXSZ/100)
         ELSE
            LENA = SIZFB
         ENDIF
         LENA   = MAX(LENA,SIZFB/NSTEPS)
         LENA   = MAX(LENA,SIZFB/NPROCS)
         NPROCW = MAX(1,SIZFB/LENA)
         NPROCW = MIN0(NPROCS,NPROCW)
C
       ENDIF
C
      ENDIF 
C
C
      IPTEND     = NRLBDU + LENBUD + 1
      SIZFB      = ASTK - IPTEND +1
      LENA       = MIN(LENA,SIZFB)
      IF (LENA.GT.0) THEN
       IPT   = IPTEND
       IF (IPT+LENA-1.LE.ASTK) THEN
        IPTA(NBUD) = IPT
        IPTOLD = 0
 237    A(IPT) = DBLE(LENA)
        A(IPT+1) =DBLE(IPTOLD)
        A(IPT+2) = DBLE(IPT+LENA)
        IPTOLD = IPT
        IPT = IPT + LENA
        IF (IPT+LENA-1.LE.ASTK) GO TO 237
        A(IPTOLD+2) = 0
       ENDIF
      ENDIF
      IF (UULOC.EQ.ZERO) ALOCLU = .TRUE.
      ENDIF
      KEEP(18) = NRLBDU
      KEEP(19) = LENBUD
      KEEP(20) = SIZFB
      KEEP(21) = LENA
C
      ISTEP  = 0
      NTOTPV = 0
C
C
      DO 11 I=1,N
        NSTK(I) = NE(I)
 11   CONTINUE
      IF (N.EQ.1) THEN
        NBROOT = 1
        NBLEAF        = 1
        IPOOL(1)      = 1
      ELSEIF (NA(N).LT.0) THEN
        NBLEAF = N
        NBROOT = N
        IPOOL(N) = -NA(N)-1
        DO 12 I=1,NBLEAF-1
           IPOOL(I) = NA(I)
 12     CONTINUE
      ELSEIF (NA(N-1).LT.0) THEN
        NBLEAF = N-1
        NBROOT = NA(N)
        IPOOL(NBLEAF) = -NA(N-1)-1
        IF (NBLEAF-1.GT.0) THEN
         DO 13 I=1,NBLEAF-1
            IPOOL(I) = NA(I)
 13      CONTINUE
        ENDIF
      ELSE
        NBLEAF = NA(N-1)
        NBROOT = NA(N)
        DO 14 I = 1,NBLEAF
           IPOOL(I) = NA(I)
 14     CONTINUE
      ENDIF
      LEAF   = NBLEAF+1
      LEAFB  = 1
C
C
C
      III = 1
      IIIB= 1
      NPROCW = MIN0(NPROCW,MIN0(ISPON2,ISPON4))
      IF ((MPRINT.GE.0).AND.(NPROCS.GT.NPROCW))
     *                WRITE(MPRINT,99980) NPROCW
      DO 600 IASS=1,NPROCS
        CALL MC51ED(NPROCS,NPROCW,N,IW,LIW,A,LA,NSTK,
     *         PERMW,IFLAG,ND,FILS,FRERE,MAXFRT,
     *         NTOTPV,PTRIST,PTRAST,PTRARW,PTRAIW,
     *         IPTA,TLKJ,ALOCLU,AGAIN,ITLOC(1,IASS),
     *         IERROR, IPOOL, LPOOL, IPOOLB, N,
     *         NIRBDU,NRLBDU,LENBUD,
     *         LENA, IPTEND, RINFO,LCKS,
     *         ISPON1,ISPON2,ISPON3,ISPON4,NBNODE,NBACTI,
     *         ENDTAG,INFO(9),INFO(10),LRLU,IPTRLU, IPTINI, 
     *         LRLUS, NBLEC, III, IIIB, LEAF, LEAFB, NBROOT,
     *         UULOC,ICNTL,PTLUST,NSTEPS,ISTEP,INFO,KEEP,
     *         ISPTOT, ISPSTK)
 600  CONTINUE
      IF (NBNODE.LE.-1) THEN
         IF (MPRINT.GE.0) THEN
           WRITE(MPRINT,99981) RINFO(2)+RINFO(3)
         ENDIF
         NPROCW = 1
         ISPON1 = 9999
         ISPON2 = 9999
         ISPON3 = 9999
         ISPON4 = 9999
         NBNODE = 0
         CALL MC51ED(NPROCS,NPROCW,N,IW,LIW,A,LA,NSTK,
     *         PERMW,IFLAG,ND,FILS,FRERE,MAXFRT,
     *         NTOTPV,PTRIST,PTRAST,PTRARW,PTRAIW,
     *         IPTA,TLKJ,ALOCLU,AGAIN,ITLOC(1,1),
     *         IERROR, IPOOL, LPOOL, IPOOLB, N,
     *         NIRBDU,NRLBDU,LENBUD,
     *         LENA, IPTEND, RINFO,LCKS,
     *         ISPON1,ISPON2,ISPON3,ISPON4,NBNODE,NBACTI,
     *         ENDTAG,INFO(9),INFO(10),LRLU,IPTRLU, IPTINI,
     *         LRLUS, NBLEC, III, IIIB, LEAF, LEAFB, NBROOT,
     *         UULOC,ICNTL,PTLUST,NSTEPS,ISTEP,INFO,KEEP,
     *         ISPTOT, ISPSTK)
      ENDIF
C
C
      INFO(9)  = INFO(9)  - 1 + KEEP(22)
      INFO(10) = INFO(10) - 1
C
      IF (IFLAG.EQ.-10) IERROR = NTOTPV
      IF (IFLAG.LT.0) GOTO 500
      IF (NTOTPV.NE.N) THEN
        IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) THEN
         WRITE(LP,'(A)') 
     *     'Error total number of pivots is not equal to'
         WRITE(LP,'(A)') 
     *     'the order of the matrix '
        ENDIF
        IFLAG = -10
        IERROR = NTOTPV
      ENDIF
  500 RETURN
99980 FORMAT('Maximum number of concurrent nodes            =',I12)
99981 FORMAT('Number of operations before switch: ',1PD10.3)
      END
C***********************************************************************
C
C
C    MA41_NEW VERSION 1
C    This Version generated on October 30th 2000
C
C     COPYRIGHT P. R. Amestoy( ENSEEIHT ), I. S. Duff( CERFACS/RAL ),
C               and C. Puglisi 
C
C
C************************************************************************

C
C
C
C
       SUBROUTINE MC51AD (N, NZ, NSCA, ASPK, IRN, ICN, 
     *                    COLSCA, ROWSCA, 
     *                    S, MAXS, ICNTL, INFO)
C
      INTEGER N, NZ, NSCA, MAXS
      INTEGER IRN(NZ), ICN(NZ)
      INTEGER ICNTL(20), INFO(20)
      DOUBLE PRECISION    ASPK(NZ), COLSCA(*), ROWSCA(*)
      DOUBLE PRECISION    S(MAXS)
      INTEGER MPRINT,LP, MP
      INTEGER ISPW1, IWNOR
      INTEGER I, K, ITOT
      LOGICAL PROK
      DOUBLE PRECISION ONE
      PARAMETER (ONE=1.0D0)
      EXTERNAL MC51VD, MC51WD, MC51XD, MC51YD
C
      LP     = ICNTL(1)
      MP     = ICNTL(2)
      MPRINT = ICNTL(3)
      PROK   = (MPRINT.GE.0)
      IF (PROK) WRITE(MPRINT,101)
 101    FORMAT(/'****** Scaling of original matrix '/)
        IF (NSCA.EQ.1) THEN
         IF (PROK)
     *    WRITE (MPRINT,'(A)') 'Diagonal scaling '
        ELSEIF (NSCA.EQ.2) THEN
         IF (PROK)
     *   WRITE (MPRINT,'(A)') 'Scaling based on MC29'
        ELSEIF (NSCA.EQ.3) THEN
         IF (PROK)
     *   WRITE (MPRINT,'(A)') 'Column scaling'
        ELSEIF (NSCA.EQ.4) THEN
         IF (PROK)
     *   WRITE (MPRINT,'(A)') 'Row and column scaling'
        ELSEIF (NSCA.EQ.5) THEN
         IF (PROK)
     *   WRITE (MPRINT,'(A)') 'MC29 followed by column scaling'
        ELSEIF (NSCA.EQ.6) THEN
         IF (PROK)
     *   WRITE (MPRINT,'(A)') 'MC29 followed by row and column scaling'
        ENDIF
        DO 10 I=1,N
            COLSCA(I) = ONE
            ROWSCA(I) = ONE
 10     CONTINUE
C
C
C
C
        IF ((NSCA.EQ.5).OR.
     &      (NSCA.EQ.6))                   THEN
          ITOT = 5*N + NZ
          IF (ITOT.GT.MAXS) GOTO 400
C
C
          ISPW1 = MAXS - NZ + 1
          DO 15 K=1,NZ
           S(ISPW1+K-1) = ASPK(K)
  15      CONTINUE
        ELSE
          ISPW1 = MAXS + 1
          ITOT  = 5*N
          IF (ITOT.GT.MAXS) GOTO 400
        ENDIF
        IWNOR = ISPW1 - 5*N
C
          IF (NSCA.EQ.1) THEN
            CALL MC51VD(N,NZ,ASPK,IRN,ICN,S(IWNOR),
     *        COLSCA,ROWSCA,MPRINT)
          ELSEIF (NSCA.EQ.2) THEN
C
C
            CALL MC51WD(N,NZ,ASPK,IRN,ICN,
     *      ROWSCA,COLSCA,S(IWNOR),MPRINT,MP,NSCA)
          ELSEIF (NSCA.EQ.3) THEN
            CALL MC51YD(N,NZ,ASPK,IRN,ICN,S(IWNOR),COLSCA,
     *      MPRINT)
          ELSEIF (NSCA.EQ.4) THEN
           CALL MC51XD (N,NZ,IRN,ICN,ASPK,
     *      S(IWNOR),S(IWNOR+N),COLSCA,ROWSCA,MPRINT)
          ELSEIF (NSCA.EQ.5) THEN
            CALL MC51WD(N,NZ,S(ISPW1),IRN,ICN,
     *      ROWSCA,COLSCA,S(IWNOR),MPRINT,MP,NSCA)
            CALL MC51YD(N,NZ,S(ISPW1),IRN,ICN,S(IWNOR),COLSCA,
     *          MPRINT)
          ELSEIF (NSCA.EQ.6) THEN
            CALL MC51WD(N,NZ,S(ISPW1),IRN,ICN,
     *      ROWSCA,COLSCA,S(IWNOR),MPRINT,MP,NSCA)
           CALL MC51XD (N,NZ,IRN,ICN,S(ISPW1),
     *      S(IWNOR),S(IWNOR+N),COLSCA,ROWSCA,MPRINT)
          ENDIF
      GOTO 500
C
 400  INFO(1) = -5
      INFO(2) = ITOT
      IF ((LP.GE.0).AND.(ICNTL(4).GE.1))
     * WRITE(LP,'(/A)') '*** Error: Not enough space to scale matrix'
 500  RETURN
      END
      SUBROUTINE MC51BD (N, KASE, X, EST, W, IW)
      INTEGER N, IW(N), KASE
      DOUBLE PRECISION W(N), X(N) 
      DOUBLE PRECISION EST
C
C
C
C
C
C
C
C
C
C
C
C
C
C
      INTRINSIC DBLE, ABS, NINT, SIGN
      INTEGER IDAMAX 
C
      INTEGER ITMAX
      PARAMETER (ITMAX = 5)
C
C
      INTEGER I, ITER, J, JLAST, JUMP
      DOUBLE PRECISION ALTSGN, TEMP, ZERO, ONE
      SAVE ITER, J, JLAST, JUMP
      PARAMETER (ZERO=0.0D0, ONE=1.0D0)
      EXTERNAL IDAMAX 
C
      IF (KASE .EQ. 0) THEN
         DO 10 I = 1,N
            X(I) = DBLE(ONE/DBLE(N))
   10    CONTINUE
         KASE = 1
         JUMP = 1
         RETURN
      ENDIF
C
      GOTO (100, 200, 300, 400, 500) JUMP
C
C
  100 CONTINUE
      IF (N .EQ. 1) THEN
         W(1) = X(1)
         EST = ABS(W(1))
         GOTO 510
      ENDIF
C
      DO 110 I = 1,N
         X(I) = DBLE(SIGN(ONE,DBLE(X(I))))
         IW(I) = NINT(DBLE(X(I)))
  110 CONTINUE
      KASE = 2
      JUMP = 2
      RETURN
C
C
  200 CONTINUE
      J = IDAMAX (N,X,1)
      ITER = 2
C
C
  220 CONTINUE
      DO 230 I = 1,N
         X(I) = DBLE(ZERO)
  230 CONTINUE
      X(J) = DBLE(ONE)
      KASE = 1
      JUMP = 3
      RETURN
C
C
  300 CONTINUE
C
C
      DO 310 I = 1,N
         W(I) = X(I)
  310 CONTINUE
      DO 320 I = 1,N
         IF ( NINT( SIGN(ONE,DBLE(X(I))) ) .NE. IW(I) ) GOTO 330
  320 CONTINUE
C
      GOTO 410
C
  330 CONTINUE
      DO 340 I = 1,N
         X(I) = SIGN(ONE,DBLE(X(I)))
         IW(I) = NINT(DBLE(X(I)))
  340 CONTINUE
      KASE = 2
      JUMP = 4
      RETURN
C
C
  400 CONTINUE
      JLAST = J
      J = IDAMAX (N,X,1)
      IF (   (  ABS(X(JLAST)) .NE. ABS(X(J)) ) .AND.
     +      (ITER .LT. ITMAX)   ) THEN
         ITER = ITER + 1
         GOTO 220
      ENDIF
C
C
  410 CONTINUE
      EST = ZERO
      DO 420 I = 1,N
         EST = EST + ABS(W(I))
  420 CONTINUE
C
      ALTSGN = ONE
      DO 430 I = 1,N
         X(I) = DBLE(ALTSGN * (ONE+DBLE(I-1)/DBLE(N-1)))
         ALTSGN = -ALTSGN
  430 CONTINUE
      KASE = 1
      JUMP = 5
      RETURN
C
C
  500 CONTINUE
      TEMP = ZERO
      DO 520 I = 1,N
         TEMP = TEMP + ABS(X(I))
  520 CONTINUE
      TEMP = 2.0*TEMP/DBLE(3*N)
      IF (TEMP. GT. EST) THEN
C
C
         DO 530 I = 1,N
            W(I) = X(I)
  530    CONTINUE
         EST = TEMP
      ENDIF
C
  510 KASE = 0
      RETURN
C
      END
C
      SUBROUTINE MC51C
      RETURN
      END
      SUBROUTINE MC99D
      RETURN
      END
C
C
      SUBROUTINE MC51DD(N, PERM,
     *        INTLIST, TAILLE, TEMP)
C
C
C
C
C
      INTEGER N, TAILLE
      INTEGER PERM( N ), TEMP(N)
      INTEGER INTLIST( TAILLE )
C
C
      INTEGER I, I1
      DO 5 I=1,N
       TEMP(I) = 0
 5    CONTINUE
      DO 10 I = 1, TAILLE
       I1 = INTLIST(I)
       TEMP( PERM(I1) ) = I1
 10   CONTINUE
      I1 = 0
      DO 15 I = 1,N
        IF (TEMP(I).EQ.0) GOTO 15
        I1 = I1 + 1
        INTLIST(I1) = TEMP(I)
 15   CONTINUE
      RETURN
      END 
      SUBROUTINE MC51ED(NTASKS,NPROCW,N,IW,LIW,A,LA,
     *                NSTK,PERM,IFLAG,ND,FILS,FRERE,MAXFRT,
     *                NTOTPV,PTRIST,PTRAST,PTRARW,PTRAIW,
     *                IPTA,TLKJ,ALOCLU,AGAIN,ITLOC,
     *                IERROR,IPOOL, LPOOL, IPOOLB, LPOOLB, 
     *                NIRBDU,IPTBEG,LENBUD,
     *                LENA, IPTEND,RINFO,LCKS,
     *                ISPON1,ISPON2,ISPON3,ISPON4,NBNODE,NBACTI,
     *                ENDTAG, POSFAC ,IWPOS, LRLU, IPTRLU, IPTINI, 
     *                LRLUS, NBLEC, III, IIIB, LEAF, LEAFB, NBROOT,
     *                UU, ICNTL, PTLUST, NSTEPS, ISTEP, INFO, KEEP,
     *                ISPTOT, ISPSTK)
C
C
C
      INTEGER NBUD
      PARAMETER (NBUD=29)
      INTEGER NTASKS,NPROCW,N,IFLAG,NTOTPV,MAXFRT,LA,LIW,
     *        IERROR,NIRBDU,IPTBEG,LENA, IPTEND, 
     *        NSTEPS, ISTEP, INFO(20)
      INTEGER ISPSTK, ISPTOT
      INTEGER ISPON1,ISPON2,ISPON3,ISPON4,NBNODE,NBACTI
      DOUBLE PRECISION A(LA)
      INTEGER TLKJ(N),ITLOC(N), KEEP(50)
      INTEGER IW(LIW), PERM(N), NSTK(N), IPTA(NBUD)
      INTEGER PTRARW(N), PTRAIW(N), ND(N)
      INTEGER FILS(N),FRERE(N),PTRIST(N),PTRAST(N)
      INTEGER RC,POSELT,LENBUD,ICNTL(20),PTLUST(NSTEPS)
      INTEGER LPOOL, LPOOLB, IPOOL(LPOOL), IPOOLB(LPOOLB)
      INTEGER LCKS(20)
      DOUBLE PRECISION  RINFO(20)
      LOGICAL ENDTAG
      INTEGER POSFAC,IWPOS,LRLU, IPTRLU, IPTINI, LRLUS,
     *        NBLEC, III, IIIB, LEAF, LEAFB, NBROOT
      DOUBLE PRECISION UU
      LOGICAL IOK,AGAIN,ALOCLU
      INTRINSIC MOD
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
      INTEGER I,NFRONT,NPIV,INODE,INOPV,IOLDPS
      INTEGER LKJIB,IFINB,NASS,NEL1,IROW,NPIVB
      INTEGER IN,IF,NPIVE
      INTEGER IDES 
      PARAMETER (IDES = 6)
      EXTERNAL MC51FD, MC51GD, MC51HD, MC51ID, MC51MD, MC51ND,
     *         MC51OD, MC51PD, MC51QD, MC51SD, MC51TD
      INTEGER  MAXFRW, NPVW, NOFFW, NELVAW, NCMPBW
      INTEGER  NROW, NEL2
      DOUBLE PRECISION   OPASSW, OPELIW
      LOGICAL  LASTSON
      DOUBLE PRECISION   ZERO
      PARAMETER (ZERO=0.0D0)
      DO 1234 I=1,N
       ITLOC(I)=0
 1234 CONTINUE
C
C
      MAXFRW = 0
      NPVW   = 0
      NOFFW  = 0
      NELVAW = 0
      NCMPBW  = 0
      OPASSW = ZERO
      OPELIW = ZERO
C
C
C
 123  CONTINUE
C
      IF (IFLAG.LT.0) GOTO 500
C
       IF (NBNODE.LE.-1) THEN
          GOTO 500
       ENDIF
      IF (IIIB.NE.LEAFB) THEN
        I = IIIB
        RC = 1
        IIIB = IIIB + 1
        IF (IIIB.GT.LPOOLB) IIIB = 1
      ELSE
        IF (III.NE.LEAF) THEN
          I = III
          NFRONT = ND(IPOOL(I))
          IF (NBNODE.GE.NPROCW) THEN
            RC = -1
          ELSE
            RC = 0
            III = III + 1
            IF (III.GT.LPOOL) III = 1
C
             NBNODE = NBNODE+1
          ENDIF
         ELSE
          RC = -1
         ENDIF
      ENDIF
C
      IF (RC.GE.0) THEN
         IF (RC.EQ.1) THEN
           INODE=IPOOLB(I)
         ELSE
           INODE=IPOOL(I)
         ENDIF
      ELSE
         IF (ENDTAG) GO TO 500
         GO TO 123
      ENDIF
C
      IF (INODE.GT.N) THEN
          IROW   = INODE/(N+1)
          INODE  = INODE - (N+1)*IROW
          IOLDPS = PTRIST(INODE)
          POSELT = PTRAST(INODE)
          NFRONT = IW(IOLDPS)
          NPIV   = IW(IOLDPS+1)
          NASS   = IW(IOLDPS+2)
          NROW   = IW(IOLDPS+5)
          CALL MC51PD(A,LA,IROW,NFRONT, NROW, NASS,
     *         NPIV,0,POSELT,ISPON4,ISPON3,KEEP(6))
          IOK = .FALSE.
          PERM(INODE) = PERM(INODE) - 1
          IF (PERM(INODE).EQ.0) IOK = .TRUE.
          IF (.NOT.IOK) GO TO 123
          GOTO 60
      ENDIF
C
      IF (INODE.LT.-N) THEN
          INODE  = -INODE
          IROW   = INODE/(N+1)
          INODE  = INODE - (N+1)*IROW
          LKJIB = IABS(TLKJ(INODE))
          IOLDPS = PTRIST(INODE)
          POSELT = PTRAST(INODE)
          NFRONT = IW(IOLDPS)
          NPIV   = IW(IOLDPS+1)
          NASS   = IW(IOLDPS+2)
          CALL MC51PD(A,LA,IROW,NFRONT,NASS,NPIV,LKJIB,
     *         (NPIV-LKJIB),POSELT,ISPON2,0,0)
          IOK = .FALSE.
          PERM(INODE) = PERM(INODE) - 1
          IF (PERM(INODE).EQ.0) IOK = .TRUE.
          IF (.NOT.IOK) GO TO 123
          GOTO 20
      ENDIF
C
 234  CONTINUE
      IF (KEEP(34).GE.KEEP(36))  THEN
       CALL MC51QD(NTASKS,N,INODE,IW,LIW,A,LA,
     *        IFLAG,IERROR,ND,
     *        FILS,FRERE,MAXFRW,OPASSW,
     *        IPTA,PTRIST,PTRAST,PTRARW,PTRAIW,ITLOC,
     *        TLKJ(INODE),NIRBDU,AGAIN,ALOCLU,LENBUD,
     *        LENA, IPTEND,IPTBEG,NBNODE,
     *        NBACTI, LCKS, LRLU, IPTRLU, IPTINI,
     *        IWPOS, POSFAC, LRLUS, NBLEC, 
     *        ICNTL, KEEP)
      ELSE
C
       CALL MC51FD(NTASKS,N,INODE,IW,LIW,A,LA,
     *        IFLAG,IERROR,ND,
     *        FILS,FRERE,MAXFRW,OPASSW,
     *        IPTA,PTRIST,PTRAST,PTRARW,PTRAIW,ITLOC,
     *        TLKJ(INODE),NIRBDU,AGAIN,ALOCLU,LENBUD,
     *        LENA, IPTEND,IPTBEG,NBNODE,
     *        NBACTI, LCKS, LRLU, IPTRLU, IPTINI,
     *        IWPOS, POSFAC, LRLUS, NBLEC, 
     *        ICNTL, KEEP, ISPTOT)
C
      ENDIF
      IF (IFLAG.LT.0) GOTO 500
C
      IF (INODE.LT.0) THEN
C
           IPOOL(LEAF) = -INODE
           LEAF = LEAF + 1
           IF (LEAF.GT.LPOOL) LEAF = 1
         GOTO 123
      ELSE
           ISTEP = ISTEP + 1
           PTLUST(ISTEP) = PTRIST(INODE)
      ENDIF
       IOLDPS = PTRIST(INODE)
C
 20   CALL MC51ID(N,INODE,IW,LIW,A,LA,INOPV,NOFFW,
     *                   IFLAG,PTRIST,PTRAST,UU)
C
      IF (IFLAG.LT.0) GOTO 500
C
      IF (INOPV.EQ.1) GO TO 50
C
      IF (INOPV.EQ.2) THEN
         CALL MC51SD(N,INODE,IW,LIW,A,LA,
     *         PTRIST,PTRAST,TLKJ(INODE),KEEP(4))
         GOTO 20
      ENDIF
      NPVW = NPVW + 1
      IOLDPS = PTRIST(INODE)
C
      IF (IW(IOLDPS+2).LE.1) THEN
         CALL MC51OD(N,INODE,IW,LIW,A,LA,
     *                      PTRIST,PTRAST)
         IW(IOLDPS+1) = IW(IOLDPS+1) + 1
         GO TO 61
      ENDIF
C
       LKJIB = IABS(TLKJ(INODE))
       CALL MC51MD(N,INODE,IW,LIW,A,LA,
     *       PTRIST,PTRAST,IFINB,LKJIB,KEEP(4))
C
       IW(IOLDPS+1) = IW(IOLDPS+1) + 1
C
       IF (IFINB.EQ.0) GOTO 20
       IF (IFINB.EQ.1) THEN
         POSELT = PTRAST(INODE)
         NFRONT = IW(IOLDPS)
         NPIV   = IW(IOLDPS+1)
         NASS   = IW(IOLDPS+2)
         NEL1   = NASS - NPIV
         LKJIB  = TLKJ(INODE)
         IF ((LKJIB.LT.0).OR.
     *              (NEL1.LT.ISPON1)) THEN
            LKJIB = IABS(LKJIB)
          CALL MC51PD(A,LA,1,NFRONT,NASS,NPIV,LKJIB,
     *         (NPIV-LKJIB),POSELT,(NASS-NPIV),0,0)
            GO TO 20
         ELSE 
            PERM(INODE)  = NEL1/ISPON2
            IF (MOD(NEL1,ISPON2).NE.0) 
     *            PERM(INODE)=PERM(INODE)+1
            DO 556 I = 1,NEL1,ISPON2
              IPOOLB(LEAFB) = -(N+1)*I-INODE
              LEAFB        = LEAFB +1
              IF (LEAFB.GT.LPOOLB) LEAFB = 1
 556        CONTINUE
            GO TO 123
         ENDIF
      ENDIF
C
 50   IOLDPS = PTRIST(INODE)
      POSELT = PTRAST(INODE)
      NFRONT = IW(IOLDPS)
      NPIV   = IW(IOLDPS+1)
      IF (NPIV.LE.0) GO TO 60
      NASS  = IW(IOLDPS+2)
      NROW  = IW(IOLDPS+5)
      NEL2  = NROW - NASS
      NEL1  = NFRONT - NASS
      IF (NEL2.LE.0) GO TO 60
C
      IF ((NEL2.LT.ISPON3).OR.(NPIV.LT.KEEP(6))) THEN
C
         IROW = 1
         CALL MC51PD(A,LA,IROW,NFRONT, NROW, NASS,
     *      NPIV,0,POSELT,ISPON4,ISPON3,KEEP(6))
      ELSE 
         PERM(INODE) = NEL2/ISPON4
         IF (MOD(NEL2,ISPON4).NE.0) PERM(INODE)=PERM(INODE)+1
          DO 56 I = 1,NEL2,ISPON4
            IPOOLB(LEAFB) = (N+1)*I+INODE
            LEAFB        = LEAFB +1
            IF (LEAFB.GT.LPOOLB) LEAFB = 1
 56       CONTINUE
C
          GO TO 123
      ENDIF
c
 60   IOLDPS = PTRIST(INODE)
      NPIV   = IW(IOLDPS+1)
      NASS   = IW(IOLDPS+2)
      IW(IOLDPS+4) = NPIV
C
      IF (NASS.EQ.NPIV) GOTO 61
C
 62   CALL MC51HD(N,INODE,IW,LIW,A,LA,INOPV,NOFFW,
     *                PTRIST,PTRAST,UU)
C
C
      IF (INOPV.NE.1) THEN
         NPVW = NPVW + 1
         CALL MC51ND(N,INODE,IW,LIW,A,LA,
     *                 PTRIST,PTRAST,IFINB)
         IW(IOLDPS+1) = IW(IOLDPS+1) + 1
C
         IF (IFINB.EQ.0) GOTO 62
      ENDIF
C
      IOLDPS = PTRIST(INODE)
      NFRONT = IW(IOLDPS)
      NPIV   = IW(IOLDPS+1)
      NASS   = IW(IOLDPS+2)
      NPIVB  = IW(IOLDPS+4)
      NROW   = IW(IOLDPS+5)
      NPIVE  = NPIV - NPIVB
      NEL1   = NFRONT - NASS
C
      IF ((NPIVE.GT.0).AND.(NEL1.NE.0))  THEN
        POSELT = PTRAST(INODE)
        CALL MC51TD(A,LA,NPIVB, NFRONT,
     *                  NROW,NPIV,NASS,POSELT)
      ENDIF
C
C
 61   CALL MC51GD(NTASKS,N,INODE,A,LA,IW,LIW,A,
     *      IFLAG,IERROR,OPELIW,NELVAW,
     *       PTRIST,PTRAST,IPTA,ALOCLU,AGAIN,
     *       LENA,IPTEND,IPTBEG,LCKS,NBACTI,
     *       POSFAC,LRLU,IPTRLU,IPTINI,LRLUS,NBLEC,
     *       NCMPBW,KEEP(17),KEEP(22),ICNTL)
C
      ISPSTK = MIN0(IPTRLU,ISPSTK)
C
      IF (IFLAG.LT.0) GOTO 500
C
      IN = INODE
 30   IN = FRERE(IN)
      IF (IN.GT.0) GO TO 30
      IF (IN.EQ.0) THEN
        NBROOT = NBROOT - 1
        IF (NBROOT.EQ.0) ENDTAG = .TRUE.
         NBACTI = NBACTI-1
         NBNODE = NBNODE-1
       GOTO 123
      ENDIF
      IF = -IN
C
        NSTK(IF)=NSTK(IF)-1
        LASTSON = (NSTK(IF).EQ.0)
      IF (LASTSON) THEN
       IF ((III.EQ.LEAF).AND.(NBNODE.EQ.1).AND.
     *   (NPROCW.GT.1))  THEN
          NBACTI = NBACTI-1
          NBNODE = -1
          IPOOL(LEAF) = IF
          LEAF = LEAF +1
          IF (LEAF.GT.LPOOL) LEAF = 1
         GOTO 500
       ELSE
         INODE = IF
           NBACTI = NBACTI-1
         GOTO 234
       ENDIF
      ENDIF
C
C
        NBACTI = NBACTI-1
        NBNODE = NBNODE-1
      GO TO 123
C
C
500   CONTINUE
      
       MAXFRT       = MAX0(MAXFRT,MAXFRW)
       NTOTPV       = NTOTPV + NPVW
       INFO(12)   = INFO(12) + NOFFW
       RINFO(2)     = RINFO(2)  + OPASSW
       RINFO(3)     = RINFO(3)  + OPELIW
       INFO(13)   = INFO(13) + NELVAW
       INFO(14)     = INFO(14) + NCMPBW
      RETURN
      END
      SUBROUTINE MC51FD(NTASKS,N,INODE,IW,LIW,
     *       A,LA,IFLAG,IERROR,ND, FILS,FRERE,
     *       MAXFRW,OPASSW, IPTA,PTRIST,PTRAST,PTRARW, 
     *       PTRAIW,ITLOC, LKJIB, NIRBDU,AGAIN,ALOCLU,
     *       LENBUD, LENA, IPTEND, IPTBEG, 
     *       NBNODE, NBACTI, LCKS, LRLU, IPTRLU, 
     *       IPTINI, IWPOS, POSFAC, LRLUS, NBLEC, 
     *       ICNTL, KEEP,ISPTOT)
C
C
C
C
C
C
      INTEGER NBUD,ICNTL(20)
      PARAMETER (NBUD=29)
      INTEGER N,LIW,LA
      INTEGER KEEP(50)
      INTEGER NTASKS,IFLAG,IERROR,LKJIB,INODE,MAXFRW,
     *        LENBUD,LENA,IPTEND,IPTBEG,NBNODE,NBACTI,
     *        LRLU, IPTRLU, IPTINI, IWPOS, LRLUS,
     *        NBLEC, POSFAC, SIZFR
      INTEGER ISPTOT
      INTEGER IW(LIW), ITLOC(N),NIRBDU,
     *        IPTA(NBUD), PTRARW(N), PTRAIW(N), ND(N),
     *        FILS(N), FRERE(N), PTRIST(N), PTRAST(N)
      INTEGER LCKS(20)
      DOUBLE PRECISION    A(LA) 
      DOUBLE PRECISION  OPASSW
      LOGICAL AGAIN,ALOCLU
C
C
C
C
C
C
      INTEGER LP
      INTEGER IN,NUMSTK,NASS,ISON,IFSON,NASS1,IELL
      INTEGER NFRONT,ISTCHK,LSTK,LREQ,LAELL,IPT,LSIZ
      INTEGER LAPOS2,J1,JT1,JT2,NTOTFS,J2,J4,IRES
      INTEGER NFS,NELIM, II, I1, I2,JJ,JJ1,JJ2,J3,J,
     *        ICOLPS, IROWPS,IBROT,IORG,I,IPOS
      INTEGER K, K1,K2, K3,IASTK,IACHK,NFSON1,JPOS
      INTEGER JK,IJROW,NBCOL,ICT13,NUMORG,IOLDPS,IOLDP2
      INTEGER APOS, APOS2, AINPUT, POSELT, POSEL1, ICT12
      INTEGER IDES, NFPI, NROW, NRCL,NCOLSK, NROWSK
      LOGICAL ISONLU,IOK
      INTRINSIC DBLE
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0, IDES = 6)
      EXTERNAL MC51KD, MC51UD, MC51ZD
        IN = INODE
C
c
        NUMORG = 0
 3      NUMORG = NUMORG + 1
        IN = FILS(IN)
        IF (IN.GT.0) GO TO 3
        NUMSTK =  0
        NASS =  0
        IFSON =  -IN
        ISON = IFSON
        IF (ISON.EQ.0) GO TO 12
 8      NUMSTK = NUMSTK + 1
        NASS = NASS + IW(PTRIST(ISON)+1)
        ISON=FRERE(ISON)
        IF (ISON.GT.0) GO TO 8
 12     NFRONT = ND(INODE) + NASS
        NASS1 = NASS + NUMORG
C
        NFPI = NFRONT+1
        LAELL = NFRONT*NFRONT
        IF (NTASKS.EQ.1) THEN
         IF (LRLU.LT.LAELL) GOTO 630
         LRLU     = LRLU - LAELL
         POSELT   = POSFAC
         POSFAC   = POSFAC + LAELL
        ELSE
         LREQ = LAELL + 3
C
         CALL MC51ZD(A, LA, IPTA, LREQ, IPT, LSIZ, IRES,
     *    LENA,NBACTI,LCKS)
C
         IF (IRES.LT.0) THEN
            NBNODE = NBNODE -1
         ENDIF
         IF (IRES.EQ.-2) GOTO 625
         IF (IRES.EQ.-1) GOTO 620
         POSELT = IPT+3
        ENDIF
C
             NBACTI = NBACTI+1
         LREQ = 2*NFRONT+ IDES
C
         IOK = .FALSE.
        IF ((IWPOS +LREQ).LE.NIRBDU) IOK = .TRUE.
        IOLDPS = IWPOS
        IWPOS  = IWPOS + LREQ
        IF (.NOT.IOK) GO TO 610
C
C
        NRCL = NASS1
        NROW = NASS1
        IOLDP2 = IOLDPS + (IDES-1)
        ICOLPS = IOLDP2 + NFRONT 
        IROWPS = IOLDP2 
        NTOTFS = 0
C
        IBROT = INODE
        DO 180 IORG=1,NUMORG
          J1 = PTRAIW(IBROT)+2
          IBROT = FILS(IBROT)
          JT1        = IW(J1)
          NTOTFS     = NTOTFS + 1
          IW(J1)     = NTOTFS
          ITLOC(JT1) = -NTOTFS
          IW(ICOLPS + NTOTFS)   = JT1    
          IW(IROWPS + NTOTFS)   = JT1
  180   CONTINUE
C
       
C
        IF (NUMSTK.NE.0) THEN
         ISON = IFSON
         DO 100 IELL=1,NUMSTK
          IPOS  = PTRIST(ISON)
          ISON  = FRERE(ISON)
          NFS   = IW(IPOS+1)
          NCOLSK= IW(IPOS+2)
          NELIM = IW(IPOS+3)
          NROWSK= IW(IPOS+5)
          IF (MIN(NCOLSK-NELIM,NROWSK-NELIM).EQ.0) GO TO 100
          J1 = IPOS + IDES + NROWSK + NELIM
C
          IF (NFS.NE.0)  THEN
            J2 = J1 + NFS - 1
            DO 74 JJ=J1,J2
              NTOTFS  = NTOTFS + 1
              JT1     = IW(JJ)
              IF (ITLOC(JT1).EQ.0)  ITLOC(JT1) =  NTOTFS
              IF (ITLOC(JT1).EQ.-NFPI) ITLOC(JT1) = -NTOTFS
              IW(JJ)            = NTOTFS
              IW(ICOLPS+NTOTFS) = JT1
              JT2     = IW(JJ-NROWSK)
              IF (ITLOC(JT2).EQ.0) ITLOC(JT2) = -NFPI
              IF (ITLOC(JT2).GT.0) ITLOC(JT2) = -ITLOC(JT2)
              IW(IROWPS + NTOTFS) = JT2
  74        CONTINUE
            J1 = J2 + 1
          ENDIF
C
C
          J2 = J1 + NCOLSK-(NELIM+NFS)-1
           DO 90 JJ=J1,J2
            J = IW(JJ)
            IF ((ITLOC(J).EQ.0).OR.(ITLOC(J).EQ.-NFPI)) THEN
             NRCL      = NRCL + 1
             IW(ICOLPS+NRCL) = J
             IW(JJ)          = NRCL
             IF (ITLOC(J).EQ.0) ITLOC(J)   = NRCL
             IF (ITLOC(J).EQ.-NFPI) ITLOC(J)  = -NRCL
            ELSE
             IW(JJ)     = ABS(ITLOC(J))
            ENDIF
   90      CONTINUE
C
           I1 = IPOS + IDES + NELIM + NFS
           I2 = IPOS + IDES + NROWSK - 1
           DO 91 II=I1,I2
            I = IW(II)
            IF (ITLOC(I).GE.0) THEN
             NROW            = NROW + 1
             IW(IROWPS + NROW)= I
             IF (ITLOC(I).EQ.0) ITLOC(I) = -NFPI
             IF (ITLOC(I).GT.0) ITLOC(I) = -ITLOC(I)
            ENDIF
   91      CONTINUE
  100    CONTINUE
        ENDIF
C
        IBROT = INODE
        DO 181 IORG=1,NUMORG
          J1 = PTRAIW(IBROT)+2
          IBROT = FILS(IBROT)
C
          J2 = J1 + IW(J1-2) +1
          J3 = J1 + IW(J1-2) - IW(J1-1)
          IF (J2.LE.J3) THEN
           DO 170 JJ=J2,J3
            J   = IW(JJ)
            IF ((ITLOC(J).EQ.0).OR.
     *                   (ITLOC(J).EQ.-NFPI)) THEN
             NRCL      = NRCL + 1
             IW(ICOLPS+NRCL) = J
             IW(JJ)          = NRCL
             IF (ITLOC(J).EQ.0) ITLOC(J)   = NRCL
             IF (ITLOC(J).EQ.-NFPI) ITLOC(J)  = -NRCL
            ELSE
             IW(JJ)     = ABS(ITLOC(J))
            ENDIF
  170      CONTINUE
          ENDIF
          J3 = J2 - 1
          J2 = J1 + 1
          IF (J2.LE.J3) THEN
           DO 171 JJ=J2,J3
            J   = IW(JJ)
            IF (ITLOC(J).GE.0) THEN
             NROW            = NROW + 1
             IW(IROWPS + NROW)= J
             IF (ITLOC(J).EQ.0) ITLOC(J) = -NFPI
             IF (ITLOC(J).GT.0) ITLOC(J) = -ITLOC(J)
            ENDIF
  171      CONTINUE
          ENDIF
  181   CONTINUE
        IF (NTOTFS.NE.NASS1) THEN
           write(6,*) 'NTOTFS.NE.NASS1'
          STOP
        ENDIF
        IOLDP2 = IOLDPS + IDES
        K1 = IOLDP2 + NFRONT
        K2 = K1 + NRCL - 1 
        IF (NROW.NE.NFRONT) THEN
          K3 = IOLDP2 + NROW  
          JJ = 0
          DO 553 K= K1, K2
              I           = IW(K)
              IW(K3 + JJ) = I
              ITLOC(I) = 0
              JJ  = JJ + 1
  553     CONTINUE
        ELSE
          DO 554 K=K1,K2
           I        = IW(K)
           ITLOC(I) = 0
  554     CONTINUE
        ENDIF
        K1 = IOLDP2 
        K3 = IOLDP2 + NROW- 1 
        JJ  = 0
        DO 555 K = K1, K3
           I        = IW(K)
           JJ  = JJ + 1
           ITLOC(I) = JJ
  555   CONTINUE
C
          IF (NTASKS.EQ.1) THEN
            LREQ = NFRONT*NFRONT - NRCL*NROW
            POSFAC = POSFAC - LREQ
            LRLU = LRLU +LREQ
            IWPOS = IWPOS - (NFRONT-NROW)-(NFRONT-NRCL)
            ISPTOT = MIN0(ISPTOT,LRLU)
C
          ENDIF
C
         NFRONT = NRCL
        MAXFRW = MAX0(MAXFRW,NRCL)
        MAXFRW = MAX0(MAXFRW,NROW)
C
C
         LAPOS2 = POSELT + NROW*NFRONT - 1
         DO 230 K=POSELT,LAPOS2
           A(K) = ZERO
  230    CONTINUE
         POSEL1 = POSELT - NFRONT
C
        IF (NUMSTK.EQ.0) GO TO 290
C
        ISON   = IFSON
        DO 280 IELL=1,NUMSTK
          ISTCHK = PTRIST(ISON)
          NFS    = IW(ISTCHK+1)
          NCOLSK = IW(ISTCHK+2)
          NELIM  = IW(ISTCHK+3)
          NROWSK = IW(ISTCHK+5)
          LSTK   = NCOLSK - NELIM
          IF (MIN0(LSTK,NROWSK-NELIM).EQ.0) GO TO 279
          SIZFR  = (NROWSK-NELIM)*LSTK
          OPASSW = OPASSW + DBLE(SIZFR)
C
          J1     = ISTCHK + IDES + NELIM
          J2     = J1 + (NROWSK-NELIM) - 1
C
          IF (NTASKS.EQ.1) THEN
             IACHK  = PTRAST(ISON)
             NFSON1 = LSTK
          ELSE
            ISONLU = (PTRAST(ISON).LE.IPTBEG)
            IF (ISONLU) THEN
                NBLEC = NBLEC +1
            ENDIF
            IASTK  = PTRAST(ISON)
            IF (ISONLU) THEN
             IACHK =  IASTK
             NFSON1 = LSTK
            ELSE
             IACHK  = IASTK + NCOLSK*NELIM + NELIM
             NFSON1 = NCOLSK
            ENDIF
          ENDIF
          DO 270 JJ=J1,J2
            APOS = POSEL1 + ITLOC(IW(JJ))*NFRONT
            DO 268 JJ1=1,LSTK
             JJ2 = APOS+IW(J1+NROWSK+JJ1-1)-1
             A(JJ2) = A(JJ2) + A(IACHK+JJ1-1)
  268       CONTINUE
            IACHK = IACHK + NFSON1
  270     CONTINUE
C
C
       J1 = ISTCHK + IDES + NROWSK + NELIM
       J2 = J1 + (NCOLSK-NELIM) -1
       IOLDP2 = IOLDPS + IDES + NROW - 1
       DO 278 JJ=J1,J2
          JPOS = IW(JJ) + IOLDP2
          IW(JJ) = IW(JPOS)
  278  CONTINUE
      IF (NTASKS.EQ.1) THEN
         IPTRLU = IPTRLU + SIZFR
         LRLU   = LRLU + SIZFR
      ELSE
        IF (ISONLU) THEN
          CALL MC51KD(N, A, ISON, PTRAST, IPTBEG,
     *       LRLU, LRLUS, IPTRLU, IPTINI,LCKS)
              NBLEC = NBLEC -1
        ELSE
          IPT = IASTK - 3
          CALL MC51UD(A,LA,IPTA, IPT,
     *       IPTEND, IPTBEG,LCKS)
        ENDIF
       ENDIF
C
C
  279     ISON   = FRERE(ISON)
  280   CONTINUE
C
  290   IBROT = INODE
        DO 320 IORG=1,NUMORG
          JK = PTRAIW(IBROT)
          AINPUT = PTRARW(IBROT)
          IBROT = FILS(IBROT)
          JJ = JK + 1
          J1 = JJ + 1
          J2 = J1 + IW(JK)
          J3 = J2 + 1
          J4 = J2 - IW(JJ)
          IJROW = IW(J1)
C
          ICT12 = POSELT - NFRONT+ IJROW - 1
          DO 300 JJ=J1,J2
            IF (JJ.EQ.J1) THEN
              APOS2 = ICT12 + IJROW*NFRONT
            ELSE
              APOS2 = ICT12 + ITLOC(IW(JJ))*NFRONT
            ENDIF
            A(APOS2) = A(APOS2) + A(AINPUT)
            AINPUT = AINPUT + 1
  300     CONTINUE
C
          IF (J3.GT.J4) GO TO 320
          ICT13 = POSELT + (IJROW-1)*NFRONT
          NBCOL = J4 - J3 + 1
          DO 310 JJ=1,NBCOL
           JJ1 = ICT13+IW(J3+JJ-1)-1
           A(JJ1) = A(JJ1) + A(AINPUT+JJ-1)
  310     CONTINUE
  320   CONTINUE
        K1 = IOLDPS + IDES
        K2 = IOLDPS + IDES +NROW -1
        DO I= K1, K2
          ITLOC(IW(I)) = 0
        ENDDO
C
        NASS = NASS1
        PTRAST(INODE)= POSELT
        PTRIST(INODE)= IOLDPS
        IW(IOLDPS)   = NFRONT
        IW(IOLDPS+1) = 0
        IW(IOLDPS+2) =  NASS1
        IW(IOLDPS+3) = -NASS1
        IW(IOLDPS+4) = 1
        IW(IOLDPS+5) = NROW
        IF (NASS.GT.KEEP(3)) THEN
          LKJIB = KEEP(6)
        ELSE
          LKJIB = -KEEP(5)
        ENDIF
      GOTO 640
C
  610 CONTINUE
         NBACTI = NBACTI-1
         NBNODE = NBNODE-1
       IFLAG = -8
       IERROR = LREQ
       IF ((ICNTL(1).GE.0).AND.(ICNTL(4).GE.1)) THEN
       LP = ICNTL(1)
       WRITE(LP,'(/A)') 'Failure in integer allocation during assembly'
       ENDIF
       GO TO 640
  620 CONTINUE
C
      IF ((LREQ.GT.LENA).AND.(LREQ.GT.LENBUD)) THEN
        IFLAG = -9
        IERROR = LREQ
        IF ((ICNTL(1).GE.0).AND.(ICNTL(4).GE.1)) THEN
        LP = ICNTL(1)
        WRITE(LP,'(/A)') 'Failure in real allocation during assembly'
        WRITE(LP,'(A,I8)') 'Space required in active area was : ',LREQ
        ENDIF
        GOTO 640
      ENDIF
C
C
      AGAIN  = .TRUE.
      ALOCLU = .TRUE.
      INODE = -INODE
      GOTO 640
C
  625 CONTINUE
C
       IFLAG = -9
       IERROR = LREQ
       GOTO 640
C
  630  CONTINUE
C
       IFLAG = -9
       IERROR = LAELL-LRLU
C
 640  RETURN
      END
      SUBROUTINE MC51GD(NTASKS, N, INODE,
     *         AFACT, LA, IW, LIW, A,
     *         IFLAG,IERROR,OPELIW,NELVAW,
     *         PTRIST,PTRAST,IPTA,ALOCLU,AGAIN,
     *         LENA,IPTEND,IPTBEG,LCKS,NBACTI,
     *         POSFAC,LRLU,IPTRLU,IPTINI,LRLUS,NBLEC,
     *         NCMPB,PTLUAC,LINAC,ICNTL)
C
C
C
C
      INTEGER NBUD
      PARAMETER (NBUD=29)
      INTEGER NTASKS, N, LA, LIW, INODE,IFLAG,IERROR
      INTEGER LENA,IPTEND,IPTBEG,NCMPB, NBACTI
      INTEGER POSFAC, LRLU, IPTRLU, IPTINI, LRLUS, NBLEC
      INTEGER IW(LIW), IPTA(NBUD), PTLUAC, LINAC
      INTEGER LCKS(20)
      INTEGER ICNTL(20)
      INTEGER PTRIST(N), PTRAST(N), NELVAW
      DOUBLE PRECISION    A(LA), AFACT(LA)
      DOUBLE PRECISION  OPELIW
      LOGICAL ALOCLU,AGAIN
C
C
C
      INTEGER APOS, POSELT, OPSFAC, LSIZ, LP, NROW
      INTEGER IOLDPS,NFRONT,NPIV,NASS,LREQCB
      INTEGER LROW,LCOL 
      INTEGER IPT,I,ISP,IRES,NPOS,J,J1,J2,LREQLU
      DOUBLE PRECISION    FLOP1
      LOGICAL IOK, FRESP, IOKLU
C
      INTRINSIC DBLE
      EXTERNAL MC51JD, MC51LD, MC51UD, MC51ZD
      IOLDPS = PTRIST(INODE)
      NFRONT = IW(IOLDPS)
      NPIV   = IW(IOLDPS+1)
      NASS   = IW(IOLDPS+2)
      NROW   = IW(IOLDPS+5)
      LCOL   = NFRONT-NPIV
      LROW   = NROW-NPIV
      POSELT = PTRAST(INODE)
      NELVAW = NELVAW + NASS - NPIV
C
C
      FLOP1  = DBLE(((2*NROW-NPIV-1)*NPIV)/2) +
     *         DBLE(NPIV*(NPIV+1))*DBLE(2*NPIV+1)/DBLE(3)
      FLOP1  =  FLOP1 + DBLE(NPIV)*
     *  (DBLE(2*NROW*NFRONT)-DBLE((NROW+NFRONT)*(NPIV+1)))
      OPELIW = OPELIW + FLOP1
      ISP = NPIV*NFRONT + NPIV*(NROW - NPIV)
      IF (NTASKS.EQ.1) THEN
        IW(IOLDPS+4) = POSELT
C
        IF ((LCOL.EQ.0).OR.(LROW.EQ.0)) GOTO 610
C
        LREQCB = LCOL*LROW
        IF (LREQCB.GT.LRLU) GOTO 630
C
        IPTRLU = IPTRLU - LREQCB
        POSFAC = POSFAC - LREQCB
        NPOS   = IPTRLU+1
C
        PTRAST(INODE) = NPOS
        OPSFAC = POSELT + NPIV*NFRONT + NPIV
        APOS = OPSFAC
        DO 12 I=1, LROW
         J1= APOS
         DO 11 J=1,LCOL
            A(NPOS) = A(J1)
            NPOS    = NPOS + 1
            J1      = J1 + 1
 11      CONTINUE
         APOS = APOS + NFRONT
 12     CONTINUE
        IF ((NPIV.EQ.0).OR.(LROW.EQ.1)) GOTO 610
        APOS = POSELT + (NPIV+1)*NFRONT 
          DO 14 I=1,LROW-1
          DO 13 J=1,NPIV
            A(OPSFAC) = A(APOS)
            OPSFAC=OPSFAC+1
            APOS  = APOS+1
 13       CONTINUE
          APOS = APOS + LCOL
 14      CONTINUE
        GOTO 610
      ENDIF
      IF (NPIV.EQ.0) GOTO 525
      IPT    = POSELT -3
      IOKLU = .FALSE.
         IF (LRLUS.GE.ISP) THEN
            LRLUS = LRLUS -ISP
            IOKLU = .TRUE.
         ENDIF
C
      IF (IOKLU) THEN
        IOK = .FALSE.
          IF (LRLU.GE.ISP) THEN
             LRLU  = LRLU - ISP
             IOK = .TRUE.
          ENDIF
        IF (.NOT.IOK) THEN
         CALL MC51JD(N,A,PTRAST,ISP,IRES,IPTBEG,
     *       LRLU,IPTRLU,IPTINI,NBLEC,LCKS)
         NCMPB = NCMPB + 1
         IF (IRES.EQ.-1) THEN 
           IERROR = ISP
           GOTO 640
         ENDIF
        ENDIF
        IOK = .TRUE.
          OPSFAC = POSFAC
          POSFAC = POSFAC + ISP
          IF ((POSFAC-1).GT.IPTRLU) IOK = .FALSE.
        IF (.NOT.IOK) THEN 
          IERROR = ISP
          GO TO 640
        ENDIF
      ELSE
        IF ((NPIV.EQ.NFRONT).OR.(NPIV.EQ.NROW)) THEN
           LINAC = LINAC + ISP
           IW (IOLDPS+4) = POSELT
         GOTO 610
        ENDIF
        LREQLU = ISP + 3 + 3
        CALL MC51ZD(A, LA, IPTA, LREQLU, OPSFAC, LSIZ, IRES,
     *    LENA,NBACTI,LCKS)
        IF (IRES.LT.0) GOTO 635
         LINAC = LINAC + ISP
         A(OPSFAC+3) = DBLE(PTLUAC)
         A(OPSFAC+4) = DBLE(ISP)
         A(OPSFAC+5) = DBLE(INODE)
         PTLUAC      = OPSFAC
        OPSFAC = OPSFAC+6
      ENDIF
      IW(IOLDPS+4) = OPSFAC
      APOS = POSELT
      J1 = APOS
      J2 = APOS + NPIV*NFRONT - 1
      DO 500 J=J1,J2
            AFACT(OPSFAC) = A(J)
            OPSFAC        = OPSFAC + 1
  500 CONTINUE
      IF (LROW.GT.0) THEN 
          J1 = J2 + 1
          DO 520 I=1,LROW
            DO 510 J=1,NPIV
             AFACT(OPSFAC) = A(J1)
             J1            = J1+1
             OPSFAC        = OPSFAC + 1
  510       CONTINUE
            J1 = J1 + LCOL 
  520     CONTINUE
      ENDIF
C
C
  525   LREQCB   = LROW*LCOL + 4
        IPT    = POSELT -3
        IF (LROW*LCOL.NE.0) THEN
C
          IF (.NOT.ALOCLU) GOTO 610
          IOK = .FALSE.
            IF ((LRLU.GE.LREQCB).AND.(LRLUS.GE.LREQCB)) THEN
               LRLUS = LRLUS -LREQCB
               LRLU  = LRLU - LREQCB
               IOK = .TRUE.
            ENDIF
           IF ((.NOT.AGAIN).AND.(.NOT.IOK)) GOTO 610
           IF ((AGAIN).AND.(.NOT.IOK)) THEN
C
            FRESP = .FALSE.
            IF (LRLUS.GE.LREQCB) THEN
             LRLUS = LRLUS -LREQCB
             FRESP = .TRUE.
            ENDIF
            IF (.NOT.FRESP) GOTO 610
            CALL MC51JD(N,A,PTRAST,LREQCB,IRES,IPTBEG,
     *       LRLU,IPTRLU,IPTINI,NBLEC,LCKS)
            NCMPB = NCMPB + 1
            IF (IRES.EQ.-1) THEN 
             IERROR = LREQCB
             GOTO 640
            ENDIF
           ENDIF
           CALL MC51LD(N,A,LREQCB,INODE,PTRAST,IPTBEG,
     *         IPTRLU,IPTINI,LCKS)
           NBLEC = NBLEC +1
           APOS = POSELT + NPIV*NFRONT + NPIV
           NPOS = PTRAST(INODE)
           DO 710 I=1,LROW
              J1 = APOS
              DO 700 J=1,LCOL
                A(NPOS) = A(J1)
                NPOS    = NPOS + 1
                J1    = J1 + 1
  700         CONTINUE
              APOS = APOS + NFRONT
  710      CONTINUE
C
C
            NBLEC = NBLEC -1
        ENDIF
            CALL MC51UD(A,LA,IPTA,IPT, IPTEND, IPTBEG,LCKS)
  610 IW(IOLDPS+3) = NPIV
      IW(IOLDPS+2) = NFRONT
      IW(IOLDPS+1) = NASS - NPIV
      IW(IOLDPS)   = -1
      IW(IOLDPS+5) = NROW
C
      GO TO 650
C
C
  630 CONTINUE
      IFLAG = -9
      IERROR = LREQCB-LRLU
      LP     = ICNTL(1)
      IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) THEN
      WRITE(LP,'(/A)') 'Error: During stack'
      WRITE(LP,'(A)') 'Failure in reserving real space during stack' 
      ENDIF
      GOTO 650
  635 CONTINUE
      IFLAG = -9
      LP     = ICNTL(1)
      IERROR = LREQLU
      IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) THEN
      WRITE(LP,'(/A)') 'Error: during stack'
      WRITE(LP,'(A)') 'Failure in reserving real space for stacking '
      WRITE(LP,'(A)') 'LU factors in active area '
      ENDIF
      GOTO 650
  640 CONTINUE
      IFLAG = -9
      LP     = ICNTL(1)
      IF ((LP.GE.0).AND.(ICNTL(4).GE.1)) THEN
      WRITE(LP,'(/A)') 'Error: during stack-memory scheme'
      WRITE(LP,'(A)') 'Failure in reserving real space for stacking '
      WRITE(LP,'(A)') 'contribution block after a compress'
      ENDIF
  650 RETURN
      END
      SUBROUTINE MC51HD(N,INODE,IW,LIW,A,LA,
     *   INOPV,NOFFW,PTRIST,PTRAST,UU)
      INTEGER N,LIW,LA,INODE,INOPV
      DOUBLE PRECISION UU 
      DOUBLE PRECISION A(LA)
      INTEGER IW(LIW)
C
      INTEGER IDES, NROW
      DOUBLE PRECISION ZERO, RMAX, AMROW
      PARAMETER (ZERO=0.0D0, IDES = 6)
      DOUBLE PRECISION  SWOP
C
      INTEGER APOS, POSELT, PTRIST(N), PTRAST(N)
      INTEGER NFRONT,NOFFW,IOLDPS,NPIV,NASS,IPIV
      INTEGER NPIVP1,JMAX,J1,J3,JJ,J2,IDIAG,ISW,ISWPS1
      INTEGER ISWPS2,KSW
      INTEGER IDAMAX 
C
      INTRINSIC MAX
      EXTERNAL IDAMAX 
C
        INOPV   = 0
        POSELT  = PTRAST(INODE)
        IOLDPS  = PTRIST(INODE)
        NFRONT  = IW(IOLDPS)
        NPIV    = IW(IOLDPS+1)
        NPIVP1  = NPIV + 1
        NASS    = IW(IOLDPS+2)
        NROW    = IW(IOLDPS+5)
C
          DO 460 IPIV=NPIVP1,NASS
            APOS = POSELT + NFRONT*NPIV + (IPIV-1)
            JMAX = 1
C
            AMROW = ZERO
            J1 = APOS
            J3    = NASS -NPIV
            JMAX  = IDAMAX (J3,A(J1),NFRONT)
            JJ    = J1 + (JMAX-1)*NFRONT
            AMROW = ABS(A(JJ))
            RMAX = AMROW
            J1 = APOS +  (NASS-NPIV) * NFRONT
            J3 = NROW - NASS
            IF (J3.EQ.0) GOTO 370
            DO 360 JJ=1,J3
              RMAX = MAX(ABS(A(J1)),RMAX)
              J1 = J1 + NFRONT
  360       CONTINUE
  370       IF (RMAX.EQ.ZERO) GO TO 460
            IDIAG = APOS + (IPIV - NPIVP1)*NFRONT
            IF (ABS(A(IDIAG)).GE.UU*RMAX) JMAX = IPIV - NPIV
            IF (ABS(A(IDIAG)).GE.UU*RMAX) GO TO 380
            IF (AMROW.LT.UU*RMAX) GO TO 460
            NOFFW = NOFFW + 1
C
C
  380       IF (IPIV.EQ.NPIVP1) GO TO 400
            J1 = POSELT + NPIV
            J3 = POSELT + (IPIV-1)
            DO 390 JJ= 1,NROW
              SWOP = A(J1)
              A(J1) = A(J3)
              A(J3) = SWOP
              J1 = J1 + NFRONT
              J3 = J3 + NFRONT
  390       CONTINUE
            ISWPS1 = IOLDPS + (IDES-1) + NPIVP1 + NROW
            ISWPS2 = IOLDPS + (IDES-1) + IPIV + NROW
            ISW = IW(ISWPS1)
            IW(ISWPS1) = IW(ISWPS2)
            IW(ISWPS2) = ISW
  400       IF (JMAX.EQ.1) GO TO 420
            J1 = POSELT + NPIV*NFRONT
            J2 = POSELT + (NPIV + JMAX - 1)*NFRONT
            DO 410 KSW=1,NFRONT
              SWOP = A(J1)
              A(J1) = A(J2)
              A(J2) = SWOP
              J1 = J1 + 1
              J2 = J2 + 1
  410       CONTINUE
            ISWPS1 = IOLDPS + (IDES-1) + NPIV + 1
            ISWPS2 = IOLDPS + (IDES-1) + NPIV + JMAX
            ISW = IW(ISWPS1)
            IW(ISWPS1) = IW(ISWPS2)
            IW(ISWPS2) = ISW
            GO TO 420
  460     CONTINUE
       INOPV = 1
  420 RETURN
      END
      SUBROUTINE MC51ID(N,INODE,IW,LIW,A,LA,
     *    INOPV,NOFFW,IFLAG,PTRIST,PTRAST,UU)
C
C
C
C
      INTEGER N,LA,LIW,INODE,IFLAG,INOPV,NOFFW
      DOUBLE PRECISION A(LA) 
      DOUBLE PRECISION UU
      INTEGER IW(LIW), PTRIST(N), PTRAST(N)
C
C
C
      DOUBLE PRECISION SWOP
      INTEGER APOS, POSELT
      DOUBLE PRECISION ZERO, RMAX, AMROW
      INTEGER NFRONT,IOLDPS,NPIV,NASS,NASSW,IPIV
      INTEGER NPIVP1,JMAX,J1,J3,JJ,J2,IDIAG,ISW,ISWPS1
      INTEGER ISWPS2,KSW
      INTEGER IDAMAX 
      INTEGER IDES, NROW
      INTRINSIC MAX
      PARAMETER (ZERO=0.0D0, IDES=6)
      EXTERNAL IDAMAX 
C
        INOPV   = 0
        POSELT  = PTRAST(INODE)
        IOLDPS  = PTRIST(INODE)
        NFRONT  = IW(IOLDPS)
        NPIV    = IW(IOLDPS+1)
        NPIVP1  = NPIV + 1
        NASS    = IW(IOLDPS+2)
        NROW    = IW(IOLDPS+5)
        NASSW   = IABS(IW(IOLDPS+3))
C
          DO 460 IPIV=NPIVP1,NASSW
C
            APOS = POSELT + NFRONT*(IPIV-1) + NPIV
C
C
            JMAX = 1
            IF (UU.LE.ZERO) THEN
              IF (A(APOS).EQ.DBLE(ZERO)) GO TO 630
              GO TO 380
            ENDIF
            AMROW = ZERO
C
            J1 = APOS
            J2 = APOS - NPIV + NASS - 1
             J3    = NASS -NPIV
             JMAX  = IDAMAX (J3,A(J1),1)
             JJ    = JMAX + J1 - 1
             AMROW = ABS(A(JJ))
            RMAX = AMROW
            J1 = J2 + 1
            J2 = APOS - NPIV + NFRONT - 1
            IF (J2.LT.J1) GO TO 370
            DO 360 JJ=J1,J2
              RMAX = MAX(ABS(A(JJ)),RMAX)
  360       CONTINUE
C
  370       IF (RMAX.EQ.ZERO) GO TO 460
C
            IDIAG = APOS + IPIV - NPIVP1
            IF (ABS(A(IDIAG)).GE.UU*RMAX) THEN
               JMAX = IPIV - NPIV
               IF (JMAX.EQ.1) GOTO 420
            ELSE
               IF (AMROW.LT.UU*RMAX) GO TO 460
C
                NOFFW = NOFFW + 1
            ENDIF
C
  380       IF (IPIV.EQ.NPIVP1) GO TO 400
C
            J1 = POSELT + NPIV*NFRONT
            J2 = J1 + NFRONT - 1
            J3 = POSELT + (IPIV-1)*NFRONT
            DO 390 JJ=J1,J2
              SWOP = A(JJ)
              A(JJ) = A(J3)
              A(J3) = SWOP
              J3 = J3 + 1
  390       CONTINUE
            ISWPS1 = IOLDPS + (IDES-1) + NPIVP1
            ISWPS2 = IOLDPS + (IDES-1) + IPIV
            ISW = IW(ISWPS1)
            IW(ISWPS1) = IW(ISWPS2)
            IW(ISWPS2) = ISW
C
  400       IF (JMAX.EQ.1) GO TO 420
            J1 = POSELT + NPIV
            J2 = POSELT + NPIV + JMAX - 1
            DO 410 KSW=1,NROW
              SWOP = A(J1)
              A(J1) = A(J2)
              A(J2) = SWOP
              J1 = J1 + NFRONT
              J2 = J2 + NFRONT
  410       CONTINUE
            ISWPS1 = IOLDPS + (IDES-1) + NROW + NPIV + 1
            ISWPS2 = IOLDPS + (IDES-1) + NROW + NPIV + JMAX
            ISW = IW(ISWPS1)
            IW(ISWPS1) = IW(ISWPS2)
            IW(ISWPS2) = ISW
            GO TO 420
  460     CONTINUE
C
      IF (NASSW.EQ.NASS) THEN
       INOPV = 1
      ELSE
       INOPV = 2
      ENDIF
      GO TO 420
  630 CONTINUE
      IFLAG = -10
  420 CONTINUE
      RETURN
      END
      SUBROUTINE MC51JD(N,A,PTRAST,ISPA,
     *   IRES,IPTBEG, LRLU,IPTRLU,IPTINI,NBLEC,LCKS)
C
C
C
C
C
C
C
      INTEGER N,LRLU,IPTRLU,IPTINI,NBLEC 
      INTEGER IPTBEG,IPREV,INODE,LREQ,IPTNEW
      INTEGER I,II,ILAST,IPTCU,IOLD,LBLOCK,ICB
      DOUBLE PRECISION A(IPTBEG)
      INTEGER  IRES,PTRAST(N),ISPA
      LOGICAL IOK
      INTEGER LCKS(20)
      INTRINSIC DBLE
      LCKS(1) = 0
      IRES = 1
      IOK  = .FALSE.
 220   CONTINUE
      IF (NBLEC.GT.0) THEN
         GOTO 220
      ENDIF
C
           IF (LRLU.GE.ISPA) THEN
            IOK = .TRUE.
            LRLU = LRLU -ISPA
           ENDIF
      IF (IOK) GOTO 410
C
      IF (IPTINI.EQ.IPTBEG) THEN
       IRES =-1
       GOTO 410
      ENDIF
      LBLOCK = IPTBEG - IPTINI + 1
      IPREV  =  INT (A(IPTINI +2) + 0.5)
      INODE  =  INT (A(IPTINI +3) + 0.5)
      LREQ   = INT (A(IPTINI) + 0.5)
      IPTNEW = IPTBEG - LREQ + 1
      IF (LREQ.LT.LBLOCK) THEN
C
C
       ILAST  = IPTINI + LREQ - 1
       II     = IPTBEG
       IPTINI = IPTNEW
       IF (2*LREQ.LT.LBLOCK) THEN
C
C
        DO 10 I=1,LREQ
         A(II) = A(ILAST)
         ILAST = ILAST -1
         II    = II - 1
 10     CONTINUE
       ELSE
C
C
        DO 20 I=1,LREQ
         A(II) = A(ILAST)
         ILAST = ILAST -1
         II    = II - 1
 20     CONTINUE
       ENDIF
       PTRAST(INODE) = IPTNEW+4
      ENDIF
C
      DO 50 ICB=1,N
C
       IF (IPREV.EQ.0) GOTO 400
       A(IPREV+1)    = DBLE(IPTNEW)
       IPTCU = IPREV
       IOLD   = IPTNEW
       IPTNEW = IPTCU
       LBLOCK = IOLD - IPTCU
       IPREV  =  INT (A(IPTCU+2) + 0.5)
       INODE  =  INT (A(IPTCU+3) + 0.5)
       LREQ   =  INT (A(IPTCU) + 0.5)
       IF (LREQ.GE.LBLOCK) GOTO 50
C
C
       IPTNEW = IOLD - LREQ
       ILAST  = IPTCU + LREQ - 1
       II     = IPTNEW + LREQ -1
       IF (2*LREQ.LT.LBLOCK) THEN
C
C
        DO 110 I=1,LREQ
          A(II) = A(ILAST)
          ILAST = ILAST -1
          II    = II - 1
 110    CONTINUE
       ELSE
C
C
        DO 120 I=1,LREQ
         A(II) = A(ILAST)
         ILAST = ILAST -1
         II    = II - 1
 120    CONTINUE
       ENDIF
       PTRAST(INODE) = IPTNEW+4
       A(IOLD+2) = DBLE(IPTNEW)
  50  CONTINUE
      IRES =-1
 400  CONTINUE
       LBLOCK = IPTNEW - IPTRLU - 1
       IPTRLU = IPTNEW - 1
        IF (LRLU+LBLOCK .GE.ISPA) THEN
           LRLU   = LRLU + LBLOCK - ISPA
         ELSE
           IRES=-1
         ENDIF
C
 410  CONTINUE
 500  RETURN
      END
      SUBROUTINE MC51KD(N,A,INODE,
     * PTRAST,IPTBEG,LRLU,LRLUS,IPTRLU,IPTINI,LCKS)
C
C
C
C
C
C
      INTEGER N
      INTEGER INODE,IPTBEG,IPREV,INEXT
      INTEGER LRLU, LRLUS, IPTRLU, IPTINI
      DOUBLE PRECISION A(IPTBEG)
      INTEGER  IPT, PTRAST(N),SIZFR
      DOUBLE PRECISION ZERO
      INTEGER LCKS(20)
      INTRINSIC DBLE, INT
      PARAMETER (ZERO=0.0D0)
      LCKS(1) = 0
        IPT = PTRAST(INODE) - 4
        SIZFR = INT(A(IPT) + 0.5)
           LRLUS = LRLUS + SIZFR 
        IPREV = INT(A(IPT+2) + 0.5)
        INEXT = INT(A(IPT+1) + 0.5)
        IF (IPREV.EQ.0) THEN
         IF (INEXT.EQ.0) THEN
          IPTINI = IPTBEG
          IPTRLU = IPTBEG
          LRLU   = LRLU + IPTBEG - IPT + 1
         ELSE
          A(INEXT+2) = ZERO
          IPTRLU     = INEXT - 1
          LRLU       = LRLU + INEXT - IPT
         ENDIF
       ELSE
         IF (INEXT.EQ.0) THEN
          IPTINI = IPREV
          A(IPREV+1) = ZERO
         ELSE
          A(IPREV+1) = DBLE(INEXT)
          A(INEXT+2) = DBLE(IPREV)
         ENDIF
       ENDIF
      RETURN
      END
C
C
C
C
C
      SUBROUTINE MC51LD(N,A,LREQ,INODE,
     *   PTRAST,IPTBEG, IPTRLU,IPTINI,LCKS)
C
C
C
C
C
C
      INTEGER LREQ,IPTBEG,N
      DOUBLE PRECISION A(IPTBEG)
      INTEGER IPT,INODE,PTRAST(N)
      DOUBLE PRECISION ZERO
      INTEGER LCKS(20)
      INTEGER IPTRLU, IPTINI 
      INTRINSIC DBLE
      PARAMETER (ZERO=0.0D0)
      LCKS(1) = 0
        IF (IPTRLU.EQ.IPTBEG) THEN
         IPTRLU = IPTBEG - LREQ
         IPT    = IPTRLU + 1
         IPTINI = IPT
         A(IPT) = DBLE(LREQ)
         A(IPT+1) = ZERO
         A(IPT+2) = ZERO
         A(IPT+3) = DBLE(INODE)
        ELSE
         IPT = IPTRLU -LREQ+1
         A(IPT)   = DBLE(LREQ)
         A(IPT+1) = DBLE(IPTRLU +1)
         A(IPT+2) = ZERO
         A(IPT+3) = DBLE(INODE)
         A(IPTRLU +3) = DBLE(IPT)
         IPTRLU = IPT - 1
        ENDIF
         PTRAST(INODE) = IPT+4
      RETURN
      END
      SUBROUTINE MC51MD(N,INODE,IW,LIW,A,LA,
     *     PTRIST, PTRAST,IFINB,LKJIB,LKJIT)
C
C
C
      INTEGER N,LA,LIW,INODE,IFINB,LKJIB
      DOUBLE PRECISION    A(LA)
      INTEGER IW(LIW)
      DOUBLE PRECISION    VALPIV
      INTEGER APOS, POSELT, UUPOS, PTRIST(N), PTRAST(N)
      INTEGER LKJIT
      INTEGER IOLDPS,NFRONT,NPIV,NASS,JROW2
      INTEGER NEL2,NPIVP1,KROW,LPOS,NEL
      DOUBLE PRECISION ONE, ALPHA
      PARAMETER (ONE=1.0D0, ALPHA=-1.0)
      EXTERNAL DGER 
        POSELT = PTRAST(INODE)
        IOLDPS = PTRIST(INODE)
        NFRONT = IW(IOLDPS)
        NPIV   = IW(IOLDPS+1)
        NASS   = IW(IOLDPS+2)
        NPIVP1 = NPIV + 1
        NEL    = NFRONT - NPIVP1
        IFINB  = 0
        IF (IW(IOLDPS+3).LE.0) THEN
          IF (NASS.LT.LKJIT) THEN
           IW(IOLDPS+3) = NASS
          ELSE
           IW(IOLDPS+3) = MIN0(NASS,LKJIB)
          ENDIF
        ENDIF
        JROW2 = IW(IOLDPS+3)
        NEL2   = JROW2 - NPIVP1
        IF (NEL2.EQ.0) THEN
         IF (JROW2.EQ.NASS) THEN
          IFINB        = -1
         ELSE
          IFINB        = 1
          IW(IOLDPS+3) = MIN0(JROW2+LKJIB,NASS)
          IW(IOLDPS+4) = NPIVP1+1
         ENDIF
        ELSE
         APOS   = POSELT + NPIV*(NFRONT + 1)
         VALPIV = ONE/A(APOS)
         LPOS   = APOS + NFRONT
         DO 541 KROW = 1,NEL2
             A(LPOS) = A(LPOS)*VALPIV
             LPOS    = LPOS + NFRONT
 541     CONTINUE
         LPOS   = APOS + NFRONT
         UUPOS  = APOS+1
         CALL DGER (NEL,NEL2,ALPHA,A(UUPOS),1,A(LPOS),NFRONT,
     *              A(LPOS+1),NFRONT)
        ENDIF
        RETURN
        END
      SUBROUTINE MC51ND(N,INODE,IW,LIW,A,LA,
     *       PTRIST,PTRAST,IFINB)
      INTEGER N,LA,LIW,INODE,IFINB
      DOUBLE PRECISION    A(LA)
      INTEGER IW(LIW)
      DOUBLE PRECISION    ALPHA,VALPIV
      INTEGER APOS, POSELT,UUPOS,
     *        PTRIST(N), PTRAST(N)
      INTEGER IOLDPS,NFRONT,NPIV,NASS,KROW
      INTEGER NEL,LPOS,ICOL,NEL2,IRWPOS, NROW
      INTEGER NPIVP1
      DOUBLE PRECISION ONE
      PARAMETER (ONE=1.0D0)
      EXTERNAL DAXPY 
        POSELT = PTRAST(INODE)
        IOLDPS = PTRIST(INODE)
        NFRONT = IW(IOLDPS)
        NPIV   = IW(IOLDPS+1)
        NASS   = IW(IOLDPS+2)
        NROW   = IW(IOLDPS+5)
        NPIVP1 = NPIV + 1
        NEL    = NROW - NPIVP1
        NEL2   = NASS - NPIVP1
        IFINB  = 0
        IF (NPIVP1.EQ.NASS) IFINB = 1
        APOS   = POSELT + NPIV*(NFRONT + 1)
        VALPIV = ONE/A(APOS)
        LPOS   = APOS + NFRONT
        DO 541 KROW = 1,NEL
             A(LPOS) = A(LPOS)*VALPIV
             LPOS    = LPOS + NFRONT
 541    CONTINUE
        LPOS   = APOS + NFRONT
        UUPOS  = APOS+1
        DO 440 ICOL = 1,NEL
             IRWPOS  = LPOS + 1
             ALPHA   = -A(LPOS)
             CALL DAXPY (NEL2,ALPHA,A(UUPOS),1,A(IRWPOS),1)
             LPOS    = LPOS + NFRONT
  440   CONTINUE
        RETURN
        END
      SUBROUTINE MC51OD(N,INODE,IW,LIW,A,LA,PTRIST,PTRAST)
      INTEGER N,INODE,LA,LIW
      DOUBLE PRECISION    A(LA)
      INTEGER IW(LIW)
      DOUBLE PRECISION    ALPHA,VALPIV
      INTEGER APOS, POSELT, UUPOS, PTRIST(N), PTRAST(N)
      INTEGER IOLDPS,NFRONT,NPIV, NROW
      INTEGER LPOS,JROW,IRWPOS, NCOL1, NROW1
      DOUBLE PRECISION ONE
      PARAMETER (ONE=1.0D0)
 
      EXTERNAL DAXPY  
 
        POSELT = PTRAST(INODE)
        IOLDPS = PTRIST(INODE)
        NFRONT = IW(IOLDPS)
        NPIV   = IW(IOLDPS+1)
        NROW   = IW(IOLDPS+5)
C
        NCOL1    = NFRONT - (NPIV + 1)
        NROW1    = NROW - (NPIV + 1)
        IF (NROW1.EQ.0) GO TO 650
C
        APOS   = POSELT + (NPIV)*NFRONT + NPIV
        VALPIV = ONE/A(APOS)
        LPOS   = APOS + NFRONT
        DO 340 JROW = 1, NROW1
            A(LPOS) = VALPIV*A(LPOS)
            LPOS    = LPOS + NFRONT
  340   CONTINUE
C
        IF (NCOL1.EQ.0) GO TO 650
C
        LPOS   = APOS + NFRONT
        UUPOS  = APOS+1
        DO 440 JROW = 1,NROW1
             IRWPOS  = LPOS + 1
             ALPHA   = -A(LPOS)
             CALL DAXPY (NCOL1,ALPHA,A(UUPOS),1,A(IRWPOS),1)
             LPOS    = LPOS + NFRONT
  440   CONTINUE
C
  650   RETURN
        END
C
C
      SUBROUTINE MC51PD(A,LA,JROW1,N1, M1,
     *       NASS,K, DISPL,POSELT,ISPON,ISPON3,LKJPAR)
      INTEGER  LA, JROW1, N1, M1, NASS, K, DISPL,
     *         POSELT, ISPON, ISPON3, LKJPAR
      DOUBLE PRECISION    A(LA)
C
C
C
C
C
      INTEGER NPIV, NEL1,NEL11,LPOS2,LPOS1,LPOS, LPOS3
      INTEGER JROW2,JROW3
      DOUBLE PRECISION ONE, ALPHA
      PARAMETER (ONE=1.0D0, ALPHA=-1.0)
   
      EXTERNAL DTRSM , DGEMM 
        NPIV = K+DISPL 
        NEL1  = M1 - NASS
C
        IF (NEL1.EQ.0) GO TO 500
C
        JROW2 = MIN0(JROW1+ISPON-1,NEL1)
C
        IF ((NEL1.LT.ISPON3).OR.(NPIV.LT.LKJPAR)) JROW2 = NEL1
C
        JROW3  = JROW2-JROW1+1
C
        LPOS3  = POSELT + DISPL*N1 + DISPL
C
        LPOS2  = POSELT + (NASS+JROW1-1)*N1 + DISPL
C
C
        CALL DTRSM ('L','L','N','N',K,JROW3,ONE,A(LPOS3),N1,
     *              A(LPOS2),N1)
        NEL11  = N1 - NPIV
        IF (NEL11.EQ.0) GO TO 500
C
        LPOS   = LPOS2 + K
        LPOS1  = LPOS3 + K
C
        CALL DGEMM ('N','N',NEL11,JROW3,K,ALPHA,A(LPOS1),
     *          N1,A(LPOS2),N1,ONE,A(LPOS),N1)
  500   RETURN
        END
      SUBROUTINE MC51QD(NTASKS,N,INODE,IW,LIW,
     *       A,LA,IFLAG,IERROR,ND, FILS,FRERE,
     *       MAXFRW,OPASSW, IPTA,PTRIST,PTRAST,PTRARW, 
     *       PTRAIW,ITLOC, LKJIB, NIRBDU,AGAIN,ALOCLU,
     *       LENBUD, LENA, IPTEND, IPTBEG, 
     *       NBNODE, NBACTI, LCKS, LRLU, IPTRLU, 
     *       IPTINI, IWPOS, POSFAC, LRLUS, NBLEC, 
     *       ICNTL, KEEP)
C
C
C
C
C
C
      INTEGER NBUD,ICNTL(20)
      PARAMETER (NBUD=29)
      INTEGER N,LIW,LA
      INTEGER KEEP(50)
      INTEGER NTASKS,IFLAG,IERROR,LKJIB,INODE,MAXFRW,
     *        LENBUD,LENA,IPTEND,IPTBEG,NBNODE,NBACTI,
     *        LRLU, IPTRLU, IPTINI, IWPOS, LRLUS,
     *        NBLEC, POSFAC, SIZFR
      INTEGER IW(LIW), ITLOC(N),NIRBDU,
     *        IPTA(NBUD), PTRARW(N), PTRAIW(N), ND(N),
     *        FILS(N), FRERE(N), PTRIST(N), PTRAST(N)
      INTEGER LCKS(20)
      DOUBLE PRECISION    A(LA) 
      DOUBLE PRECISION  OPASSW
      LOGICAL AGAIN,ALOCLU
C
C
C
C
C
C
      INTEGER LP
      INTEGER IN,NUMSTK,NASS,ISON,IFSON,NASS1,IELL
      INTEGER NFRONT,ISTCHK,LSTK,LREQ,LAELL,IPT,LSIZ,IRES,K
      INTEGER LAPOS2,NEWEL1,INEW1,J1,JT1,INEW,NTOTFS,J2
      INTEGER NFS,NELIM,JJ,JJ1,JJ2,J3,J,
     *        NEWEL,IBROT,IORG,I,IP1
      INTEGER IP2,K1,K2,IASTK,IACHK,NFSON1,NFSON,JPOS,ICT11
      INTEGER JK,IJROW,NBCOL,ICT13,NUMORG,IOLDPS,IOLDP2,J4
      INTEGER APOS, APOS2, AINPUT, POSELT, POSEL1, ICT12
      INTEGER IDES
      LOGICAL ISONLU,IOK
      INTRINSIC DBLE
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0, IDES = 6)
      EXTERNAL MC51KD, MC51UD, MC51ZD
        IN = INODE
C
C
        NUMORG = 0
 3      NUMORG = NUMORG + 1
        IN = FILS(IN)
        IF (IN.GT.0) GO TO 3
        NUMSTK =  0
        NASS =  0
        IFSON =  -IN
        ISON = IFSON
        IF (ISON.EQ.0) GO TO 12
 8      NUMSTK = NUMSTK + 1
        NASS = NASS + IW(PTRIST(ISON)+1)
        ISON=FRERE(ISON)
        IF (ISON.GT.0) GO TO 8
 12     NFRONT = ND(INODE) + NASS
        MAXFRW = MAX0(MAXFRW,NFRONT)
        NASS1 = NASS + NUMORG
C
        LAELL = NFRONT*NFRONT
        IF (NTASKS.EQ.1) THEN
         IF (LRLU.LT.LAELL) GOTO 630
         LRLU     = LRLU - LAELL
         POSELT   = POSFAC
         POSFAC   = POSFAC + LAELL
        ELSE
         LREQ = LAELL + 3
C
         CALL MC51ZD(A, LA, IPTA, LREQ, IPT, LSIZ, IRES,
     *    LENA,NBACTI,LCKS)
C
         IF (IRES.LT.0) THEN
            NBNODE = NBNODE -1
         ENDIF
         IF (IRES.EQ.-2) GOTO 625
         IF (IRES.EQ.-1) GOTO 620
         POSELT = IPT+3
        ENDIF
C
             NBACTI = NBACTI+1
         POSEL1 = POSELT - NFRONT
         LAPOS2 = POSELT + LAELL - 1
         DO 230 K=POSELT,LAPOS2
           A(K) = ZERO
  230    CONTINUE
         LREQ = 2*NFRONT+ IDES
         IOK = .FALSE.
        IF ((IWPOS +LREQ).LE.NIRBDU) IOK = .TRUE.
        IOLDPS = IWPOS
        IWPOS  = IWPOS + LREQ
        IF (.NOT.IOK) GO TO 610
C
        IOLDP2 = IOLDPS + (IDES-1)
        NEWEL = IOLDP2 + NASS1
        NEWEL1= NASS1
C
C
        IN = INODE
        INEW = IOLDPS + IDES
        INEW1= 1
 73     J1 = PTRAIW(IN)+2
        JT1        = IW(J1)
        IW(J1)     = INEW1
        ITLOC(JT1) = INEW1
        IW(INEW)   = JT1
        INEW = INEW + 1
        INEW1= INEW1+ 1
        IN = FILS(IN)
        IF (IN.GT.0) GO TO 73
C
C
        IF (NUMSTK.NE.0) THEN
         NTOTFS = NUMORG
         ISON =  IFSON
         ICT11  = IOLDP2 + NFRONT
         DO 100 IELL=1,NUMSTK
          J2    = PTRIST(ISON)
          ISON  = FRERE(ISON)
          NFS   = IW(J2+1)
          NFSON = IW(J2+2)
          NELIM = IW(J2+3)
          LSTK  = NFSON - NELIM 
          J1 = J2 + NFSON + IDES + NELIM
          J2 = J1 + LSTK - 1
          J3 = J1 + NFS -1
          IF (NFS.EQ.0) GO TO 75
C
C
          DO 74 JJ=J1,J3
            NTOTFS            = NTOTFS + 1
            JT1               = IW(JJ)
            IW(ICT11+NTOTFS)  = JT1
            ITLOC(JT1)        = NTOTFS
            IW(JJ)            = NTOTFS
            IW(IOLDP2+NTOTFS) = IW(JJ-NFSON)
  74      CONTINUE
C
C
  75      J1 = J3 + 1
          IF (NASS1.NE.NFRONT) THEN
           DO 90 JJ=J1,J2
            J = IW(JJ)
            IF (ITLOC(J).EQ.0) THEN
             NEWEL      = NEWEL + 1
             NEWEL1     = NEWEL1+ 1
             IW(NEWEL)  = J
             IW(JJ)     = NEWEL1
             ITLOC(J)   = NEWEL1
            ELSE
             IW(JJ)     = ITLOC(J)
            ENDIF
   90      CONTINUE
          ELSE
           DO 92 JJ=J1,J2
            IW(JJ) = ITLOC(IW(JJ))
   92      CONTINUE
          ENDIF
  100    CONTINUE
        ENDIF
C
        IBROT = INODE
        DO 180 IORG=1,NUMORG
          J1 = PTRAIW(IBROT)+2
          IBROT = FILS(IBROT)
          J2 = J1 + IW(J1-2) - IW(J1-1)
          J1 = J1 +1
          IF (J1.LE.J2) THEN
           DO 170 JJ=J1,J2
            J   = IW(JJ)
            IF (ITLOC(J).EQ.0) THEN
             NEWEL      = NEWEL + 1
             NEWEL1     = NEWEL1+ 1
             IW(NEWEL)  = J
             IW(JJ)     = NEWEL1
             ITLOC(J)   = NEWEL1
            ELSE
             IW(JJ)     = ITLOC(J)
            ENDIF
  170      CONTINUE
          ENDIF
  180   CONTINUE
C
        IP1   = IOLDPS + NASS1+ IDES
        IP2   = IOLDPS + IDES + NFRONT - 1
        DO 183 I=IP1,IP2
          IW(I+NFRONT) = IW(I)
  183   CONTINUE
        IP1   = IOLDPS + IDES
        IP2   = IOLDPS + IDES + NUMORG - 1
        DO 184 I=IP1,IP2
          IW(I+NFRONT) = IW(I)
  184   CONTINUE
        K1 = IOLDPS + IDES + NUMORG
        K2 = K1 + NFRONT - 1 + NASS
        DO 554 K=K1,K2
         I        = IW(K)
         ITLOC(I) = 0
  554   CONTINUE
C
C
        IF (NUMSTK.EQ.0) GO TO 290
        ISON   = IFSON
        DO 280 IELL=1,NUMSTK
          ISTCHK = PTRIST(ISON)
          NFS   = IW(ISTCHK+1)
          NFSON = IW(ISTCHK+2)
          NELIM = IW(ISTCHK+3)
          LSTK  = NFSON - NELIM 
          SIZFR  = LSTK*LSTK
          OPASSW = OPASSW + DBLE(SIZFR)
          J1     = ISTCHK + NFSON + IDES + NELIM
          J2     = J1 + LSTK - 1
          IF (NTASKS.EQ.1) THEN
             IACHK  = PTRAST(ISON)
             NFSON1 = LSTK
          ELSE
            ISONLU = (PTRAST(ISON).LE.IPTBEG)
            IF (ISONLU) THEN
                NBLEC = NBLEC +1
            ENDIF
            IASTK  = PTRAST(ISON)
            IF (ISONLU) THEN
             IACHK =  IASTK
             NFSON1 = LSTK
            ELSE
             IACHK  = IASTK + NFSON*NELIM + NELIM
             NFSON1 = NFSON
            ENDIF
          ENDIF
          DO 270 JJ=J1,J2
            APOS = POSEL1 + IW(JJ)*NFRONT
            DO 268 JJ1=1,LSTK
             JJ2 = APOS+IW(J1+JJ1-1)-1
             A(JJ2) = A(JJ2) + A(IACHK+JJ1-1)
  268       CONTINUE
            IACHK = IACHK + NFSON1
  270     CONTINUE
C
C
          J3 = J1 + NFS
          DO 275 JJ=J3,J2
           IW(JJ) = IW(JJ-NFSON)
  275     CONTINUE
          IF (NFS.NE.0) THEN
C
C
            J3 = J3 -1
            DO 278 JJ=J1,J3
             JPOS = IW(JJ) + ICT11
             IW(JJ) = IW(JPOS)
  278       CONTINUE
          ENDIF
      IF (NTASKS.EQ.1) THEN
         IPTRLU = IPTRLU + SIZFR
         LRLU   = LRLU + SIZFR
      ELSE
        IF (ISONLU) THEN
          CALL MC51KD(N, A, ISON, PTRAST, IPTBEG,
     *       LRLU, LRLUS, IPTRLU, IPTINI,LCKS)
              NBLEC = NBLEC -1
        ELSE
          IPT = IASTK - 3
          CALL MC51UD(A,LA,IPTA, IPT,
     *       IPTEND, IPTBEG,LCKS)
        ENDIF
       ENDIF
C
C
          ISON   = FRERE(ISON)
  280   CONTINUE
C
  290   IBROT = INODE
        DO 320 IORG=1,NUMORG
          JK = PTRAIW(IBROT)
          AINPUT = PTRARW(IBROT)
          IBROT = FILS(IBROT)
          JJ = JK + 1
          J1 = JJ + 1
          J2 = J1 + IW(JK)
          J3 = J2 + 1
          J4 = J2 - IW(JJ)
          IJROW = IW(J1)
          ICT12 = POSELT - NFRONT+ IJROW - 1
          DO 300 JJ=J1,J2
            APOS2 = ICT12 + IW(JJ)*NFRONT
            A(APOS2) = A(APOS2) + A(AINPUT)
            AINPUT = AINPUT + 1
  300     CONTINUE
          IF (J3.GT.J4) GO TO 320
          ICT13 = POSELT + (IJROW-1)*NFRONT
          NBCOL = J4 - J3 + 1
          DO 310 JJ=1,NBCOL
           JJ1 = ICT13+IW(J3+JJ-1)-1
           A(JJ1) = A(JJ1) + A(AINPUT+JJ-1)
  310     CONTINUE
  320   CONTINUE
C
        NASS = NASS1
        PTRAST(INODE) = POSELT
        PTRIST(INODE) = IOLDPS
        IW(IOLDPS)   = NFRONT
        IW(IOLDPS+1) = 0
        IW(IOLDPS+2) =  NASS1
        IW(IOLDPS+3) = -NASS1
        IW(IOLDPS+4) = 1
        IW(IOLDPS+5) = NFRONT
        IF (NASS.GT.KEEP(3)) THEN
          LKJIB = KEEP(6)
        ELSE
          LKJIB = -KEEP(5)
        ENDIF
      GOTO 640
C
  610 CONTINUE
         NBACTI = NBACTI-1
         NBNODE = NBNODE-1
       IFLAG = -8
       IERROR = LREQ
       IF ((ICNTL(1).GE.0).AND.(ICNTL(4).GE.1)) THEN
       LP = ICNTL(1)
       WRITE(LP,'(/A)') 'Failure in integer allocation during assembly'
       ENDIF
       GO TO 640
  620 CONTINUE
C
      IF ((LREQ.GT.LENA).AND.(LREQ.GT.LENBUD)) THEN
        IFLAG = -9
        IERROR = LREQ
        IF ((ICNTL(1).GE.0).AND.(ICNTL(4).GE.1)) THEN
        LP = ICNTL(1)
        WRITE(LP,'(/A)') 'Failure in real allocation during assembly'
        WRITE(LP,'(A,I8)') 'Space required in active area was : ',LREQ
        ENDIF
        GOTO 640
      ENDIF
C
C
      AGAIN  = .TRUE.
      ALOCLU = .TRUE.
      INODE = -INODE
      GOTO 640
C
  625 CONTINUE
C
       IFLAG = -9
       IERROR = LREQ
       GOTO 640
C
  630  CONTINUE
C
       IFLAG = -9
       IERROR = LAELL-LRLU
C
 640  RETURN
      END
      SUBROUTINE MC51RD(N,INODE,IW,LIW,A,LA,
     *  JROW1, PTRIST,PTRAST,LKJIB,ISPON2)
      INTEGER  N, LA, LIW, IOLDPS, NFRONT, NASS,
     *         NPIV, NPBEG,JROW2
      DOUBLE PRECISION     A(LA)
      INTEGER  IW(LIW)
      INTEGER  INODE, POSELT, JROW1, PTRIST(N),
     *         PTRAST(N), LKJIB, ISPON2
C
      INTEGER NEL1, NEL11, JROW3, LPOS, LPOS1, LPOS2
      DOUBLE PRECISION ONE, ALPHA
      PARAMETER (ONE=1.0D0, ALPHA=-1.0)
    
      EXTERNAL DTRSM , DGEMM  
 
        POSELT = PTRAST(INODE)
        IOLDPS = PTRIST(INODE)
        NFRONT = IW(IOLDPS)
        NASS   = IW(IOLDPS+2)
        NPIV   = IW(IOLDPS+1)
        NEL1   = NASS - NPIV
        NPBEG  = NPIV - LKJIB + 1
        NEL11  = NFRONT - NPIV
        JROW2 = MIN0(JROW1+ISPON2-1,NEL1)
        JROW3  = JROW2-JROW1+1
        NEL1   = JROW3
        LPOS2  = POSELT + (NPIV+JROW1-1)*NFRONT + NPBEG - 1
        POSELT = POSELT + (NPBEG-1)*NFRONT + NPBEG - 1
        CALL DTRSM ('L','L','N','N',LKJIB,JROW3,ONE,A(POSELT),
     *               NFRONT,A(LPOS2),NFRONT)
        LPOS   = LPOS2 + LKJIB
        LPOS1  = POSELT + LKJIB
        CALL DGEMM ('N','N',NEL11,NEL1,LKJIB,ALPHA,A(LPOS1),
     *          NFRONT,A(LPOS2),NFRONT,ONE,A(LPOS),NFRONT)
  500   RETURN
        END
      SUBROUTINE MC51SD(N,INODE,IW,LIW,A,LA,
     *    PTRIST,PTRAST,LKJIB,LKJIT)
      INTEGER N,LA,LIW
      DOUBLE PRECISION    A(LA)
      INTEGER IW(LIW), LKJIB, INODE
      INTEGER POSELT, PTRIST(N), PTRAST(N)
      INTEGER IOLDPS, NFRONT, NPIV, NASS, JROW2, NPBEG
      INTEGER NONEL, LKABS, LKJIW, NEL1, NEL11
      INTEGER LBP, IPOS, IPOSEL, KPOS, LPOS2
      INTEGER LPOS1,LPOS,LBPT,I1,K1,II,ISWOP,LBP1
      INTEGER LKJIT
      INTEGER IDES
      PARAMETER (IDES=6)
      DOUBLE PRECISION ONE, ALPHA
      PARAMETER (ONE=1.0D0, ALPHA=-1.0)
    
      EXTERNAL DTRSM , DGEMM , DSWAP 
 
        POSELT = PTRAST(INODE)
        IOLDPS = PTRIST(INODE)
        IPOSEL = POSELT
        NFRONT = IW(IOLDPS)
        NPIV   = IW(IOLDPS+1)
        NASS   = IW(IOLDPS+2)
        JROW2  = IABS(IW(IOLDPS+3))
        NPBEG  = IW(IOLDPS+4)
        NONEL         = JROW2 - NPIV + 1
        IF (LKJIB.GT.0) NONEL = -NONEL
        LKABS         = IABS(LKJIB)
        IF ((NASS-NPIV).GE.LKJIT) THEN
          LKJIB       = LKJIB - NONEL
          LKABS       = IABS(LKJIB)
          IW(IOLDPS+3)= MIN0(NPIV+LKABS,NASS)
        ELSE
          IW(IOLDPS+3) = NASS
        ENDIF
        IW(IOLDPS+4) = NPIV + 1
        NEL1   = NASS - JROW2
        LKJIW  = NPIV - NPBEG + 1
        NEL11  = NFRONT - NPIV
        IF ((NEL1.EQ.0).OR.(LKJIW.EQ.0)) GO TO 500
        LPOS2  = POSELT + JROW2*NFRONT + NPBEG - 1
         POSELT = POSELT + (NPBEG-1)*NFRONT + NPBEG - 1
         CALL DTRSM ('L','L','N','N',LKJIW,NEL1,ONE,A(POSELT),NFRONT,
     *               A(LPOS2),NFRONT)
        LPOS   = LPOS2 + LKJIW
        LPOS1  = POSELT + LKJIW
        CALL DGEMM ('N','N',NEL11,NEL1,LKJIW,ALPHA,A(LPOS1),
     *          NFRONT,A(LPOS2),NFRONT,ONE,A(LPOS),NFRONT)
  500   LBP = JROW2 - NPIV
         LBPT  = LBP + LBP
        IF  ((NEL1.GE.LBPT).AND.(NEL1.GE.LKABS)) THEN
         I1 = IOLDPS + IDES + NPIV
         K1 = IOLDPS + IDES + NASS - LBP
         DO 10 II=1,LBP
          ISWOP  = IW(I1)
          IW(I1) = IW(K1)
          IW(K1) = ISWOP
          I1     = I1 +1
          K1     = K1 + 1
  10     CONTINUE
         IPOS = IPOSEL + NPIV*NFRONT
         KPOS = IPOSEL + (NASS-LBP)*NFRONT
         LBP1 = LBP * NFRONT
         CALL DSWAP (LBP1,A(IPOS),1,A(KPOS),1)
        ENDIF
  700   RETURN
        END
      SUBROUTINE MC51TD(A,LA,NPIVB,NFRONT,
     *                       NROW,NPIV,NASS,POSELT)
      INTEGER NPIVB,NASS,LA
      DOUBLE PRECISION    A(LA)
      INTEGER APOS, POSELT
      INTEGER NFRONT, NPIV, NASSL, NROW
C
      INTEGER LPOS, LPOS1, LPOS2, NEL1, NEL11, NPIVE
      DOUBLE PRECISION ONE, ALPHA
      PARAMETER (ONE=1.0D0, ALPHA=-1.0)
    
      EXTERNAL DTRSM , DGEMM  
 
        NEL1   = NFRONT - NASS
        NEL11  = NROW - NPIV
        NPIVE  = NPIV - NPIVB
        NASSL  = NASS - NPIVB
        APOS   = POSELT + NPIVB*NFRONT + NPIVB
        LPOS2  = APOS + NASSL
C
        CALL DTRSM ('R','U','N','U',NEL1,NPIVE,ONE,A(APOS),NFRONT,
     *              A(LPOS2),NFRONT)
        IF (NEL11.EQ.0) GO TO 500
        LPOS   = LPOS2 + NFRONT*NPIVE
        LPOS1  = APOS + NFRONT*NPIVE
        CALL DGEMM ('N','N',NEL1,NEL11,NPIVE,ALPHA,A(LPOS2),
     *          NFRONT,A(LPOS1),NFRONT,ONE,A(LPOS),NFRONT)
  500   RETURN
        END
      SUBROUTINE MC51UD(A, LA, IPTA, IPT,
     *       IPTEND, IPTBEG, LCKS)
C
C
      INTEGER NBUD
      PARAMETER (NBUD=29)
      INTEGER LA,IPTA(NBUD),IPTEND, IPTBEG
      INTEGER LCKS(20)
      DOUBLE PRECISION A(LA)
      INTEGER IPT,IPTOLD,LSIZ,IFW,LSIZP1,IPT1,IPTBUD
      INTEGER IBW,IHEAD
      DOUBLE PRECISION ZERO
      INTRINSIC DBLE, INT
      PARAMETER (ZERO=0.0D0)
      LCKS(1) = 0
      IF (IPT.GE.IPTEND) THEN
       IPTOLD = IPTA(NBUD)
       IPTA(NBUD) = IPT
       A(IPT+1) = ZERO
       A(IPT+2) = DBLE(IPTOLD)
       IF (IPTOLD.GT.0) A(IPTOLD+1) = DBLE(IPT)
      ELSE
  45  LSIZ = INT(A(IPT)+0.5)
      IFW    = -1
      LSIZP1 = LSIZ + 1
      IPT1   = IPT - IPTBEG
      IF (((IPT1+2**LSIZP1-1)/2**LSIZP1)*2**LSIZP1.EQ.
     *      IPT1+2**LSIZP1-1) IFW = 1
      IPTBUD = IPT + IFW*2**LSIZ
      IF (IPTBUD.LT.IPTEND .AND. IPTBUD.GT.IPTBEG .AND.
     *    INT(A(IPTBUD+1)+0.5).GE.0 .AND.
     *    INT(A(IPTBUD)+0.5).EQ.LSIZ) THEN
        IFW = INT(A(IPTBUD+2)+0.5)
        IBW = INT(A(IPTBUD+1)+0.5)
        IF (IBW.EQ.0) IPTA(LSIZ) = IFW
        IF (IBW.GT.0) A(IBW+2)   = DBLE(IFW)
        IF (IFW.GT.0) A(IFW+1)   = DBLE(IBW)
        IPT    = MIN0(IPT,IPTBUD)
        A(IPT) = DBLE(LSIZ + 1)
        GO TO 45
      ELSE
        IHEAD = IPTA(LSIZ)
        IF (IHEAD.GT.0) A(IHEAD+1) = DBLE(IPT)
        A(IPT+1)   = ZERO
        A(IPT+2)   = DBLE(IHEAD)
        IPTA(LSIZ) = IPT
      ENDIF
      ENDIF
C
      RETURN
      END
      SUBROUTINE MC51VD(N,NZ,VAL,IRN,ICN,RNOR,
     *      COLSCA,ROWSCA,MPRINT)
C
      INTEGER   N, NZ
      DOUBLE PRECISION      VAL(NZ),RNOR(N),COLSCA(N)
      DOUBLE PRECISION      ROWSCA(N)
      INTEGER   IRN(NZ),ICN(NZ)
      INTEGER   MPRINT,I,J,K
      INTRINSIC SQRT
      DOUBLE PRECISION    VDIAG, ZERO
      PARAMETER (ZERO=0.0D0)
      DO 10 I=1,N
       RNOR(I)   = DBLE(1.)
  10  CONTINUE
      DO 100 K=1,NZ
          I = IRN(K)
          IF ((I.GT.N).OR.(I.LE.0)) GOTO 100
          J = ICN(K)
          IF (I.EQ.J) THEN
            VDIAG = ABS(VAL(K))
            IF (VDIAG.GT.ZERO) THEN
              RNOR(J) = 1./(SQRT(VDIAG))
            ENDIF
          ENDIF
 100   CONTINUE
       DO 110 I=1,N
        COLSCA(I) = RNOR(I)
        ROWSCA(I) = RNOR(I)
 110   CONTINUE
      IF (MPRINT.GE.0) WRITE(MPRINT,'(A)') 'End of diagonal scaling'
      RETURN
      END
      SUBROUTINE MC51WD(N, NZ, VAL, ROWIND, COLIND,
     *                  RNOR, CNOR, WNOR, MPRINT, MP, NSCA)
      INTEGER N, NZ
      DOUBLE PRECISION    VAL(NZ),RNOR(N),CNOR(N),
     *        WNOR(5*N)
      INTEGER COLIND(NZ),ROWIND(NZ)
      INTEGER J,I,K
      INTEGER MPRINT,MP,NSCA
      INTEGER IFAIL9
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
      EXTERNAL MC29AD 
      DO 15 I=1,N
       RNOR(I)   = ZERO
       CNOR(I)   = ZERO
  15  CONTINUE
      CALL MC29AD (N,N,NZ,VAL,ROWIND,COLIND,
     *   RNOR,CNOR,WNOR, MP,IFAIL9)
      DO 30 I=1,N
       CNOR(I) = EXP(CNOR(I))
       RNOR(I) = EXP(RNOR(I))
  30  CONTINUE
      IF ((NSCA.EQ.5).OR.(NSCA.EQ.6)) THEN
        DO 100 K=1,NZ
          I   = ROWIND(K)
          J   = COLIND(K)
          IF (MIN(I,J).LT.1 .OR. I.GT.N .OR. J.GT.N) GOTO 100
          VAL(K) = VAL(K) * CNOR(J) * RNOR(I)
 100    CONTINUE
      ENDIF
C
      IF (MPRINT.GE.0) 
     *   WRITE(MPRINT,'(A)') 'End of scaling using MC29'
      RETURN
      END
      SUBROUTINE MC51XD(N,NZ,IRN,ICN,VAL,
     *    RNOR,CNOR,COLSCA,ROWSCA,MPRINT)
C
      INTEGER N, NZ
      DOUBLE PRECISION    VAL(NZ),RNOR(N),CNOR(N)
      DOUBLE PRECISION    COLSCA(N),ROWSCA(N)
      DOUBLE PRECISION    CMIN,CMAX,RMIN,ARNOR,ACNOR
      INTEGER IRN(NZ), ICN(NZ)
      DOUBLE PRECISION    VDIAG
      INTEGER MPRINT
      INTEGER I,J,K
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
      DO 50 J=1,N
       CNOR(J)   = ZERO
       RNOR(J)   = ZERO
  50  CONTINUE
      DO 100 K=1,NZ
          I = IRN(K)
          J = ICN(K)
          IF ((I.LE.0).OR.(I.GT.N).OR.
     *        (J.LE.0).OR.(J.GT.N)) GOTO 100
            VDIAG = ABS(VAL(K))
            IF (VDIAG.GT.ABS(CNOR(J))) THEN
              CNOR(J) =     DBLE(VDIAG)
            ENDIF
            IF (VDIAG.GT.ABS(RNOR(I))) THEN
              RNOR(I) =     DBLE(VDIAG)
            ENDIF
 100   CONTINUE
      IF (MPRINT.GE.0) THEN
       CMIN = ABS(CNOR(1))
       CMAX = ABS(CNOR(1))
       RMIN = ABS(RNOR(1))
       DO 111 I=1,N
        ARNOR = ABS(RNOR(I))
        ACNOR = ABS(CNOR(I))
        IF (ACNOR.GT.CMAX) CMAX=ACNOR
        IF (ACNOR.LT.CMIN) CMIN=ACNOR
        IF (ARNOR.LT.RMIN) RMIN=ARNOR
 111   CONTINUE
       WRITE(MPRINT,'(/A,A)') '**** Statistics of matrix prior to ',
     *                 'row and column scaling'
       WRITE(MPRINT,'(A,1PD12.4)') 'Maximum max-norm of columns:',CMAX
       WRITE(MPRINT,'(A,1PD12.4)') 'Minimum max-norm of columns:',CMIN
       WRITE(MPRINT,'(A,1PD12.4)') 'Minimum max-norm of rows   :',RMIN
      ENDIF
      DO 120 J=1,N
       IF (DBLE(CNOR(J)).LE.DBLE(ZERO)) THEN
         CNOR(J)   = 1.
       ELSE
         CNOR(J)   = 1./CNOR(J)
       ENDIF
 120  CONTINUE
      DO 130 J=1,N
       IF (DBLE(RNOR(J)).LE.DBLE(ZERO)) THEN
         RNOR(J)   = 1.
       ELSE
         RNOR(J)   = 1./RNOR(J)
       ENDIF
 130  CONTINUE
       DO 110 I=1,N
        ROWSCA(I) = ROWSCA(I)* RNOR(I)
        COLSCA(I) = COLSCA(I) * CNOR(I)
 110   CONTINUE
      IF (MPRINT.GE.0)
     *  WRITE(MPRINT,'(A)') 'End of scaling by max in row and column'
      RETURN
      END
      SUBROUTINE MC51YD(N,NZ,VAL,IRN,ICN,
     *       CNOR,COLSCA,MPRINT)
      INTEGER N,NZ
      DOUBLE PRECISION VAL(NZ),CNOR(N),COLSCA(N)
      INTEGER IRN(NZ), ICN(NZ)
      DOUBLE PRECISION VDIAG
      INTEGER MPRINT
      INTEGER I,J,K
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
      DO 10 J=1,N
       CNOR(J)   = ZERO
  10  CONTINUE
      DO 100 K=1,NZ
        I = IRN(K)
        J = ICN(K)
        IF ((I.LE.0).OR.(I.GT.N).OR.
     *      (J.LE.0).OR.(J.GT.N)) GOTO 100
        VDIAG = ABS(VAL(K))
        IF (VDIAG.GT.ABS(CNOR(J))) THEN
           CNOR(J) =     DBLE(VDIAG)
        ENDIF
 100  CONTINUE
      DO 110 J=1,N
       IF (CNOR(J).EQ.ZERO) THEN
         CNOR(J)   = 1.
       ELSE
         CNOR(J)   = 1./CNOR(J)
       ENDIF
 110  CONTINUE
       DO 215 I=1,N
        COLSCA(I) = COLSCA(I) * CNOR(I)
 215   CONTINUE
      IF (MPRINT.GE.0) WRITE(MPRINT,'(A)') 'End of column scaling'
      RETURN
      END
      SUBROUTINE MC51ZD(A, LA, IPTA, LREQ, IPT, LSIZ, IRES,
     *                  LENA,NBACTI,LCKS)
C
C
      INTEGER NBUD
      PARAMETER (NBUD=29)
      INTEGER LA, IPTA(NBUD), IRES, NBACTI
      INTEGER LENA,LSIZ,LREQ,IPT
      INTEGER LCKS(20)
      INTEGER ISIZ,IFW,KSIZ,IPTBUD
      LOGICAL IOK
      DOUBLE PRECISION A(LA)
      DOUBLE PRECISION ZERO 
      INTRINSIC DBLE, INT
      PARAMETER (ZERO=0.0D0)
      LCKS(1) = 0
      LSIZ = 0
      LSIZ = LOG(DBLE(LREQ))/LOG(2.0) + 1
      IOK = .FALSE.
      IF (LREQ.LE.LENA) THEN
        IPT = IPTA(NBUD)
        IF (IPT.NE.0) THEN
          IOK  = .TRUE.
          IRES = 1
          IPTA(NBUD) = INT(A(IPT+2)+0.5)
          IF (IPTA(NBUD).NE.0) A(IPTA(NBUD)+1) = 0
        ENDIF
      ENDIF
      IF (IOK) GOTO 400
      DO 300 ISIZ=LSIZ,NBUD-1
        IF (IPTA(ISIZ).NE.0) THEN
         IPT  = IPTA(ISIZ)
         IRES = 2
         IFW  = INT(A(IPT+2)+0.5)
         IPTA(ISIZ) = IFW
         IF (IFW.NE.0) A(IFW+1) = ZERO
         A(IPT+1) = DBLE(-2)
         A(IPT)   = DBLE(LSIZ)
         IF (ISIZ.EQ.LSIZ) GO TO 400
          DO 28 KSIZ = ISIZ-1,LSIZ,-1
            IPTBUD     = IPT + 2**KSIZ
            IPTA(KSIZ) = IPTBUD
            A(IPTBUD)  = DBLE(KSIZ)
            A(IPTBUD+1) = ZERO
            A(IPTBUD+2) = ZERO
 28       CONTINUE
          GOTO 400
        ENDIF
 300  CONTINUE
      IF (NBACTI.EQ.0) THEN
         IRES = -2
      ELSE
         IRES = -1
      ENDIF
 400    CONTINUE
      RETURN
      END
*CCCCCCDATE 8 Oct 1992 COPYRIGHT Rutherford Appleton Laboratory
      SUBROUTINE MC21AD (N,ICN,LICN,IP,LENR,IPERM,NUMNZ,IW)
      INTEGER LICN,N,NUMNZ
      INTEGER ICN(LICN),IP(N),IPERM(N),IW(N,4),LENR(N)
      EXTERNAL MC21BD 
      CALL MC21BD (N,ICN,LICN,IP,LENR,IPERM,NUMNZ,IW(1,1),IW(1,2),
     +            IW(1,3),IW(1,4))
      RETURN
C
      END
      SUBROUTINE MC21BD (N,ICN,LICN,IP,LENR,IPERM,NUMNZ,PR,ARP,CV,OUT)
C
      INTEGER LICN,N,NUMNZ
      INTEGER ARP(N),CV(N),ICN(LICN),IP(N),IPERM(N),LENR(N),OUT(N),PR(N)
      INTEGER I,II,IN1,IN2,IOUTK,J,J1,JORD,K,KK
      DO 10 I = 1,N
        ARP(I) = LENR(I) - 1
        CV(I) = 0
        IPERM(I) = 0
   10 CONTINUE
      NUMNZ = 0
C
C
      DO 100 JORD = 1,N
        J = JORD
        PR(J) = -1
        DO 70 K = 1,JORD
          IN1 = ARP(J)
          IF (IN1.LT.0) GO TO 30
          IN2 = IP(J) + LENR(J) - 1
          IN1 = IN2 - IN1
          DO 20 II = IN1,IN2
            I = ICN(II)
            IF (IPERM(I).EQ.0) GO TO 80
   20     CONTINUE
          ARP(J) = -1
   30     CONTINUE
          OUT(J) = LENR(J) - 1
          DO 60 KK = 1,JORD
            IN1 = OUT(J)
            IF (IN1.LT.0) GO TO 50
            IN2 = IP(J) + LENR(J) - 1
            IN1 = IN2 - IN1
            DO 40 II = IN1,IN2
              I = ICN(II)
              IF (CV(I).EQ.JORD) GO TO 40
              J1 = J
              J = IPERM(I)
              CV(I) = JORD
              PR(J) = J1
              OUT(J1) = IN2 - II - 1
              GO TO 70
C
   40       CONTINUE
C
   50       CONTINUE
            J = PR(J)
            IF (J.EQ.-1) GO TO 100
   60     CONTINUE
C
   70   CONTINUE
C
   80   CONTINUE
        IPERM(I) = J
        ARP(J) = IN2 - II - 1
        NUMNZ = NUMNZ + 1
        DO 90 K = 1,JORD
          J = PR(J)
          IF (J.EQ.-1) GO TO 100
          II = IP(J) + LENR(J) - OUT(J) - 2
          I = ICN(II)
          IPERM(I) = J
   90   CONTINUE
C
  100 CONTINUE
C
      IF (NUMNZ.EQ.N) RETURN
      DO 110 I = 1,N
        ARP(I) = 0
  110 CONTINUE
      K = 0
      DO 130 I = 1,N
        IF (IPERM(I).NE.0) GO TO 120
        K = K + 1
        OUT(K) = I
        GO TO 130
C
  120   CONTINUE
        J = IPERM(I)
        ARP(J) = I
  130 CONTINUE
      K = 0
      DO 140 I = 1,N
        IF (ARP(I).NE.0) GO TO 140
        K = K + 1
        IOUTK = OUT(K)
        IPERM(IOUTK) = I
  140 CONTINUE
      RETURN
C
      END
*CCCCCCDATE 11 March 1993 COPYRIGHT Rutherford Appleton Laboratory
      SUBROUTINE MC29AD (M,N,NE,A,IRN,ICN,R,C,W,LP,IFAIL)
      INTEGER M,N,NE
      DOUBLE PRECISION A(NE)
      INTEGER IRN(NE),ICN(NE)
      DOUBLE PRECISION R(M),C(N),W(M*2+N*3)
      INTEGER LP,IFAIL
      INTRINSIC LOG,ABS,MIN
      INTEGER MAXIT
      PARAMETER (MAXIT=100)
      DOUBLE PRECISION ONE,SMIN,ZERO
      PARAMETER (ONE=1.0D0,SMIN=0.1,ZERO=0.0D0)
      INTEGER I,I1,I2,I3,I4,I5,ITER,J,K
      DOUBLE PRECISION E,E1,EM,Q,Q1,QM,S,S1,SM,U,V
      IFAIL = 0
      IF (M.LT.1 .OR. N.LT.1) THEN
         IFAIL = -1
         GO TO 220
      ELSE IF (NE.LE.0) THEN
         IFAIL = -2
         GO TO 220
      END IF
      I1 = 0
      I2 = M
      I3 = M + N
      I4 = M + N*2
      I5 = M + N*3
      DO 10 I = 1,M
         R(I) = ZERO
         W(I1+I) = ZERO
   10 CONTINUE
      DO 20 J = 1,N
         C(J) = ZERO
         W(I2+J) = ZERO
         W(I3+J) = ZERO
         W(I4+J) = ZERO
   20 CONTINUE
      DO 30 K = 1,NE
         U = ABS(A(K))
         IF (U.EQ.ZERO) GO TO 30
         I = IRN(K)
         J = ICN(K)
         IF (MIN(I,J).LT.1 .OR. I.GT.M .OR. J.GT.N) GO TO 30
         U = LOG(U)
         W(I1+I) = W(I1+I) + ONE
         W(I2+J) = W(I2+J) + ONE
         R(I) = R(I) + U
         W(I3+J) = W(I3+J) + U
   30 CONTINUE
C
      DO 40 I = 1,M
         IF (W(I1+I).EQ.ZERO) W(I1+I) = ONE
         R(I) = R(I)/W(I1+I)
         W(I5+I) = R(I)
   40 CONTINUE
      DO 50 J = 1,N
         IF (W(I2+J).EQ.ZERO) W(I2+J) = ONE
         W(I3+J) = W(I3+J)/W(I2+J)
   50 CONTINUE
      SM = SMIN*NE
      DO 60 K = 1,NE
         IF (A(K).EQ.ZERO) GO TO 60
         I = IRN(K)
         J = ICN(K)
         IF (MIN(I,J).LT.1 .OR. I.GT.M .OR. J.GT.N) GO TO 60
         R(I) = R(I) - W(I3+J)/W(I1+I)
   60 CONTINUE
C
      E = ZERO
      Q = ONE
      S = ZERO
      DO 70 I = 1,M
         S = S + W(I1+I)*R(I)**2
   70 CONTINUE
      IF (S.LE.SM) GO TO 160
      DO 150 ITER = 1,MAXIT
         DO 80 K = 1,NE
            IF (A(K).EQ.ZERO) GO TO 80
            J = ICN(K)
            I = IRN(K)
            IF (MIN(I,J).LT.1 .OR. I.GT.M .OR. J.GT.N) GO TO 80
            C(J) = C(J) + R(I)
   80    CONTINUE
         S1 = S
         S = ZERO
         DO 90 J = 1,N
            V = -C(J)/Q
            C(J) = V/W(I2+J)
            S = S + V*C(J)
   90    CONTINUE
         E1 = E
         E = Q*S/S1
         Q = ONE - E
         IF (S.LE.SM) E = ZERO
         DO 100 I = 1,M
            R(I) = R(I)*E*W(I1+I)
  100    CONTINUE
         IF (S.LE.SM) GO TO 180
         EM = E*E1
         DO 110 K = 1,NE
            IF (A(K).EQ.ZERO) GO TO 110
            I = IRN(K)
            J = ICN(K)
            IF (MIN(I,J).LT.1 .OR. I.GT.M .OR. J.GT.N) GO TO 110
            R(I) = R(I) + C(J)
  110    CONTINUE
         S1 = S
         S = ZERO
         DO 120 I = 1,M
            V = -R(I)/Q
            R(I) = V/W(I1+I)
            S = S + V*R(I)
  120    CONTINUE
         E1 = E
         E = Q*S/S1
         Q1 = Q
         Q = ONE - E
         IF (S.LE.SM) Q = ONE
         QM = Q*Q1
         DO 130 J = 1,N
            W(I4+J) = (EM*W(I4+J)+C(J))/QM
            W(I3+J) = W(I3+J) + W(I4+J)
  130    CONTINUE
         IF (S.LE.SM) GO TO 160
         DO 140 J = 1,N
            C(J) = C(J)*E*W(I2+J)
  140    CONTINUE
  150 CONTINUE
  160 DO 170 I = 1,M
         R(I) = R(I)*W(I1+I)
  170 CONTINUE
C
  180 DO 190 K = 1,NE
         IF (A(K).EQ.ZERO) GO TO 190
         I = IRN(K)
         J = ICN(K)
         IF (MIN(I,J).LT.1 .OR. I.GT.M .OR. J.GT.N) GO TO 190
         R(I) = R(I) + W(I3+J)
  190 CONTINUE
C
      DO 200 I = 1,M
         R(I) = R(I)/W(I1+I) - W(I5+I)
  200 CONTINUE
      DO 210 J = 1,N
         C(J) = -W(I3+J)
  210 CONTINUE
      RETURN
  220 IF (LP.GT.0) WRITE (LP,'(/A/A,I3)')
     +    ' **** Error return from MC29A ****',' IFAIL =',IFAIL
      END
      SUBROUTINE SECDEB(T)
      DOUBLE PRECISION T
      T= 0.0
      RETURN
      END
      SUBROUTINE SECFIN(T)
      DOUBLE PRECISION T
      T= 0.0
      RETURN
      END
*######DATE 4 Oct 1992 COPYRIGHT Rutherford Appleton Laboratory
C       Toolpack tool decs employed.
*######DATE 4 Oct 1992 modified.
C       Calls to FA04A/B -> FA04AD/BD.
C
      SUBROUTINE YM01AD(M,N,NZIN,NZOUT,IBW,ITYPE,NONSIN,IRN,A,JCOLST,IW)
C M IS AN INTEGER VARIABLE THAT MUST BE SET BY THE USER TO
C     THE NUMBER OF ROWS REQUIRED IN THE MATRIX. THIS ARGUMENT IS
C     NOT ALTERED.
C
C N IS AN INTEGER VARIABLE THAT MUST BE SET BY THE USER TO THE
C     NUMBER OF COLUMNS REQUIRED IN THE MATRIX. THIS ARGUMENT IS
C     NOT ALTERED.
C
C NZIN IS AN INTEGER VARIABLE THAT MUST BE SET BY THE USER TO THE
C     TOTAL NUMBER OF ENTRIES REQUIRED IN THE MATRIX. THIS
C     ARGUMENT IS NOT ALTERED.
C
C NZOUT IS AN INTEGER VARIABLE THAT NEED NOT BE SET BY THE USER.
C     IT WILL BE SET BY THE ROUTINE TO THE TOTAL NUMBER OF ENTRIES
C     IN THE MATRIX PRODUCED.  THIS WILL USUALLY HAVE THE SAME
C     VALUE AS NZIN. IT WILL BE DIFFERENT ONLY IF A BAND MATRIX IS
C     REQUESTED WITH LESS ENTRIES THAN NZIN OR IF NZIN IS LESS
C     THAN MIN(M,N) AND STRUCTURAL NONSINGULARITY IS REQUESTED.
C
C IBW IS AN INTEGER VARIABLE THAT MUST BE SET BY THE USER TO
C     INDICATE WHETHER MATRIX ENTRIES SHOULD BE CLUSTERED ROUND
C     THE DIAGONAL. IF IBW IS NEGATIVE, NO CLUSTERING IS PERFORMED.
C     OTHERWISE, ALL ENTRIES A SUB IJ WILL BE SUCH THAT |I-J|
C     .LE. IBW.  IF THE REQUESTED NUMBER OF ENTRIES (NZIN) EXCEEDS
C     THE NUMBER OF ENTRIES IN THE BAND, THEN A FULL BAND MATRIX
C     OF SEMIBANDWIDTH IBW WILL BE PRODUCED.
C
C ITYPE IS AN INTEGER VARIABLE THAT MUST BE SET BY THE USER TO
C     SPECIFY THE SYMMETRY OF THE MATRIX AND WHETHER THE VALUES OF
C     THE ENTRIES ARE WANTED, ACCORDING TO THE FOLLOWING:
C
C    1  FOR AN ASYMMETRIC STRUCTURE, WITH VALUES
C   -1  FOR AN ASYMMETRIC STRUCTURE, WITHOUT VALUES
C    2  FOR SYMMETRIC MATRIX, WITH VALUES
C   -2  FOR A SYMMETRIC MATRIX, WITHOUT VALUES
C
C     VALUES OF 2 AND -2 WILL PRODUCE THE LOWER TRIANGULAR PART
C     ONLY. VALUES GREATER THAN 2 WILL BE TREATED AS +1 AND VALUES
C     0 OR LESS THAN -2 AS -1.  THIS ARGUMENT IS NOT ALTERED.
C
C NONSIN IS A LOGICAL VARIABLE. IF IT IS SET .TRUE., THEN THE
C     MATRIX IS GUARANTEED STRUCTURALLY NONSINGULAR.  IN THE
C     UNSYMMETRIC NON-BAND CASE, THERE WILL BE A SET OF N DISTINCT
C     ENTRIES NO TWO OF WHICH LIE IN THE SAME ROW OR COLUMN. IN
C     THE BAND AND SYMMETRIC CASES, ALL OF THE DIAGONAL WILL
C     CONSIST OF ENTRIES. THIS ARGUMENT IS NOT ALTERED.
C
C IRN IS AN INTEGER ARRAY THAT NEED NOT
C     BE SET BY THE USER. THE FIRST NZOUT ENTRIES WILL BE SET BY
C     THE ROUTINE TO THE ROW INDICES OF THE ENTRIES, ORDERED SO
C     THAT THE ENTRIES OF A SINGLE COLUMN ARE CONTIGUOUS. THE
C     ENTRIES OF COLUMN J PRECEDE THOSE OF COLUMN J+1 (J=1, ...,
C     N-1), AND THERE IS NO WASTED SPACE BETWEEN COLUMNS.
C     ROW INDICES ARE NOT ORDERED WITHIN COLUMNS, EXCEPT THAT IN THE
C     BANDED OR SYMMETRIC STRUCTURALLY NONSINGULAR CASE THE DIAGONAL
C     ENTRY COMES FIRST. FOR STRUCTURALLY NONSINGULAR UNSYMMETRIC
C     NON-BANDED SYSTEMS, STEPS ARE TAKEN TO ENSURE THAT THE SET OF
C     DISTINCT ENTRIES DO NOT LIE IN THE SAME RELATIVE POSITION IN
C     EACH COLUMN.
C
C A IS A REAL (DOUBLE PRECISION IN D VERSION) ARRAY THAT NEED NOT
C     BE SET BY THE USER. IF ITYPE IS POSITIVE, A(K) WILL BE SET
C     BY THE ROUTINE TO THE VALUE OF THE ENTRY IN POSITION K OF
C     IRN, K = 1, ...  NZOUT. IF ITYPE IS NEGATIVE, THE ARRAY IS
C     NOT ACCESSED BY THE SUBROUTINE.
C
C JCOLST IS AN INTEGER ARRAY OF LENGTH N+1 THAT NEED NOT BE SET BY
C     THE USER. IT WILL BE SET BY THE ROUTINE SO THAT JCOLST(J) IS
C     THE POSITION IN ARRAYS IRN AND A OF THE FIRST ENTRY IN
C     COLUMN J (J = 1, ..., N). JCOLST(N+1) WILL HAVE VALUE NZOUT.
C
C IW IS AN INTEGER ARRAY OF LENGTH M+N
C     THAT WILL BE USED AS WORKSPACE.
C
C     .. Scalar Arguments ..
      INTEGER IBW,ITYPE,M,N,NZIN,NZOUT
      LOGICAL NONSIN
C     ..
C     .. Array Arguments ..
      DOUBLE PRECISION A(*)
      INTEGER IRN(*),IW(*),JCOLST(*)
C     ..
C     .. Local Scalars ..
      INTEGER I,II,III,IL,IRECT,ISW,ITYP,IU,J,JB,JBEG,JL,JLEN,JUSED,K,
     +        KOL,L,LENCOL,MAXMN,MINMN,NCOL,NZ,NZERO
      LOGICAL BAND,SYM,UNSYM,YESA
C     ..
C     .. External Functions ..
      DOUBLE PRECISION FA04AD
      EXTERNAL FA04AD
C     ..
C     .. External Subroutines ..
      EXTERNAL FA04BD,YM01BD
C     ..
C     .. Intrinsic Functions ..
      INTRINSIC IABS,MAX0,MIN0
C     ..
C     .. Executable Statements ..
C SET UP VARIOUS LOGICALS TO DEFINE MATRIX TYPE.
C YESA IS TRUE IF REAL VALUES ARE REQUIRED.
C SYM IS TRUE IF ONLY THE TRIANGULAR PART OF SYMMETRIC SYSTEM IS BEING
C     STORED.
C BAND IS TRUE IF ENTRIES ARE TO BE CONFINED WITHIN A BAND.
C UNSYM IS TRUE IF MATRIX IS UNSYMMETRIC.
      YESA = ITYPE .GE. 0
C SET INTERNAL VALUE FOR ITYPE (ITYP).
      ITYP = IABS(ITYPE)
      IF (ITYP.EQ.0 .OR. ITYP.GT.2) ITYP = 1
C IF M NE N TYPE 1 IS ASSUMED.
      IF (M.NE.N) ITYP = 1
      SYM = ITYP .EQ. 2
      UNSYM = ITYP .EQ. 1
      MINMN = MIN0(M,N)
C RETURN IF M OR N IS NOT POSITIVE.
      IF (MINMN.LE.0) GO TO 170
      MAXMN = MAX0(M,N)
      BAND = IBW .LT. MAXMN .AND. IBW .GE. 0
C CALCULATE MAXIMUM NUMBER OF ENTRIES IN GENERATED MATRIX.
      IF (BAND) THEN
        IRECT = MAXMN - MINMN
        IF (IRECT.GT.0) THEN
          IF (IBW.LE.MINMN) NZERO = (IBW+1)* (MINMN-IBW) +
     +                              IBW* (IBW+1)/2
          IF (IBW.GT.MINMN) NZERO = MINMN* (MINMN+1)/2
          IF (IBW.GT.IRECT) NZERO = NZERO + MINMN*IBW +
     +                              (IBW-IRECT)* (IBW-IRECT+1)/2
          IF (IBW.LE.IRECT) NZERO = NZERO + MINMN*IBW

        ELSE
          NZERO = (IBW+1)* (2*MINMN-IBW)/2
          IF (UNSYM) NZERO = NZERO + IBW* (2*MINMN-IBW-1)/2
        END IF

      ELSE
        IF (SYM) NZERO = N* (N+1)/2
        IF (.NOT.SYM) NZERO = M*N
      END IF
C JUMP AND GENERATE FULL OR FULL BAND MATRIX.
      IF (NZIN.GE.NZERO) GO TO 120
C
C GENERATE THE M COLUMNS THAT WILL HAVE ASSIGNMENTS IN THE APPROPRIATE
C     CASES.
      IF (NONSIN .AND. .NOT.BAND .AND. M.LT.N) CALL YM01BD(M,N,JCOLST,
     +    IW)
C INITIALIZE COLUMN LENGTH ARRAY IW.
      DO 10 I = 1,N
        IW(I) = 0
   10 CONTINUE
      IF (NONSIN) THEN
        IF (BAND .OR. M.GE.N) THEN
          DO 20 I = 1,MINMN
            IW(I) = 1
   20     CONTINUE

        ELSE
          DO 30 I = 1,M
            IW(JCOLST(I)) = 1
   30     CONTINUE
        END IF

      END IF
C
C CALCULATE NUMBER OF ENTRIES TO BE GENERATED RANDOMLY.
      NZ = NZIN
      IF (NONSIN) NZ = NZ - MINMN
C GENERATE COLUMN COUNTS.  MAXIMUM NUMBER IN COLUMN GIVEN BY JLEN.
      JLEN = M
      JL = JLEN
C SET JB TO THE MAXIMUM NUMBER OF ENTRIES IN ANY COLUMN OF THE REQUIRED
C     STRUCTURE (EXCLUDING TRANSVERSAL).
      JB = M
      IF (BAND) THEN
        JB = IBW + 1
        IF (.NOT.SYM) JB = 2*IBW + 1
      END IF

      IF (NONSIN) JB = JB - 1
      DO 50 K = 1,NZ
   40   CALL FA04BD(N,J)
        IF (BAND) THEN
C JUMP IF COLUMN SHOULD HAVE NO ENTRIES.
          IF (J.GT.M+IBW) GO TO 40
C CALCULATE COLUMN LENGTH JLEN/JL.
          IF (.NOT.SYM) JLEN = MIN0(J+IBW,M) - MAX0(1,J-IBW) + 1
          IF (SYM) JLEN = MIN0(J+IBW,M) - J + 1
          JL = JLEN
          IF (NONSIN .AND. J.LE.M) JL = JL - 1

        ELSE
          IF (SYM) THEN
            JLEN = M - J + 1
            JL = JLEN
            IF (NONSIN) JL = JL - 1
          END IF

        END IF
C TAKE ACTION FOR STRUCTURES WHERE COLUMNS HAVE DIFFERENT LENGTHS.
        IF (BAND .OR. SYM) THEN
          CALL FA04BD(JB,L)
C WEIGHT WHETHER COLUMN IS CHOSEN ACCORDING TO ITS LENGTH RELATIVE
C     TO THE LONGEST IN THE REQUIRED STRUCTURE.
          IF (L.GT.JL) GO TO 40
          IF (IW(J).EQ.JLEN) GO TO 40
          JUSED = IW(J)
          IF (NONSIN .AND. J.LE.M) JUSED = JUSED - 1
          CALL FA04BD(JL,L)
C ALLOW FOR CLASHES ON DUPLICATES BY WEIGHTING CHOICE ACCORDING TO HOW
C     FULL CURRENT COLUMN IS.
          IF (L.LE.JUSED) GO TO 40
        END IF
C JUMP IF COLUMN FILLED ALREADY.
        IF (IW(J).EQ.JLEN) GO TO 40
        IW(J) = IW(J) + 1
   50 CONTINUE
C FLAG COLUMNS CONTAINING TRANSVERSAL ENTRIES WHEN M LESS THAN N.
      IF (NONSIN .AND. .NOT.BAND .AND. M.LT.N) THEN
        DO 60 K = 1,M
          J = JCOLST(K)
          IW(J) = -IW(J)
   60   CONTINUE
      END IF
C IF NONSIN IS TRUE AND MATRIX IS UNBANDED UNSYMMETRIC GENERATE RANDOM
C     SELECTION OF MINMN DISTINCT INTEGERS FROM RANGE 1 TO M.
C     SELECTION IS HELD IN JCOLST. THIS DEFINES THE ROWS OF THE
C     TRANSVERSAL.
      IF (NONSIN .AND. UNSYM .AND. .NOT.BAND) CALL YM01BD(MINMN,M,
     +    JCOLST,IW(N+1))
C INITIALIZE ARRAY FOR CHECKING WHETHER ROW HAS ALREADY BEEN
C     GENERATED IN COLUMN.
      DO 70 K = 1,M
        IW(N+K) = 0
   70 CONTINUE
C
C GENERATE MATRIX A COLUMN AT A TIME.
C K IS THE TOTAL NUMBER OF ENTRIES GENERATED ALREADY.
      K = 0
C KOL IS THE NUMBER OF TRANSVERSALS ASSIGNED WHEN M LESS THAN N.
      KOL = 0
      DO 100 J = 1,N
C LENCOL IS NUMBER OF ENTRIES IN COLUMN J.
        LENCOL = IABS(IW(J)+0)
C JBEG IS THE POSITION OF THE START OF COLUMN J IN IRN.
        JBEG = K + 1
C ISW IS USED TO FLAG WHETHER PERMUTATION OF POSITION OF TRANSVERSAL
C     ENTRY IS REQUIRED.
        ISW = 0
        IF (NONSIN) THEN
          IF (SYM .OR. BAND) THEN
            IF (J.LE.M) THEN
              K = K + 1
              IRN(K) = J
              IW(N+J) = J
              LENCOL = LENCOL - 1
            END IF

          ELSE
            IF ((M.LT.N.AND.IW(J).LT.0) .OR. M.GE.N) THEN
              ISW = 1
              K = K + 1
              IF (M.LT.N) THEN
                KOL = KOL + 1
                IRN(K) = JCOLST(KOL)

              ELSE
                IRN(K) = JCOLST(J)
              END IF

              IW(N+IRN(K)) = J
              LENCOL = LENCOL - 1
            END IF

          END IF

        END IF
C JUMP IF REMAINDER OF COLUMN IS NULL.
        IF (LENCOL.EQ.0) GO TO 100
C CALCULATE LENGTH OF COLUMN.
        IL = 1
        IF (BAND) IL = MAX0(J-IBW,1)
        IF (SYM) IL = J
        IU = M
        IF (BAND) IU = MIN0(J+IBW,M)
        NCOL = IU - IL + 1
C GENERATE ROW INDICES IN COLUMN.
        DO 90 III = 1,LENCOL
   80     CALL FA04BD(NCOL,II)
          I = IL - 1 + II
          IF (IW(N+I).EQ.J) GO TO 80
          K = K + 1
          IRN(K) = I
          IW(N+I) = J
   90   CONTINUE
C RANDOMLY PERMUTE POSITION OF TRANSVERSAL ENTRY WITHIN COLUMN.
        IF (ISW.EQ.1) THEN
          CALL FA04BD(LENCOL,L)
          ISW = IRN(JBEG)
          IRN(JBEG) = IRN(JBEG+L-1)
          IRN(JBEG+L-1) = ISW
        END IF

  100 CONTINUE
C SET JCOLST.
      JCOLST(1) = 1
      DO 110 J = 1,N
        JCOLST(J+1) = JCOLST(J) + IABS(IW(J)+0)
  110 CONTINUE
      GO TO 150
C GENERATE FULL MATRIX OR FULL BAND MATRIX.
  120 K = 1
      DO 140 J = 1,N
        JCOLST(J) = K
        IL = 1
        IF (BAND) IL = MAX0(1,J-IBW)
        IF (SYM) IL = J
        IU = M
        IF (BAND) IU = MIN0(M,J+IBW)
        DO 130 I = IL,IU
          IRN(K) = I
          K = K + 1
  130   CONTINUE
  140 CONTINUE
      JCOLST(N+1) = K
  150 NZOUT = JCOLST(N+1) - 1
      IF (.NOT.YESA) GO TO 170
C SET VALUES IF REQUIRED.
      DO 160 K = 1,NZOUT
        A(K) = FA04AD(-1)
  160 CONTINUE
  170 RETURN

      END
      SUBROUTINE YM01BD(N,M,PERM,INVPRM)
C THIS SUBROUTINE GENERATES N RANDOM NUMBERS FROM THE RANGE
C      1 TO M IN PERM AND THE INVERSE MAPPING IN INVPRM.
C     .. Scalar Arguments ..
      INTEGER M,N
C     ..
C     .. Array Arguments ..
      INTEGER INVPRM(M),PERM(N)
C     ..
C     .. Local Scalars ..
      INTEGER I,J,NN
C     ..
C     .. External Subroutines ..
      EXTERNAL FA04BD
C     ..
C     .. Executable Statements ..
      DO 10 I = 1,M
        INVPRM(I) = 0
   10 CONTINUE
      NN = N
      IF (M.EQ.N) NN = N - 1
      DO 30 I = 1,NN
   20   CALL FA04BD(M,J)
        IF (INVPRM(J).NE.0) GO TO 20
        INVPRM(J) = I
        PERM(I) = J
   30 CONTINUE
      IF (NN.EQ.N) GO TO 50
      DO 40 I = 1,N
        IF (INVPRM(I).NE.0) GO TO 40
        PERM(N) = I
        INVPRM(I) = N
        GO TO 50

   40 CONTINUE
   50 RETURN

      END

      SUBROUTINE MC36AD(NMAX,NZMAX,TITLE,ELT,NROW,NCOL,
     *                  NNZERO,COLPTR,ROWIND,VALUES,
     *                  MAXRHS,NRHS,NZRHS,RHSPTR,RHSIND,RHSVAL,
     *                  GUESS,SOLN,IW,ICNTL,INFO)

      INTEGER      NMAX,NZMAX,NZRHS
      INTEGER      NROW,NCOL
      CHARACTER    TITLE*80
      LOGICAL      ELT
      INTEGER      COLPTR(NMAX+1),ROWIND (NZMAX),MAXRHS,NRHS
      DOUBLE PRECISION    VALUES(NZMAX),RHSVAL (NMAX*MAXRHS)
      INTEGER      RHSPTR(MAXRHS),RHSIND(NMAX*MAXRHS)
      INTEGER      NNZERO,IW(NMAX),ICNTL(4),INFO(5)
      DOUBLE PRECISION GUESS(*),SOLN(*)
C     ================================================================
C        Code for reading a sparse matrix in Harwell-Boeing format, 
C        possibly with right-hand side vectors, starting vectors, and
C        exact solutions -  matrix can be assembled or unassembled
C     ================================================================

C NMAX is an INTEGER variable which must be set by the user and must
C be greater than the number of rows and the number of columns of the
C matrix to be read. This argument is not altered by the subroutine.
C
C NZMAX is an INTEGER variable which must be set by the user and must
C be greater than the number of entries of the matrix to be read.
C This argument is not altered by the subroutine.
C
C TITLE is a CHARACTER variable of length 80, that will contain the
C title of the matrix and its key.
C
C NROW is an INTEGER variable that will be set by the subroutine to the
C number of rows of the matrix.
C
C NCOL is an INTEGER variable that will be set by the subroutine to the
C number of columns of the matrix. For unassembled element problems it
C will be set to number of elements.
C Restriction :  NCOL .LE. NMAX.
C
C NNZERO is an INTEGER variable that will be set by the subroutine to
C the number of entries of the matrix.
C Restriction :  NNZERO .LE. NZMAX.
C
C COLPTR is an INTEGER array of size MAXN whose first NCOL positions
C will be set to the pointers of the columns starts. COLPTR(NCOL+1)
C is position immediately after end of last column. For unassembled
C element problems it will be set to the pointers of elements starts in 
C the variable indices array.
C
C ROWIND is an INTEGER array of size MAXNZ whose first NNZERO positions
C will be set to the row indices of the entries. For unassembled element
C problems it will be set to the variable indicesof each element.
C
C VALUES is a DOUBLE PRECISION array of size MAXNZ
C whose first NNZERO positions will contain the numerical values of the
C entries. For unassembled element problems it will contain contiguously
C the numerical values of each elements.
C
C MAXRHS is an INTEGER variable which must be set by the user to the
C number of vectors that can eventually be read as right-hand sides 
C and that determine the sizes of the RHS arrays. A zero value
C means that no right-hand sides need to be read.

C NRHS is an INTEGER variable that need not be set by the user. It
C will be set to the number of right-hand sides that have been read.
C
C RHSVAL is a DOUBLE PRECISION array of size 
C INFORHS * NMAX
C that will be set to the right-hand side values.
C
C RHSPTR is an INTEGER array of size INFORHS that will contain the 
C pointers to the different right-hand side(s).
C
C RHSIND is an INTEGER array of size INFORHS*NMAX that will be set
C to hold the indices of the right-hand side(s).
C
C IW is an INTEGER array  of size MAXN that is used as a work array.
C
C
C ICNTL(1) is an INTEGER variable which must be set by the user to the
C unit number from which matrices are read. This argument is not altered
C by the subroutine.
C
C ICNTL(2) is an INTEGER variable which must be set by the user to the
C unit number of the device to which messages are sent. This argument is
C not altered by the subroutine.
C
C ICNTL(3) is used to control whether both triangles of a symmetric
C matrix are stored or not. If the matrix is symmetric, then, 
C if ICNTL(3)=1, just the lower triangular part of the matrix is stored.
C Otherwise, the whole matrix is held. ICNTL(3) is ignored if the matrix
C is unsymmetric.
C
C ICNTL(4) must be set to 1 or 0 if the user wants numerical values.
C
C INFO is an INTEGER array which is set by the subroutine to indicate
C if an error has occured (see @ss3.2). On a successful return, INFO is 
C set to zero.
C  A negative value of INFO is associated with 
C  an error message which will be output on unit ICNTL(2). values are :
C    -1 The matrix has more columns than NMAX.
C    -2 There are no sufficient room, NZMAX needs to be augmented.
C    -3 There are more right-hand sides than MAXRHS.
C    -4 The file is too short, datas are missing at the end.



C  LOCAL VARIABLES
      LOGICAL        YESA
      CHARACTER      MXTYPE*3 , RHSTYP*3,
     1               PTRFMT*16, INDFMT*16, VALFMT*20, RHSFMT*20

      INTEGER        LUNIT, TOTCRD, PTRCRD, INDCRD, VALCRD, RHSCRD,
     1               LPRINT, NELTVL,
     2               NRHSIX, NRHSVL, NUMA, NZ, NCARD, K,
     3               I, I1, I2
C
      DOUBLE PRECISION FA04AD
C
      EXTERNAL FA04AD, MC34AD
      INFO(1)=0
      LUNIT = ICNTL(1)
      LPRINT = ICNTL(2)
C     ------------------------
C     ... READ IN HEADER BLOCK
C     ------------------------
C
      READ ( LUNIT, 1000, END=499 ) TITLE,
     1                     TOTCRD, PTRCRD, INDCRD, VALCRD, RHSCRD,
     2                     MXTYPE, NROW  , NCOL  , NNZERO, NELTVL,
     3                     PTRFMT, INDFMT, VALFMT, RHSFMT
      IF(LPRINT.GT.0) WRITE( LPRINT, '(A,A)' ) TITLE(1:80) 
C
      NRHS = 0
      IF  ( RHSCRD .GT. 0 )
     1    READ ( LUNIT, 1001, END=499 ) RHSTYP, NRHS, NRHSIX
C
C
C     -------------------------
C     ... CHECK TO SEE IF ARRAYS ARE BIG ENOUGH
C     -------------------------
C
      IF (NCOL.GT.NMAX) THEN
        IF(LPRINT.GT.0)WRITE(LPRINT,*)'Too many columns'
        INFO(1) = -1
        DO 10 K = 1,TOTCRD
          READ(LUNIT,1002)
  10    CONTINUE
        GO TO 500
      ENDIF
C
C     -------------------------
C     ... READ MATRIX STRUCTURE
C     -------------------------
C
        CALL MC36BD(NCOL+1,COLPTR,PTRFMT,LUNIT)
C
C CHECK TO SEE IF THERE IS SUFFICIENT ROOM TO READ INDICES
C
      NZ = NNZERO
      NUMA = NZ
      IF (MXTYPE(3:3).NE.'E') THEN
        IF (ICNTL(3).NE.1 .AND. MXTYPE(2:2).EQ.'S') NUMA = 2*NUMA - NCOL
        IF (ICNTL(3).NE.1 .AND. MXTYPE(2:2).EQ.'Z') NUMA = 2*NUMA + NCOL
      ENDIF
      IF (NUMA.GT.NZMAX) THEN
        IF(LPRINT.GT.0)WRITE(LPRINT,*)'NZMAX must be at least',NUMA
        INFO(1) = -2
        NCARD = INDCRD + VALCRD + RHSCRD
        DO 20 K = 1,NCARD
          READ(LUNIT,1002)
   20   CONTINUE
        GO TO 500
      ENDIF
C
      CALL MC36BD(NNZERO, ROWIND, INDFMT, LUNIT)
C
      IF (ICNTL(4).NE.1 .AND. ICNTL(4).NE.0) THEN
        NCARD = VALCRD + RHSCRD
        DO 30 K = 1,NCARD
          READ(LUNIT,1002)
   30   CONTINUE
        GO TO 50
      ENDIF
      IF  ( VALCRD .GT. 0 )  THEN
         IF (MXTYPE(3:3).EQ.'E') NZ = NELTVL
C
C         ----------------------
C         ... READ MATRIX VALUES
C         ----------------------
C
          CALL MC36CD(NZ, VALUES, VALFMT, LUNIT)
C
C         -------------------------
C         ... READ RIGHT-HAND SIDES
C         -------------------------
C
          IF  ( NRHS .GT. 0 )  THEN
            IF (MAXRHS .EQ. 0) THEN
              DO 31,K=1,RHSCRD
                  READ(LUNIT,1002)
   31         CONTINUE
            ELSE
              IF (MAXRHS.LT.NRHS) THEN
                  WRITE(LPRINT,*) ' MAXRHS SHOULD BE AT LEAST ',NRHS
                  INFO(1)=-3
                  GOTO 500
              END IF
C
              IF  ( RHSTYP(1:1) .EQ. 'F' ) THEN
C
C                 -------------------------------
C                 ... READ DENSE RIGHT-HAND SIDES
C                 -------------------------------
C
                  NRHSVL = NROW * NRHS
                  CALL MC36CD(NRHSVL,RHSVAL,RHSFMT,LUNIT)
C
              ELSE
C
C                 ---------------------------------------------
C                 ... READ SPARSE OR ELEMENTAL RIGHT-HAND SIDES
C                 ---------------------------------------------
C
                  IF (MXTYPE(3:3) .EQ. 'A') THEN
C
C                    --------------------------------
C                    ... READ SPARSE RIGHT-HAND SIDES
C                    --------------------------------
C
C                    -------------------------------------------
C                    ... READ POINTER ARRAY FOR RIGHT-HAND SIDES
C                    -------------------------------------------
C
                     CALL MC36BD(NRHS+1,RHSPTR,PTRFMT, LUNIT)
C
C                    ----------------------------------------
C                    ... READ SPARSITY PATTERN FOR RIGHT-HAND
C                        SIDES
C                    ----------------------------------------
C
                     CALL MC36BD(NRHSIX,RHSIND,INDFMT, LUNIT)
C
C                    --------------------------------------
C                    ... READ SPARSE RIGHT-HAND SIDE VALUES
C                    --------------------------------------
C
                     CALL MC36CD(NRHSIX,RHSVAL,RHSFMT,LUNIT)
                  ELSE
C
C                    -----------------------------------
C                    ... READ ELEMENTAL RIGHT-HAND SIDES
C                    -----------------------------------
C
                     NRHSVL = NNZERO * NRHS
                     CALL MC36CD(NRHSVL,RHSVAL,RHSFMT,LUNIT)
                  ENDIF
C

              END IF
            END IF
C End of NRHS GT 0.
          END IF
      ELSE
C VALCRD LE 0
        IF (MXTYPE(3:3).EQ.'E') THEN
          NZ = 0
          DO 33 I = 1,NCOL
            I1 = COLPTR(I)
            I2 = COLPTR(I+1)
            NZ = NZ + ((I2-I1)*(I2-I1+1))/2
   33     CONTINUE
        ENDIF
        DO 40 K = 1,NZ
          VALUES(K) = FA04AD(-1)
   40   CONTINUE
      ENDIF

      IF (MXTYPE(2:2).EQ.'S' .AND. ICNTL(3).NE.1 
     *  .AND. MXTYPE(3:3).NE.'E') THEN
        YESA = (ICNTL(4).EQ.1 .OR. ICNTL(4).EQ.0)
        CALL MC34AD(NCOL,ROWIND,COLPTR,YESA,VALUES,IW)
        NNZERO = COLPTR(NCOL+1)-1
      ENDIF
   50 IF (LPRINT.LE.0) GO TO 500
      IF (NROW.EQ.NCOL) THEN
        WRITE(LPRINT,'(A,I8/A,I8)') 
     *        ' ORDER OF MATRIX IS     ',NCOL,
     *        ' NUMBER OF NON-ZEROS IS ',NNZERO
      ELSE  IF (MXTYPE(3:3) .EQ. 'A') THEN
        WRITE(LPRINT,'(A,I8/A,I8/A,I8)')
     *        ' NUMBER OF EQUATIONS IS ',NROW,
     *        ' NUMBER OF VARIABLES IS ',NCOL,
     *        ' NUMBER OF NON-ZEROS IS ',NNZERO
      ELSE
        WRITE(LPRINT,'(A,I8/A,I8/A,I8/A,I8)')
     *        ' NUMBER OF EQUATIONS IS ',NROW,
     *        ' NUMBER OF ELEMENTS IS  ',NCOL,
     *        ' NUMBER OF INDICES IS   ',NNZERO,
     *        ' NUMBER OF NON-ZEROS IS ',NZ
      ENDIF

      GO TO 500
  499 NCOL = 0
C     READ ERROR
      INFO(1) = -4
  500 RETURN
 1000 FORMAT ( A80 / 5I14 / A3, 11X, 4I14 / 2A16, 2A20 )
 1001 FORMAT ( A3, 11X, 2I14 )
 1002 FORMAT (A80)
      END

      SUBROUTINE MC36BD(N,IND,FMTIND,LUNIT)
      INTEGER N,LUNIT,IND(N)
      CHARACTER*16 FMTIND
      READ(LUNIT,FMTIND) IND
      RETURN
      END

      SUBROUTINE MC36CD(N,A,FMTA,LUNIT)
      INTEGER N,LUNIT
      DOUBLE PRECISION A(N)
      CHARACTER*20 FMTA
      READ(LUNIT,FMTA) A
      END


*######DATE 10 Feb 1993 COPYRIGHT Rutherford Appleton Laboratory
C       Toolpack tool decs employed.
C
      SUBROUTINE MC34AD(N,IRN,JCOLST,YESA,A,IW)
C THIS SUBROUTINE ACCEPTS AS INPUT THE STANDARD DATA STRUCTURE FOR
C     A SYMMETRIC MATRIX STORED AS A LOWER TRIANGLE AND PRODUCES
C     AS OUTPUT THE SYMMETRIC MATRIX HELD IN THE SAME DATA
C     STRUCTURE AS A GENERAL MATRIX.
C N IS AN INTEGER VARIABLE THAT MUST BE SET BY THE USER TO THE
C     ORDER OF THE MATRIX. NOT ALTERED BY THE ROUTINE
C     RESTRICTION (IBM VERSION ONLY): N LE 32767.
C IRN IS AN INTEGER (INTEGER*2 IN IBM VERSION) ARRAY THAT
C     MUST BE SET BY THE USER TO HOLD THE ROW INDICES OF THE LOWER
C     TRIANGULAR PART OF THE SYMMETRIC MATRIX.  THE ENTRIES OF A
C     SINGLE COLUMN ARE CONTIGUOUS. THE ENTRIES OF COLUMN J
C     PRECEDE THOSE OF COLUMN J+1 (J_=_1, ..., N-1), AND THERE IS
C     NO WASTED SPACE BETWEEN COLUMNS. ROW INDICES WITHIN A COLUMN
C     MAY BE IN ANY ORDER.  ON EXIT IT WILL HAVE THE SAME MEANING
C     BUT WILL BE CHANGED TO HOLD THE ROW INDICES OF ENTRIES IN
C     THE EXPANDED STRUCTURE.  DIAGONAL ENTRIES NEED NOT BE
C     PRESENT. THE NEW ROW INDICES ADDED IN THE UPPER TRIANGULAR
C     PART WILL BE IN ORDER FOR EACH COLUMN AND WILL PRECEDE THE
C     ROW INDICES FOR THE LOWER TRIANGULAR PART WHICH WILL REMAIN
C     IN THE INPUT ORDER.
C JCOLST IS AN INTEGER ARRAY OF LENGTH N+1 THAT MUST BE SET BY
C     THE USER SO THAT JCOLST(J) IS THE POSITION IN ARRAYS IRN AND
C     A OF THE FIRST ENTRY IN COLUMN J (J_=_1, ..., N).
C     JCOLST(N+1) MUST BE SET TO ONE MORE THAN THE TOTAL NUMBER OF
C     ENTRIES.  ON EXIT, JCOLST(J) WILL HAVE THE SAME MEANING BUT
C     WILL BE CHANGED TO POINT TO THE POSITION OF THE FIRST ENTRY
C     OF COLUMN J IN THE EXPANDED STRUCTURE. THE NEW VALUE OF
C     JCOLST(N+1) WILL BE ONE GREATER THAN THE NUMBER OF ENTRIES
C     IN THE EXPANDED STRUCTURE.
C YESA IS A LOGICAL VARIABLE THAT MUST BE SET TO .TRUE. IF THE
C     USER DESIRES TO GENERATE THE EXPANDED FORM FOR THE VALUES ALSO.
C     IF YESA IS .FALSE., THE ARRAY A WILL NOT BE REFERENCED.  IT IS
C     NOT ALTERED BY THE ROUTINE.
C A IS A REAL (DOUBLE PRECISION IN THE D VERSION) ARRAY THAT
C     CAN BE SET BY THE USER SO THAT A(K) HOLDS THE VALUE OF THE
C     ENTRY IN POSITION K OF IRN, {K = 1, _..._ JCOLST(N+1)-1}.
C     ON EXIT, IF YESA IS .TRUE., THE ARRAY WILL HOLD THE VALUES
C     OF THE ENTRIES IN THE EXPANDED STRUCTURE CORRESPONDING TO
C     THE OUTPUT VALUES OF IRN.   IF YESA IS .FALSE., THE ARRAY IS
C     NOT ACCESSED BY THE SUBROUTINE.
C IW IS AN INTEGER (INTEGER*2 IN IBM VERSION) ARRAY OF LENGTH
C     N THAT WILL BE USED AS WORKSPACE.
C
C CKP1 IS A LOCAL VARIABLE USED AS A RUNNING POINTER.
C OLDTAU IS NUMBER OF ENTRIES IN SYMMETRIC STORAGE.
C     .. Scalar Arguments ..
      INTEGER N
      LOGICAL YESA
C     ..
C     .. Array Arguments ..
      DOUBLE PRECISION A(*)
      INTEGER IRN(*),IW(*),JCOLST(*)
C     ..
C     .. Local Scalars ..
      INTEGER CKP1,I,I1,I2,II,IPKP1,IPOS,J,JSTART,LENK,NDIAG,NEWTAU,
     +        OLDTAU
C     ..
C     .. Executable Statements ..
C
      OLDTAU = JCOLST(N+1) - 1
C INITIALIZE WORK ARRAY
      DO 5 I = 1,N
        IW(I) = 0
    5 CONTINUE
C
C IW(J) IS SET EQUAL TO THE TOTAL NUMBER OF ENTRIES IN COLUMN J
C     OF THE EXPANDED SYMMETRIC MATRIX.
C NDIAG COUNTS NUMBER OF DIAGONAL ENTRIES PRESENT
      NDIAG = 0
      DO 20 J = 1,N
        I1 = JCOLST(J)
        I2 = JCOLST(J+1) - 1
        IW(J) = IW(J) + I2 - I1 + 1
        DO 10 II = I1,I2
          I = IRN(II)
          IF (I.NE.J) THEN
            IW(I) = IW(I) + 1

          ELSE
            NDIAG = NDIAG + 1
          END IF

   10   CONTINUE
   20 CONTINUE
C
C NEWTAU IS NUMBER OF ENTRIES IN EXPANDED STORAGE.
      NEWTAU = 2*OLDTAU - NDIAG
C IPKP1 POINTS TO POSITION AFTER END OF COLUMN BEING CURRENTLY
C     PROCESSED
      IPKP1 = OLDTAU + 1
C CKP1 POINTS TO POSITION AFTER END OF SAME COLUMN IN EXPANDED
C     STRUCTURE
      CKP1 = NEWTAU + 1
C GO THROUGH THE ARRAY IN THE REVERSE ORDER PLACING LOWER TRIANGULAR
C     ELEMENTS IN THE APPROPRIATE SLOTS.
      DO 40 J = N,1,-1
        I1 = JCOLST(J)
        I2 = IPKP1
C LENK IS NUMBER OF ENTRIES IN COLUMN J OF ORIGINAL STRUCTURE
        LENK = I2 - I1
C JSTART IS RUNNING POINTER TO POSITION IN NEW STRUCTURE
        JSTART = CKP1
C SET IKP1 FOR NEXT COLUMN
        IPKP1 = I1
        I2 = I2 - 1
C RUN THROUGH COLUMNS IN REVERSE ORDER
C LOWER TRIANGULAR PART OF COLUMN MOVED TO END OF SAME COLUMN IN
C     EXPANDED FORM
        DO 30 II = I2,I1,-1
          JSTART = JSTART - 1
          IF (YESA) A(JSTART) = A(II)
          IRN(JSTART) = IRN(II)
   30   CONTINUE
C JCOLST IS SET TO POSITION OF FIRST ENTRY IN LOWER TRIANGULAR PART OF
C     COLUMN J IN EXPANDED FORM
        JCOLST(J) = JSTART
C SET CKP1 FOR NEXT COLUMN
        CKP1 = CKP1 - IW(J)
C RESET IW(J) TO NUMBER OF ENTRIES IN LOWER TRIANGLE OF COLUMN.
        IW(J) = LENK
   40 CONTINUE
C
C AGAIN SWEEP THROUGH THE COLUMNS IN THE REVERSE ORDER, THIS
C     TIME WHEN ONE IS HANDLING COLUMN J THE UPPER TRIANGULAR
C     ELEMENTS A(J,I) ARE PUT IN POSITION.
      DO 80 J = N,1,-1
        I1 = JCOLST(J)
        I2 = JCOLST(J) + IW(J) - 1
C RUN DOWN COLUMN IN ORDER
C NOTE THAT I IS ALWAYS GREATER THAN OR EQUAL TO J
        DO 60 II = I1,I2
          I = IRN(II)
          IF (I.EQ.J) GO TO 60
          JCOLST(I) = JCOLST(I) - 1
          IPOS = JCOLST(I)
          IF (YESA) A(IPOS) = A(II)
          IRN(IPOS) = J
   60   CONTINUE
   80 CONTINUE
      JCOLST(N+1) = NEWTAU + 1
      RETURN

      END

C Subject: Random number generator
*######DATE 25 Jan 1993 COPYRIGHT Rutherford Appleton Laboratory
C       Toolpack tool decs employed.
C       SAVE statements added.
C       Reference to FA04FD removed.
C       DATA statements changed to PARAMETER.
C  EAT 21/6/93 EXTERNAL statement put in for block data so will work on VAXs.
C
C
      DOUBLE PRECISION FUNCTION FA04AD(I)
C         NEARLY PORTABLE RANDOM NUMBER GENERATOR USING THE RECURSION
C                       IX=IX*A MOD P
C
C    WHERE A=7**5
C    AND P=2**31-1.
C
C         THIS FUNCTION DOES NOT ADHERE TO THE ANSI STANDARD 1966 IN
C    TWO RESPECTS:
C      1) IT ASSUMES AN INTEGER WORD LENGTH OF AT LEAST 32 BITS (I.E.
C    INTEGERS WHICH LIE IN THE RANGE 1-2**31 TO 2**31-1 INCLUSIVE MUST
C    BE REPRESENTABLE);
C      2) IT ASSUMES THAT A POSITIVE INTEGER LESS THAN 2**16 MAY BE
C    FLOATED WITHOUT LOSS OF DIGITS.
C
C         THIS CODE IS BASED ON CODE PUBLISHED BY LINUS SCHRAGE IN
C    T.O.M.S. VOL.5 NO.2 JUNE 1979 (PP 132-138)
C
C
C
C       THE FUNCTION IS USED AS FOLLOWS:
C
C                      R=FA04AD(I)
C
C       WHERE I IS AN INTEGER SET BY THE USER.
C
C
C       THE VALUE RETURNED BY FA04AD WILL LIE IN THE RANGE
C                (0.,1.)  IF I IS NON-NEGATIVE
C                (-1.,1.) IF I IS NEGATIVE.
C
C       THE METHOD EMPLOYED IS A MULTIPLICATIVE CONGRUENTIAL
C   ONE USING A MULTIPLIER OF 7**5 AND TAKING THE MODULO TO
C   2**31-1, I.E. THE GENERATOR NUMBER , G, IS UPDATED ON
C   EACH CALL TO THE VALUE
C
C                  5          31
C               G*7  MODULO (2  -1)
C
C       THE RESULT RETURNED IS CALCULATED AS A DOUBLE
C  PRECISION NUMBER HAVING THE VALUE
C
C                      31
C                  G/(2   -1)    IF THE ARGUMENT IS
C                                NON-NEGATIVE
C           OR
C                      31
C                2*G/(2   -1)-1  IF THE ARGUMENT IS NEGATIVE
C
C
C 7**5, 2**15, 2**16, 2**31-1
C     .. Parameters ..
      INTEGER A,B15,B16,P
      PARAMETER (A=16807,B15=32768,B16=65536,P=2147483647)
C     ..
C     .. Scalar Arguments ..
      INTEGER I
C     ..
C     .. Local Scalars ..
      DOUBLE PRECISION X
      INTEGER FHI,K,LEFTLO,XALO,XHI
C     ..
C     .. Intrinsic Functions ..
      INTRINSIC FLOAT
C     ..
C     .. Common blocks ..
      COMMON /FA04ED/IX
      INTEGER IX
C     ..
C     .. Data block external statement
      EXTERNAL FA04FD
C     ..
C     .. Save statement ..
      SAVE /FA04ED/
C     ..
C     .. Executable Statements ..
C
C GET 15 HI ORDER BITS OF IX
      XHI = IX/B16
C GET 16 LO BITS OF IX AND FORM LO PRODUCT
      XALO = (IX-XHI*B16)*A
C GET 15 HI ORDER BITS OF LO PRODUCT
      LEFTLO = XALO/B16
C     FORM THE 31 HIGHEST BITS OF FULL PRODUCT
      FHI = XHI*A + LEFTLO
C GET OVERFLOPAST 31ST BIT OF FULL PRODUCT
      K = FHI/B15
C ASSEMBLE ALL THE PARTS AND PRESUBTRACT P
C THE PARENTHESES ARE ESSENTIAL
      IX = (((XALO-LEFTLO*B16)-P)+ (FHI-K*B15)*B16) + K
C ADD P BACK IN IF NECCESSARY
      IF (IX.LT.0) IX = IX + P
C MULTIPLY BY 1/(2**31-1)
      XHI = IX/B16
      X = (FLOAT(XHI)*65536.0D0) + FLOAT(IX-XHI*B16)
      IF (I.GE.0) FA04AD = X*4.6566128752457969241D-10
      IF (I.LT.0) FA04AD = X*9.3132257504915938482D-10 - 1.0D0
      RETURN

      END
      SUBROUTINE FA04BD(MAX,NRAND)
C         NEARLY PORTABLE RANDOM NUMBER GENERATOR USING THE RECURSION
C                       IX=IX*A MOD P
C
C    WHERE A=7**5
C    AND P=2**31-1.
C
C         THIS SUBROUTINE DOES NOT ADHERE TO THE ANSI STANDARD 1966
C    IN ONE RESPECT:
C         IT ASSUMES AN INTEGER WORD LENGTH OF AT LEAST 32 BITS (I.E.
C    INTEGERS WHICH LIE IN THE RANGE 1-2**31 TO 2**31-1 INCLUSIVE MUST
C    BE REPRESENTABLE).
C
C         THIS CODE IS BASED ON CODE PUBLISHED BY LINUS SCHRAGE IN
C    T.O.M.S. VOL.5 NO.2 JUNE 1979 (PP 132-138)
C
C
C       THE FUNCTION IS USED AS FOLLOWS:
C
C                  CALL FA04BD(MAX,NRAND)
C
C       WHERE MAX   IS AN INTEGER SET BY THE USER AND
C             NRAND IS AN INTEGER SET BY FA04BD.
C
C
C       THE VALUE OF NRAND RETURNED BY FA04BD WILL LIE IN THE
C   RANGE
C                        (1,MAX)
C
C       THE METHOD EMPLOYED IS A MULTIPLICATIVE CONGRUENTIAL
C   ONE USING A MULTIPLIER OF 7**5 AND TAKING THE MODULO TO
C   2**31-1, I.E. THE GENERATOR NUMBER , G, IS UPDATED ON
C   EACH CALL TO THE VALUE
C
C                  5          31
C               G*7  MODULO (2  -1)
C
C       THE RESULT RETURNED IS AN INTEGER NUMBER
C   HAVING THE VALUE
C
C                        31
C   INT. PART( (MAX*G)/(2   -1) ) + 1
C
C
C 7**5, 2**15, 2**16, 2**31-1
C 2**30,  2**30-1
C     .. Parameters ..
      INTEGER A,B15,B16,P
      PARAMETER (A=16807,B15=32768,B16=65536,P=2147483647)
      INTEGER B30,Q
      PARAMETER (B30=1073741824,Q=1073741823)
C     ..
C     .. Scalar Arguments ..
      INTEGER MAX,NRAND
C     ..
C     .. Local Scalars ..
      INTEGER BE1,BE2,C,D,F,FHI,G,K,LEFTLO,MHI,MLO,MU,NU,XALO,XHI,XLO
C     ..
C     .. Common blocks ..
      COMMON /FA04ED/IX
      INTEGER IX
C     ..
C     .. Save statement ..
      SAVE /FA04ED/
C     ..
C     .. Executable Statements ..
C
C GET 15 HI ORDER BITS OF IX
      XHI = IX/B16
C GET 16 LO BITS OF IX AND FORM LO PRODUCT
      XALO = (IX-XHI*B16)*A
C GET 15 HI ORDER BITS OF LO PRODUCT
      LEFTLO = XALO/B16
C     FORM THE 31 HIGHEST BITS OF FULL PRODUCT
      FHI = XHI*A + LEFTLO
C GET OVERFLOPAST 31ST BIT OF FULL PRODUCT
      K = FHI/B15
C ASSEMBLE ALL THE PARTS AND PRESUBTRACT P
C THE PARENTHESES ARE ESSENTIAL
      IX = (((XALO-LEFTLO*B16)-P)+ (FHI-K*B15)*B16) + K
C ADD P BACK IN IF NECCESSARY
      IF (IX.LT.0) IX = IX + P
C MULTIPLY BY MAX AND DIVIDE BY 2**31-1 IN INTEGER ARITHMETIC
C SPLIT IX AND MAX INTO HI AND LO PARTS
      XHI = IX/B15
      XLO = IX - B15*XHI
      MHI = MAX/B15
      MLO = MAX - B15*MHI
C CALCULATE INTERMEDIATE PRODUCT AND SPLIT INTO HI AND LO PARTS
C PRESUBTRACT P
      F = (XHI*MLO-P) + XLO*MHI
C F IS > 0 IF INTERMEDIATE PRODUCT WOULD HAVE OVERFLOWED
      IF (F.GT.0) GO TO 1
      F = F + P
      BE1 = F/B15
      BE2 = F - BE1*B15
      GO TO 2

    1 F = F - 1
      BE1 = F/B15
      BE2 = F - BE1*B15
      BE1 = BE1 + B16
C FORM PRODUCT OF LO PARTS AND ADD IN LO PART OF INTERMEDIATE PRODUCT
C TO GET LO PART OF COMPLETE PRODUCT
    2 G = B15*BE2 + XLO*MLO
C REPRESENT LO PART OF FULL PRODUCT IN BASE 2**30
      D = G/B30
      C = XHI/2
C CALCULATE FULL PRODUCT DIVIDED BY 2**30
      F = ((2* (C*MHI-Q)-1)+MHI* (XHI-2*C)) + D + BE1
C GET FULL PRODUCT DIVIDED IN BASE 2**31
      IF (F.GT.0) GO TO 3
      F = F + P
      NU = F/2
      MU = F - NU*2
      GO TO 4

    3 F = F - 1
      NU = F/2
      MU = F - 2*NU
      NU = NU + B30
C CALCULATE REMAINDER OF PRODUCT DIVIDED BY 2**31
    4 F = (B30*MU-P) + NU + (G-B30*D)
      NRAND = NU + 1
C  ADD ONE IF REMAINDER IS NOT < 2**31-1
      IF (F.GE.0) NRAND = NRAND + 1
      RETURN

      END
      SUBROUTINE FA04CD(IGEN)
C        FA04CD IS A SUBROUTINE USED IN CONJUNCTION WITH FA04AD OR
C   FA04BD. IT PROVIDES THE USER WITH THE FACILITY OF SAVING THE
C   CURRENT VALUE OF THE GENERATOR NUMBER USED BY FA04AD AND FA04BD.
C
C        USE OF THE ROUTINE IS AS FOLLOWS:
C
C                       CALL FA04CD(IGEN)
C
C            WHERE IGEN IS AN INTEGER WHICH IS SET BY FA04CD TO THE
C   CURRENT VALUE OF THE GENERATOR.
C
C
C     .. Scalar Arguments ..
      INTEGER IGEN
C     ..
C     .. Common blocks ..
      COMMON /FA04ED/IX
      INTEGER IX
C     ..
C     .. Save statement ..
      SAVE /FA04ED/
C     ..
C     .. Executable Statements ..
      IGEN = IX
      RETURN

      END
      SUBROUTINE FA04DD(IGEN)
C        FA04DD IS A SUBROUTINE USED IN CONJUNCTION WITH FA04AD OR
C   FA04BD. IT PROVIDES THE USER WITH THE FACILITY OF SETTING THE
C   CURRENT VALUE OF THE GENERATOR NUMBER USED BY FA04AD AND FA04BD.
C
C        USE OF THE ROUTINE IS AS FOLLOWS:
C
C                       CALL FA04DD(IGEN)
C
C            WHERE IGEN IS AN INTEGER WHICH IS SET BY THE USER TO
C   THE VALUE TO WHICH THE GENERATOR IS TO BE SET. IT IS RECOMMENDED
C   THAT THIS VALUE BE OBTAINED BY A PREVIOUS CALL TO FA04CD.
C
C     .. Scalar Arguments ..
      INTEGER IGEN
C     ..
C     .. Common blocks ..
      COMMON /FA04ED/IX
      INTEGER IX
C     ..
C     .. Save statement ..
      SAVE /FA04ED/
C     ..
C     .. Executable Statements ..
      IX = IGEN
      RETURN

      END
      BLOCK DATA FA04FD
C     .. Common blocks ..
      COMMON /FA04ED/IX
      INTEGER IX
C     ..
C     .. Save statement ..
      SAVE /FA04ED/
C     ..
C     .. Data statements ..
      DATA IX/1/
C     ..
C     .. Executable Statements ..
      END

      SUBROUTINE MC47BD  (N, IWLEN, PE, PFREE, LEN, IW, NV, ELEN,
     $                   LAST, NCMPA, DEGREE, HEAD, NEXT, W)
      INTEGER N, IWLEN, PE(N), PFREE, LEN(N), IW(IWLEN), NV(N), 
     $        ELEN(N), LAST(N), NCMPA, DEGREE(N), HEAD(N), NEXT(N), 
     $        W(N)
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
C
      INTEGER DEG, DEGME, DEXT, DMAX, E, ELENME, ELN, HASH, HMOD, I,
     $        ILAST, INEXT, J, JLAST, JNEXT, K, KNT1, KNT2, KNT3,
     $        LENJ, LN, MAXMEM, ME, MEM, MINDEG, NEL, NEWMEM,
     $        NLEFT, NVI, NVJ, NVPIV, SLENME, WE, WFLG, WNVI, X
      INTEGER P, P1, P2, P3, PDST, PEND, PJ, PME, PME1, PME2, PN, PSRC
      INTRINSIC MAX, MIN, MOD
      WFLG = 2
      MINDEG = 1
      NCMPA = 0
      NEL = 0
      HMOD = MAX (1, N-1)
      DMAX = 0
      MEM = PFREE - 1
      MAXMEM = MEM
      DO 10 I = 1, N
        LAST (I) = 0
        HEAD (I) = 0
        NV (I) = 1
        W (I) = 1
        ELEN (I) = 0
        DEGREE (I) = LEN (I)
   10 CONTINUE
      DO 20 I = 1, N
        DEG = DEGREE (I)
        IF (DEG .GT. 0) THEN
          INEXT = HEAD (DEG)
          IF (INEXT .NE. 0) LAST (INEXT) = I
          NEXT (I) = INEXT
          HEAD (DEG) = I
        ELSE
          NEL = NEL + 1
          ELEN (I) = -NEL
          PE (I) = 0
          W (I) = 0
        ENDIF
   20 CONTINUE
   30 IF (NEL .LT. N) THEN
        DO 40 DEG = MINDEG, N
          ME = HEAD (DEG)
          IF (ME .GT. 0) GO TO 50
   40   CONTINUE
   50   MINDEG = DEG
        INEXT = NEXT (ME)
        IF (INEXT .NE. 0) LAST (INEXT) = 0
        HEAD (DEG) = INEXT
        ELENME = ELEN (ME)
        ELEN (ME) = - (NEL + 1)
        NVPIV = NV (ME)
        NEL = NEL + NVPIV
        NV (ME) = -NVPIV
        DEGME = 0
        IF (ELENME .EQ. 0) THEN
          PME1 = PE (ME)
          PME2 = PME1 - 1
          DO 60 P = PME1, PME1 + LEN (ME) - 1
            I = IW (P)
            NVI = NV (I)
            IF (NVI .GT. 0) THEN
              DEGME = DEGME + NVI
              NV (I) = -NVI
              PME2 = PME2 + 1
              IW (PME2) = I
              ILAST = LAST (I)
              INEXT = NEXT (I)
              IF (INEXT .NE. 0) LAST (INEXT) = ILAST
              IF (ILAST .NE. 0) THEN
                NEXT (ILAST) = INEXT
              ELSE
                HEAD (DEGREE (I)) = INEXT
              ENDIF
            ENDIF
   60     CONTINUE
          NEWMEM = 0
        ELSE
          P = PE (ME)
          PME1 = PFREE
          SLENME = LEN (ME) - ELENME
          DO 120 KNT1 = 1, ELENME + 1
            IF (KNT1 .GT. ELENME) THEN
              E = ME
              PJ = P
              LN = SLENME
            ELSE
              E = IW (P)
              P = P + 1
              PJ = PE (E)
              LN = LEN (E)
            ENDIF
            DO 110 KNT2 = 1, LN
              I = IW (PJ)
              PJ = PJ + 1
              NVI = NV (I)
              IF (NVI .GT. 0) THEN
                IF (PFREE .GT. IWLEN) THEN
                  PE (ME) = P
                  LEN (ME) = LEN (ME) - KNT1
                  IF (LEN (ME) .EQ. 0) PE (ME) = 0
                  PE (E) = PJ
                  LEN (E) = LN - KNT2
                  IF (LEN (E) .EQ. 0) PE (E) = 0
                  NCMPA = NCMPA + 1
                  DO 70 J = 1, N
                    PN = PE (J)
                    IF (PN .GT. 0) THEN
                      PE (J) = IW (PN)
                      IW (PN) = -J
                    ENDIF
   70             CONTINUE
                  PDST = 1
                  PSRC = 1
                  PEND = PME1 - 1
   80             CONTINUE
                  IF (PSRC .LE. PEND) THEN
                    J = -IW (PSRC)
                    PSRC = PSRC + 1
                    IF (J .GT. 0) THEN
                      IW (PDST) = PE (J)
                      PE (J) = PDST
                      PDST = PDST + 1
                      LENJ = LEN (J)
                      DO 90 KNT3 = 0, LENJ - 2
                        IW (PDST + KNT3) = IW (PSRC + KNT3)
   90                 CONTINUE
                      PDST = PDST + LENJ - 1
                      PSRC = PSRC + LENJ - 1
                    ENDIF
                    GO TO 80
                  ENDIF
                  P1 = PDST
                  DO 100 PSRC = PME1, PFREE - 1
                    IW (PDST) = IW (PSRC)
                    PDST = PDST + 1
  100             CONTINUE
                  PME1 = P1
                  PFREE = PDST
                  PJ = PE (E)
                  P = PE (ME)
                ENDIF
                DEGME = DEGME + NVI
                NV (I) = -NVI
                IW (PFREE) = I
                PFREE = PFREE + 1
                ILAST = LAST (I)
                INEXT = NEXT (I)
                IF (INEXT .NE. 0) LAST (INEXT) = ILAST
                IF (ILAST .NE. 0) THEN
                  NEXT (ILAST) = INEXT
                ELSE
                  HEAD (DEGREE (I)) = INEXT
                ENDIF
              ENDIF
  110       CONTINUE
            IF (E .NE. ME) THEN
              PE (E) = -ME
              W (E) = 0
            ENDIF
  120     CONTINUE
          PME2 = PFREE - 1
          NEWMEM = PFREE - PME1
          MEM = MEM + NEWMEM
          MAXMEM = MAX (MAXMEM, MEM)
        ENDIF
        DEGREE (ME) = DEGME
        PE (ME) = PME1
        LEN (ME) = PME2 - PME1 + 1
        IF (WFLG+N .LE. WFLG) THEN
          DO 130 X = 1, N
            IF (W (X) .NE. 0) W (X) = 1
  130     CONTINUE
          WFLG = 2
        ENDIF
        DO 150 PME = PME1, PME2
          I = IW (PME)
          ELN = ELEN (I)
          IF (ELN .GT. 0) THEN
            NVI = -NV (I)
            WNVI = WFLG - NVI
            DO 140 P = PE (I), PE (I) + ELN - 1
              E = IW (P)
              WE = W (E)
              IF (WE .GE. WFLG) THEN
                WE = WE - NVI
              ELSE IF (WE .NE. 0) THEN
                WE = DEGREE (E) + WNVI
              ENDIF
              W (E) = WE
  140       CONTINUE
          ENDIF
  150   CONTINUE
        DO 180 PME = PME1, PME2
          I = IW (PME)
          P1 = PE (I)
          P2 = P1 + ELEN (I) - 1
          PN = P1
          HASH = 0
          DEG = 0
          DO 160 P = P1, P2
            E = IW (P)
            DEXT = W (E) - WFLG
            IF (DEXT .GT. 0) THEN
              DEG = DEG + DEXT
              IW (PN) = E
              PN = PN + 1
              HASH = HASH + E
            ELSE IF (DEXT .EQ. 0) THEN
              PE (E) = -ME
              W (E) = 0
            ENDIF
  160     CONTINUE
          ELEN (I) = PN - P1 + 1
          P3 = PN
          DO 170 P = P2 + 1, P1 + LEN (I) - 1
            J = IW (P)
            NVJ = NV (J)
            IF (NVJ .GT. 0) THEN
              DEG = DEG + NVJ
              IW (PN) = J
              PN = PN + 1
              HASH = HASH + J
            ENDIF
  170     CONTINUE
          IF (DEG .EQ. 0) THEN
            PE (I) = -ME
            NVI = -NV (I)
            DEGME = DEGME - NVI
            NVPIV = NVPIV + NVI
            NEL = NEL + NVI
            NV (I) = 0
            ELEN (I) = 0
          ELSE
            DEGREE (I) = MIN (DEGREE (I), DEG)
            IW (PN) = IW (P3)
            IW (P3) = IW (P1)
            IW (P1) = ME
            LEN (I) = PN - P1 + 1
            HASH = MOD (HASH, HMOD) + 1
            J = HEAD (HASH)
            IF (J .LE. 0) THEN
              NEXT (I) = -J
              HEAD (HASH) = -I
            ELSE
              NEXT (I) = LAST (J)
              LAST (J) = I
            ENDIF
            LAST (I) = HASH
          ENDIF
  180   CONTINUE
        DEGREE (ME) = DEGME
        DMAX = MAX (DMAX, DEGME)
        WFLG = WFLG + DMAX
        IF (WFLG+N .LE. WFLG) THEN
          DO 190 X = 1, N
            IF (W (X) .NE. 0) W (X) = 1
  190     CONTINUE
          WFLG = 2
        ENDIF
        DO 250 PME = PME1, PME2
          I = IW (PME)
          IF (NV (I) .LT. 0) THEN
            HASH = LAST (I)
            J = HEAD (HASH)
            IF (J .EQ. 0) GO TO 250
            IF (J .LT. 0) THEN
              I = -J
              HEAD (HASH) = 0
            ELSE
              I = LAST (J)
              LAST (J) = 0
            ENDIF
            IF (I .EQ. 0) GO TO 250
  200       CONTINUE
            IF (NEXT (I) .NE. 0) THEN
              LN = LEN (I)
              ELN = ELEN (I)
              DO 210 P = PE (I) + 1, PE (I) + LN - 1
                W (IW (P)) = WFLG
  210         CONTINUE
              JLAST = I
              J = NEXT (I)
  220         CONTINUE
              IF (J .NE. 0) THEN
                IF (LEN (J) .NE. LN) GO TO 240
                IF (ELEN (J) .NE. ELN) GO TO 240
                DO 230 P = PE (J) + 1, PE (J) + LN - 1
                  IF (W (IW (P)) .NE. WFLG) GO TO 240
  230           CONTINUE
                PE (J) = -I
                NV (I) = NV (I) + NV (J)
                NV (J) = 0
                ELEN (J) = 0
                J = NEXT (J)
                NEXT (JLAST) = J
                GO TO 220
  240           CONTINUE
                JLAST = J
                J = NEXT (J)
              GO TO 220
              ENDIF
              WFLG = WFLG + 1
              I = NEXT (I)
              IF (I .NE. 0) GO TO 200
            ENDIF
          ENDIF
  250   CONTINUE
        P = PME1
        NLEFT = N - NEL
        DO 260 PME = PME1, PME2
          I = IW (PME)
          NVI = -NV (I)
          IF (NVI .GT. 0) THEN
            NV (I) = NVI
            DEG = MIN (DEGREE (I) + DEGME - NVI, NLEFT - NVI)
            INEXT = HEAD (DEG)
            IF (INEXT .NE. 0) LAST (INEXT) = I
            NEXT (I) = INEXT
            LAST (I) = 0
            HEAD (DEG) = I
            MINDEG = MIN (MINDEG, DEG)
            DEGREE (I) = DEG
            IW (P) = I
            P = P + 1
          ENDIF
  260   CONTINUE
        NV (ME) = NVPIV + DEGME
        LEN (ME) = P - PME1
        IF (LEN (ME) .EQ. 0) THEN
          PE (ME) = 0
          W (ME) = 0
        ENDIF
        IF (NEWMEM .NE. 0) THEN
          PFREE = P
          MEM = MEM - NEWMEM + LEN (ME)
        ENDIF
      GO TO 30
      ENDIF
      DO 290 I = 1, N
        IF (ELEN (I) .EQ. 0) THEN
          J = -PE (I)
  270     CONTINUE
            IF (ELEN (J) .GE. 0) THEN
              J = -PE (J)
              GO TO 270
            ENDIF
            E = J
            K = -ELEN (E)
            J = I
  280       CONTINUE
            IF (ELEN (J) .GE. 0) THEN
              JNEXT = -PE (J)
              PE (J) = -E
              IF (ELEN (J) .EQ. 0) THEN
                ELEN (J) = K
                K = K + 1
              ENDIF
              J = JNEXT
            GO TO 280
            ENDIF
          ELEN (E) = -K
        ENDIF
  290 CONTINUE
      DO 300 I = 1, N
        K = ABS (ELEN (I))
        LAST (K) = I
        ELEN (I) = K
  300 CONTINUE
      PFREE = MAXMEM
      RETURN
      END


      SUBROUTINE MC64ID(ICNTL)
      IMPLICIT NONE
      INTEGER ICNTL(10)
      INTEGER I

      ICNTL(1) = 6
      ICNTL(2) = 6
      ICNTL(3) = -1
      DO 10 I = 4,10
        ICNTL(I) = 0
   10 CONTINUE

      RETURN
      END

      SUBROUTINE MC64AD(JOB,N,NE,IP,IRN,A,NUM,CPERM,LIW,IW,LDW,DW,
     &           ICNTL,INFO)
      IMPLICIT NONE
      INTEGER JOB,N,NE,NUM,LIW,LDW
      INTEGER IP(N+1),IRN(NE),CPERM(N),IW(LIW),ICNTL(10),INFO(10)
      DOUBLE PRECISION A(NE),DW(LDW)

      INTEGER I,J,K
      DOUBLE PRECISION FACT,ZERO,RINF
      PARAMETER (ZERO=0.0D+00)
      EXTERNAL FD05AD,MC21AD,MC64BD,MC64RD,MC64SD,MC64WD
      DOUBLE PRECISION FD05AD
      INTRINSIC ABS,LOG

      RINF = FD05AD(5)

      IF (JOB.LT.1 .OR. JOB.GT.5) THEN
        INFO(1) = -1
        INFO(2) = JOB
        IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9001) INFO(1),'JOB',JOB
        GO TO 99
      ENDIF
      IF (N.LT.1) THEN
        INFO(1) = -2
        INFO(2) = N
        IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9001) INFO(1),'N',N
        GO TO 99
      ENDIF
      IF (NE.LT.1) THEN
        INFO(1) = -3
        INFO(2) = NE
        IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9001) INFO(1),'NE',NE
        GO TO 99
      ENDIF
      IF (JOB.EQ.1) K = 5*N
      IF (JOB.EQ.2) K = 4*N
      IF (JOB.EQ.3) K = 10*N + NE
      IF (JOB.EQ.4) K = 5*N
      IF (JOB.EQ.5) K = 5*N
      IF (LIW.LT.K) THEN
        INFO(1) = -4
        INFO(2) = K
        IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9004) INFO(1),K
        GO TO 99
      ENDIF
      IF (JOB.GT.1) THEN
        IF (JOB.EQ.2) K = N
        IF (JOB.EQ.3) K = NE
        IF (JOB.EQ.4) K = 2*N + NE
        IF (JOB.EQ.5) K = 3*N + NE
        IF (LDW.LT.K) THEN
          INFO(1) = -5
          INFO(2) = K
          IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9005) INFO(1),K
          GO TO 99
        ENDIF
      ENDIF
      IF (ICNTL(4).EQ.0) THEN
        DO 3 I = 1,N
          IW(I) = 0
    3   CONTINUE
        DO 6 J = 1,N
          DO 4 K = IP(J),IP(J+1)-1
            I = IRN(K)
            IF (I.LT.1 .OR. I.GT.N) THEN
              INFO(1) = -6
              INFO(2) = J
              IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9006) INFO(1),J,I
              GO TO 99
            ENDIF
            IF (IW(I).EQ.J) THEN
              INFO(1) = -7
              INFO(2) = J
              IF (ICNTL(1).GE.0) WRITE(ICNTL(1),9007) INFO(1),J,I 
              GO TO 99
            ELSE
              IW(I) = J
            ENDIF
    4     CONTINUE
    6   CONTINUE
      ENDIF

      IF (ICNTL(3).GE.0) THEN
        WRITE(ICNTL(3),9020) JOB,N,NE
        WRITE(ICNTL(3),9021) (IP(J),J=1,N+1)
        WRITE(ICNTL(3),9022) (IRN(J),J=1,NE)
        IF (JOB.GT.1) WRITE(ICNTL(3),9023) (A(J),J=1,NE)
      ENDIF

      DO 8 I=1,10
        INFO(I) = 0
    8 CONTINUE

      IF (JOB.EQ.1) THEN
        DO 10 J = 1,N
          IW(J) = IP(J+1) - IP(J)
   10   CONTINUE
        CALL MC21AD(N,IRN,NE,IP,IW(1),CPERM,NUM,IW(N+1))
        GO TO 90
      ENDIF

      IF (JOB.EQ.2) THEN
        CALL MC64BD(N,NE,IP,IRN,A,CPERM,NUM,
     &     IW(1),IW(N+1),IW(2*N+1),IW(3*N+1),DW)
        GO TO 90
      ENDIF

      IF (JOB.EQ.3) THEN
        DO 20 K = 1,NE
          IW(K) = IRN(K)
          DW(K) = ABS(A(K))
   20   CONTINUE
        CALL MC64RD(N,NE,IP,IW,DW)
        CALL MC64SD(N,NE,IP,IW(1),DW,CPERM,NUM,IW(NE+1),
     &     IW(NE+N+1),IW(NE+2*N+1),IW(NE+3*N+1),IW(NE+4*N+1),
     &     IW(NE+5*N+1),IW(NE+6*N+1))
        GO TO 90
      ENDIF

      IF (JOB.EQ.4) THEN
        DO 50 J = 1,N
          FACT = ZERO
          DO 30 K = IP(J),IP(J+1)-1
            IF (ABS(A(K)).GT.FACT) FACT = ABS(A(K))
   30     CONTINUE
          DO 40 K = IP(J),IP(J+1)-1
            DW(2*N+K) = FACT - ABS(A(K))
   40     CONTINUE
   50   CONTINUE
        CALL MC64WD(N,NE,IP,IRN,DW(2*N+1),CPERM,NUM,
     &     IW(1),IW(N+1),IW(2*N+1),IW(3*N+1),IW(4*N+1),
     &     DW(1),DW(N+1))
        GO TO 90
      ENDIF

      IF (JOB.EQ.5) THEN
        DO 75 J = 1,N
          FACT = ZERO
          DO 60 K = IP(J),IP(J+1)-1
            DW(3*N+K) = ABS(A(K))
            IF (DW(3*N+K).GT.FACT) FACT = DW(3*N+K)
   60     CONTINUE
          DW(2*N+J) = FACT
          IF (FACT.NE.ZERO) THEN
            FACT = LOG(FACT)
          ELSE
            FACT = RINF/N
          ENDIF
          DO 70 K = IP(J),IP(J+1)-1
            IF (DW(3*N+K).NE.ZERO) THEN
              DW(3*N+K) = FACT - LOG(DW(3*N+K))
            ELSE
              DW(3*N+K) = RINF/N
            ENDIF
   70     CONTINUE
   75   CONTINUE
        CALL MC64WD(N,NE,IP,IRN,DW(3*N+1),CPERM,NUM,
     &     IW(1),IW(N+1),IW(2*N+1),IW(3*N+1),IW(4*N+1),
     &     DW(1),DW(N+1))
        IF (NUM.EQ.N) THEN
          DO 80 J = 1,N
            IF (DW(2*N+J).NE.ZERO) THEN
              DW(N+J) = DW(N+J) - LOG(DW(2*N+J))
            ELSE
              DW(N+J) = ZERO
            ENDIF
   80     CONTINUE
        ENDIF
        FACT = 0.5*LOG(RINF)
        DO 86 J = 1,N
          IF (DW(J).LT.FACT .AND. DW(N+J).LT.FACT) GO TO 86
          INFO(1) = 2
          GO TO 90
   86   CONTINUE 
      ENDIF

   90 IF (INFO(1).EQ.0 .AND. NUM.LT.N) THEN
        INFO(1) = 1
        IF (ICNTL(2).GE.0) WRITE(ICNTL(2),9011) INFO(1)
      ENDIF
      IF (INFO(1).EQ.2) THEN
        IF (ICNTL(2).GE.0) WRITE(ICNTL(2),9012) INFO(1)
      ENDIF

      IF (ICNTL(3).GE.0) THEN
        WRITE(ICNTL(3),9030) (INFO(J),J=1,2)
        WRITE(ICNTL(3),9031) NUM
        WRITE(ICNTL(3),9032) (CPERM(J),J=1,N)
        IF (JOB.EQ.5) THEN
          WRITE(ICNTL(3),9033) (DW(J),J=1,N)
          WRITE(ICNTL(3),9034) (DW(N+J),J=1,N)
        ENDIF
      ENDIF

   99 RETURN

 9001 FORMAT (' ****** Error in MC64A/AD. INFO(1) = ',I2,
     &        ' because ',(A),' = ',I10)
 9004 FORMAT (' ****** Error in MC64A/AD. INFO(1) = ',I2/
     &        '        LIW too small, must be at least ',I8)
 9005 FORMAT (' ****** Error in MC64A/AD. INFO(1) = ',I2/
     &        '        LDW too small, must be at least ',I8)
 9006 FORMAT (' ****** Error in MC64A/AD. INFO(1) = ',I2/
     &        '        Column ',I8,
     &        ' contains an entry with invalid row index ',I8)
 9007 FORMAT (' ****** Error in MC64A/AD. INFO(1) = ',I2/
     &        '        Column ',I8,
     &        ' contains two or more entries with row index ',I8)
 9011 FORMAT (' ****** Warning from MC64A/AD. INFO(1) = ',I2/
     &        '        The matrix is structurally singular.')
 9012 FORMAT (' ****** Warning from MC64A/AD. INFO(1) = ',I2/
     &        '        Some scaling factors may be too large.')
 9020 FORMAT (' ****** Input parameters for MC64A/AD:'/
     &        ' JOB = ',I8/' N   = ',I8/' NE  = ',I8)
 9021 FORMAT (' IP(1:N+1)  = ',8I8/(14X,8I8))
 9022 FORMAT (' IRN(1:NE)  = ',8I8/(14X,8I8))
 9023 FORMAT (' A(1:NE)    = ',4(1PD14.4)/(14X,4(1PD14.4)))
 9030 FORMAT (' ****** Output parameters for MC64A/AD:'/
     &        ' INFO(1:2)  = ',2I8)
 9031 FORMAT (' NUM        = ',I8)
 9032 FORMAT (' CPERM(1:N) = ',8I8/(14X,8I8))
 9033 FORMAT (' DW(1:N)    = ',5(F11.3)/(14X,5(F11.3)))
 9034 FORMAT (' DW(N+1:2N) = ',5(F11.3)/(14X,5(F11.3)))
      END

      SUBROUTINE MC64BD(N,NE,IP,IRN,A,IPERM,NUM,JPERM,PR,Q,L,D) 
      IMPLICIT NONE
      INTEGER N,NE,NUM
      INTEGER IP(N+1),IRN(NE),IPERM(N),JPERM(N),PR(N),Q(N),L(N)
      DOUBLE PRECISION A(NE),D(N)


      INTEGER I,II,J,JJ,JORD,Q0,QLEN,IDUM,JDUM,ISP,JSP,
     &        K,KK,KK1,KK2,I0,UP,LOW
      DOUBLE PRECISION CSP,DI,DNEW,DQ0,AI,A0,BV
      DOUBLE PRECISION RINF,ZERO,MINONE
      PARAMETER (ZERO=0.0D+0,MINONE=-1.0D+0)
      INTRINSIC ABS,MIN
      EXTERNAL FD05AD,MC64DD,MC64ED,MC64FD
      DOUBLE PRECISION FD05AD


      RINF = FD05AD(5)

      NUM = 0
      BV = RINF
      DO 10 K = 1,N
        IPERM(K) = 0
        JPERM(K) = 0
        PR(K) = IP(K)
        D(K) = ZERO
   10 CONTINUE
      DO 20 J = 1,N
        A0 = MINONE
        DO 30 K = IP(J),IP(J+1)-1
          I = IRN(K)
          AI = ABS(A(K))
          IF (AI.GT.D(I)) D(I) = AI
          IF (JPERM(J).NE.0) GO TO 30
          IF (AI.GE.BV) THEN
            A0 = BV
            IF (IPERM(I).NE.0) GO TO 30
            JPERM(J) = I 
            IPERM(I) = J
            NUM = NUM + 1
          ELSE
            IF (AI.LE.A0) GO TO 30
            A0 = AI
            I0 = I
          ENDIF
   30   CONTINUE
        IF (A0.NE.MINONE .AND. A0.LT.BV) THEN
          BV = A0
          IF (IPERM(I0).NE.0) GO TO 20
          IPERM(I0) = J
          JPERM(J) = I0
          NUM = NUM + 1
        ENDIF
   20 CONTINUE
      DO 25 I = 1,N
        BV = MIN(BV,D(I))
   25 CONTINUE
      IF (NUM.EQ.N) GO TO 1000
      DO 95 J = 1,N
        IF (JPERM(J).NE.0) GO TO 95
        DO 50 K = IP(J),IP(J+1)-1
          I = IRN(K)
          AI = ABS(A(K))
          IF (AI.LT.BV) GO TO 50
          IF (IPERM(I).EQ.0) GO TO 90
          JJ = IPERM(I)
          KK1 = PR(JJ)
          KK2 = IP(JJ+1) - 1
          IF (KK1.GT.KK2) GO TO 50
          DO 70 KK = KK1,KK2
            II = IRN(KK)
            IF (IPERM(II).NE.0) GO TO 70
            IF (ABS(A(KK)).GE.BV) GO TO 80
   70     CONTINUE
          PR(JJ) = KK2 + 1
   50   CONTINUE
        GO TO 95
   80   JPERM(JJ) = II
        IPERM(II) = JJ
        PR(JJ) = KK + 1
   90   NUM = NUM + 1
        JPERM(J) = I
        IPERM(I) = J
        PR(J) = K + 1
   95 CONTINUE
      IF (NUM.EQ.N) GO TO 1000

      DO 99 I = 1,N
        D(I) = MINONE
        L(I) = 0
   99 CONTINUE


      DO 100 JORD = 1,N

        IF (JPERM(JORD).NE.0) GO TO 100
        QLEN = 0
        LOW = N + 1
        UP = N + 1
        CSP = MINONE
        J = JORD
        PR(J) = -1

        DO 115 K = IP(J),IP(J+1)-1
          I = IRN(K)
          DNEW = ABS(A(K))
          IF (CSP.GE.DNEW) GO TO 115
          IF (IPERM(I).EQ.0) THEN
            CSP = DNEW
            ISP = I
            JSP = J
            IF (CSP.GE.BV) GO TO 160
          ELSE
            D(I) = DNEW
            IF (DNEW.GE.BV) THEN
              LOW = LOW - 1
              Q(LOW) = I
            ELSE
              QLEN = QLEN + 1
              L(I) = QLEN
              CALL MC64DD(I,N,Q,D,L,1)
            ENDIF
            JJ = IPERM(I)
            PR(JJ) = J
          ENDIF
  115   CONTINUE

        DO 150 JDUM = 1,NUM
          IF (LOW.EQ.UP) THEN
            IF (QLEN.EQ.0) GO TO 160
            I = Q(1)
            IF (CSP.GE.D(I)) GO TO 160
            BV = D(I)
            DO 152 IDUM = 1,N
              CALL MC64ED(QLEN,N,Q,D,L,1)
              L(I) = 0
              LOW = LOW - 1
              Q(LOW) = I
              IF (QLEN.EQ.0) GO TO 153
              I = Q(1)
              IF (D(I).NE.BV) GO TO 153
  152       CONTINUE
          ENDIF
  153     UP = UP - 1
          Q0 = Q(UP)
          DQ0 = D(Q0)
          L(Q0) = UP
          J = IPERM(Q0)
          DO 155 K = IP(J),IP(J+1)-1
            I = IRN(K)
            IF (L(I).GE.UP) GO TO 155
            DNEW = MIN(DQ0,ABS(A(K)))
            IF (CSP.GE.DNEW) GO TO 155
            IF (IPERM(I).EQ.0) THEN
              CSP = DNEW
              ISP = I
              JSP = J
              IF (CSP.GE.BV) GO TO 160
            ELSE
              DI = D(I)
              IF (DI.GE.BV .OR. DI.GE.DNEW) GO TO 155
              D(I) = DNEW
              IF (DNEW.GE.BV) THEN
                IF (DI.NE.MINONE)
     *            CALL MC64FD(L(I),QLEN,N,Q,D,L,1)
                L(I) = 0
                LOW = LOW - 1
                Q(LOW) = I
              ELSE
                IF (DI.EQ.MINONE) THEN
                  QLEN = QLEN + 1
                  L(I) = QLEN
                ENDIF
                CALL MC64DD(I,N,Q,D,L,1)
              ENDIF
              JJ = IPERM(I)
              PR(JJ) = J
            ENDIF
  155     CONTINUE
  150   CONTINUE
       
  160   IF (CSP.EQ.MINONE) GO TO 190
        BV = MIN(BV,CSP)
        NUM = NUM + 1
        I = ISP
        J = JSP
        DO 170 JDUM = 1,NUM+1
          I0 = JPERM(J)
          JPERM(J) = I
          IPERM(I) = J
          J = PR(J)
          IF (J.EQ.-1) GO TO 190
          I = I0
  170   CONTINUE
  190   DO 191 KK = UP,N
          I = Q(KK)
          D(I) = MINONE
          L(I) = 0
  191   CONTINUE 
        DO 192 KK = LOW,UP-1
          I = Q(KK)
          D(I) = MINONE
  192   CONTINUE
        DO 193 KK = 1,QLEN
          I = Q(KK)
          D(I) = MINONE
          L(I) = 0
  193   CONTINUE

  100 CONTINUE

      IF (NUM.EQ.N) GO TO 1000

      DO 300 J = 1,N
        JPERM(J) = 0
  300 CONTINUE
      K = 0
      DO 310 I = 1,N
        IF (IPERM(I).EQ.0) THEN
          K = K + 1
          PR(K) = I
        ELSE
          J = IPERM(I)
          JPERM(J) = I
        ENDIF
  310 CONTINUE
      K = 0
      DO 320 I = 1,N
        IF (JPERM(I).NE.0) GO TO 320
        K = K + 1
        JDUM = PR(K)
        IPERM(JDUM) = I
  320 CONTINUE

 1000 RETURN
      END

      SUBROUTINE MC64DD(I,N,Q,D,L,IWAY)
      IMPLICIT NONE
      INTEGER I,N,IWAY
      INTEGER Q(N),L(N)
      DOUBLE PRECISION D(N)


      INTEGER IDUM,K,POS,POSK,QK
      PARAMETER (K=2)
      DOUBLE PRECISION DI

      DI = D(I)
      POS = L(I)
      IF (IWAY.EQ.1) THEN
        DO 10 IDUM = 1,N
          IF (POS.LE.1) GO TO 20
          POSK = POS/K
          QK = Q(POSK)
          IF (DI.LE.D(QK)) GO TO 20 
          Q(POS) = QK
          L(QK) = POS 
          POS = POSK
   10   CONTINUE
      ELSE
        DO 15 IDUM = 1,N
          IF (POS.LE.1) GO TO 20
          POSK = POS/K
          QK = Q(POSK)
          IF (DI.GE.D(QK)) GO TO 20
          Q(POS) = QK
          L(QK) = POS
          POS = POSK
   15   CONTINUE
      ENDIF
   20 Q(POS) = I
      L(I) = POS

      RETURN
      END
 
      SUBROUTINE MC64ED(QLEN,N,Q,D,L,IWAY)
      IMPLICIT NONE
      INTEGER QLEN,N,IWAY
      INTEGER Q(N),L(N)
      DOUBLE PRECISION D(N)


      INTEGER I,IDUM,K,POS,POSK
      PARAMETER (K=2)
      DOUBLE PRECISION DK,DR,DI

      I = Q(QLEN)
      DI = D(I)
      QLEN = QLEN - 1
      POS = 1
      IF (IWAY.EQ.1) THEN
        DO 10 IDUM = 1,N
          POSK = K*POS
          IF (POSK.GT.QLEN) GO TO 20
          DK = D(Q(POSK))
          IF (POSK.LT.QLEN) THEN
            DR = D(Q(POSK+1))
            IF (DK.LT.DR) THEN
              POSK = POSK + 1
              DK = DR
            ENDIF
          ENDIF
          IF (DI.GE.DK) GO TO 20
          Q(POS) = Q(POSK)
          L(Q(POS)) = POS
          POS = POSK
   10   CONTINUE
      ELSE
        DO 15 IDUM = 1,N
          POSK = K*POS
          IF (POSK.GT.QLEN) GO TO 20
          DK = D(Q(POSK))
          IF (POSK.LT.QLEN) THEN
            DR = D(Q(POSK+1))
            IF (DK.GT.DR) THEN
              POSK = POSK + 1
              DK = DR
            ENDIF
          ENDIF
          IF (DI.LE.DK) GO TO 20
          Q(POS) = Q(POSK)
          L(Q(POS)) = POS
          POS = POSK
   15   CONTINUE
      ENDIF
   20 Q(POS) = I
      L(I) = POS

      RETURN
      END

      SUBROUTINE MC64FD(POS0,QLEN,N,Q,D,L,IWAY)
      IMPLICIT NONE
      INTEGER POS0,QLEN,N,IWAY
      INTEGER Q(N),L(N)
      DOUBLE PRECISION D(N)


      INTEGER I,IDUM,K,POS,POSK,QK
      PARAMETER (K=2)
      DOUBLE PRECISION DK,DR,DI
 
      IF (QLEN.EQ.POS0) THEN
        QLEN = QLEN - 1
        RETURN
      ENDIF

      I = Q(QLEN)
      DI = D(I)
      QLEN = QLEN - 1
      POS = POS0
      IF (IWAY.EQ.1) THEN
        DO 10 IDUM = 1,N
          IF (POS.LE.1) GO TO 20
          POSK = POS/K
          QK = Q(POSK)
          IF (DI.LE.D(QK)) GO TO 20 
          Q(POS) = QK
          L(QK) = POS 
          POS = POSK
   10   CONTINUE
   20   Q(POS) = I
        L(I) = POS
        DO 30 IDUM = 1,N
          POSK = K*POS
          IF (POSK.GT.QLEN) GO TO 40
          DK = D(Q(POSK))
          IF (POSK.LT.QLEN) THEN
            DR = D(Q(POSK+1))
            IF (DK.LT.DR) THEN
              POSK = POSK + 1
              DK = DR
            ENDIF
          ENDIF
          IF (DI.GE.DK) GO TO 40
          QK = Q(POSK)
          Q(POS) = QK
          L(QK) = POS
          POS = POSK
   30   CONTINUE
      ELSE
        DO 32 IDUM = 1,N
          IF (POS.LE.1) GO TO 34
          POSK = POS/K
          QK = Q(POSK)
          IF (DI.GE.D(QK)) GO TO 34 
          Q(POS) = QK
          L(QK) = POS 
          POS = POSK
   32   CONTINUE
   34   Q(POS) = I
        L(I) = POS
        DO 36 IDUM = 1,N
          POSK = K*POS
          IF (POSK.GT.QLEN) GO TO 40
          DK = D(Q(POSK))
          IF (POSK.LT.QLEN) THEN
            DR = D(Q(POSK+1))
            IF (DK.GT.DR) THEN
              POSK = POSK + 1
              DK = DR
            ENDIF
          ENDIF
          IF (DI.LE.DK) GO TO 40
          QK = Q(POSK)
          Q(POS) = QK
          L(QK) = POS
          POS = POSK
   36   CONTINUE
      ENDIF
   40 Q(POS) = I
      L(I) = POS

      RETURN
      END

      SUBROUTINE MC64RD(N,NE,IP,IRN,A)
      IMPLICIT NONE
      INTEGER N,NE
      INTEGER IP(N+1),IRN(NE)
      DOUBLE PRECISION A(NE)


      INTEGER THRESH,TDLEN
      PARAMETER (THRESH=15,TDLEN=50)
      INTEGER J,IPJ,K,LEN,R,S,HI,FIRST,MID,LAST,TD
      DOUBLE PRECISION HA,KEY
      INTEGER TODO(TDLEN)
      
      DO 100 J = 1,N
        LEN = IP(J+1) - IP(J)
        IF (LEN.LE.1) GO TO 100
        IPJ = IP(J)

        IF (LEN.LT.THRESH) GO TO 400
        TODO(1) = IPJ
        TODO(2) = IPJ + LEN
        TD = 2
  500   CONTINUE
        FIRST = TODO(TD-1)
        LAST = TODO(TD)
        KEY = A((FIRST+LAST)/2)
        DO 475 K = FIRST,LAST-1
          HA = A(K)
          IF (HA.EQ.KEY) GO TO 475
          IF (HA.GT.KEY) GO TO 470
          KEY = HA
          GO TO 470
  475   CONTINUE
        TD = TD - 2
        GO TO 425

  470   MID = FIRST
        DO 450 K = FIRST,LAST-1
          IF (A(K).LE.KEY) GO TO 450
          HA = A(MID)
          A(MID) = A(K)
          A(K) = HA
          HI = IRN(MID)
          IRN(MID) = IRN(K)
          IRN(K) = HI
          MID = MID + 1
  450   CONTINUE
        IF (MID-FIRST.GE.LAST-MID) THEN
          TODO(TD+2) = LAST
          TODO(TD+1) = MID
          TODO(TD) = MID
        ELSE
          TODO(TD+2) = MID
          TODO(TD+1) = FIRST
          TODO(TD) = LAST
          TODO(TD-1) = MID
        ENDIF
        TD = TD + 2

  425   CONTINUE
        IF (TD.EQ.0) GO TO 400 
        IF (TODO(TD)-TODO(TD-1).GE.THRESH) GO TO 500
        TD = TD - 2
        GO TO 425

  400   DO 200 R = IPJ+1,IPJ+LEN-1
          IF (A(R-1) .LT. A(R)) THEN
            HA = A(R)
            HI = IRN(R)
            A(R) = A(R-1)
            IRN(R) = IRN(R-1)
            DO 300 S = R-1,IPJ+1,-1
              IF (A(S-1) .LT. HA) THEN
                A(S) = A(S-1)
                IRN(S) = IRN(S-1)
              ELSE
                A(S) = HA
                IRN(S) = HI
                GO TO 200 
              END IF
  300       CONTINUE
            A(IPJ) = HA
            IRN(IPJ) = HI
          END IF
  200   CONTINUE

  100 CONTINUE

      RETURN
      END

      SUBROUTINE MC64SD(N,NE,IP,IRN,A,IPERM,NUMX,
     &           W,LEN,LENL,LENH,FC,IW,IW4)
      IMPLICIT NONE
      INTEGER N,NE,NUMX
      INTEGER IP(N+1),IRN(NE),IPERM(N), 
     &        W(N),LEN(N),LENL(N),LENH(N),FC(N),IW(N),IW4(4*N)
      DOUBLE PRECISION A(NE)



      INTEGER NUM,NVAL,WLEN,II,I,J,K,L,CNT,MOD,IDUM1,IDUM2,IDUM3
      DOUBLE PRECISION BVAL,BMIN,BMAX,RINF
      EXTERNAL FD05AD,MC64QD,MC64UD
      DOUBLE PRECISION FD05AD


      RINF = FD05AD(5)

      DO 20 J = 1,N
        FC(J) = J
        IW(J) = 0
        LEN(J) = IP(J+1) - IP(J)
   20 CONTINUE
      CNT = 1
      MOD = 1
      NUMX = 0
      CALL MC64UD(CNT,MOD,N,IRN,NE,IP,LEN,FC,IW,NUMX,N,
     &            IW4(1),IW4(N+1),IW4(2*N+1),IW4(3*N+1))

      NUM = NUMX

      IF (NUM.NE.N) THEN
        BMAX = RINF
      ELSE
        BMAX = RINF
        DO 30 J = 1,N
          BVAL = 0.0
          DO 25 K = IP(J),IP(J+1)-1
            IF (A(K).GT.BVAL) BVAL = A(K)
   25     CONTINUE
          IF (BVAL.LT.BMAX) BMAX = BVAL
   30   CONTINUE
        BMAX = 1.001 * BMAX
      ENDIF

      BVAL = 0.0
      BMIN = 0.0
      WLEN = 0
      DO 48 J = 1,N
        L = IP(J+1) - IP(J)
        LENH(J) = L
        LEN(J) = L
        DO 45 K = IP(J),IP(J+1)-1
          IF (A(K).LT.BMAX) GO TO 46
   45   CONTINUE
        K = IP(J+1)
   46   LENL(J) = K - IP(J)
        IF (LENL(J).EQ.L) GO TO 48
        WLEN = WLEN + 1
        W(WLEN) = J
   48 CONTINUE

      DO 90 IDUM1 = 1,NE
        IF (NUM.EQ.NUMX) THEN
          DO 50 I = 1,N
            IPERM(I) = IW(I)
   50     CONTINUE
          DO 80 IDUM2 = 1,NE
            BMIN = BVAL
            IF (BMAX .EQ. BMIN) GO TO 99
            CALL MC64QD(IP,LENL,LEN,W,WLEN,A,NVAL,BVAL)
            IF (NVAL.LE.1) GO TO 99 
            K = 1
            DO 70 IDUM3 = 1,N
              IF (K.GT.WLEN) GO TO 71
              J = W(K)
              DO 55 II = IP(J)+LEN(J)-1,IP(J)+LENL(J),-1
                IF (A(II).GE.BVAL) GO TO 60 
                I = IRN(II)
                IF (IW(I).NE.J) GO TO 55
                IW(I) = 0
                NUM = NUM - 1
                FC(N-NUM) = J
   55         CONTINUE
   60         LENH(J) = LEN(J)
              LEN(J) = II - IP(J) + 1
              IF (LENL(J).EQ.LENH(J)) THEN
                W(K) = W(WLEN)
                WLEN = WLEN - 1
              ELSE
                K = K + 1
              ENDIF
   70       CONTINUE
   71       IF (NUM.LT.NUMX) GO TO 81
   80     CONTINUE
   81     MOD = 1
        ELSE
          BMAX = BVAL
          CALL MC64QD(IP,LEN,LENH,W,WLEN,A,NVAL,BVAL)
          IF (NVAL.EQ.0. OR. BVAL.EQ.BMIN) GO TO 99 
          K = 1
          DO 87 IDUM3 = 1,N
            IF (K.GT.WLEN) GO TO 88
            J = W(K)
            DO 85 II = IP(J)+LEN(J),IP(J)+LENH(J)-1
              IF (A(II).LT.BVAL) GO TO 86
   85       CONTINUE
   86       LENL(J) = LEN(J)
            LEN(J) = II - IP(J)
            IF (LENL(J).EQ.LENH(J)) THEN
              W(K) = W(WLEN)
              WLEN = WLEN - 1
            ELSE
              K = K + 1
            ENDIF
   87     CONTINUE
   88     MOD = 0
        ENDIF
        CNT = CNT + 1
        CALL MC64UD(CNT,MOD,N,IRN,NE,IP,LEN,FC,IW,NUM,NUMX,
     &            IW4(1),IW4(N+1),IW4(2*N+1),IW4(3*N+1))

   90 CONTINUE 

   99 IF (NUMX.EQ.N) GO TO 1000
      DO 300 J = 1,N
        W(J) = 0
  300 CONTINUE
      K = 0
      DO 310 I = 1,N
        IF (IPERM(I).EQ.0) THEN
          K = K + 1
          IW(K) = I
        ELSE
          J = IPERM(I)
          W(J) = I
        ENDIF
  310 CONTINUE
      K = 0
      DO 320 J = 1,N
        IF (W(J).NE.0) GO TO 320
        K = K + 1
        IDUM1 = IW(K)
        IPERM(IDUM1) = J
  320 CONTINUE

 1000 RETURN
      END

      SUBROUTINE MC64QD(IP,LENL,LENH,W,WLEN,A,NVAL,VAL)
      IMPLICIT NONE
      INTEGER WLEN,NVAL
      INTEGER IP(*),LENL(*),LENH(*),W(*)
      DOUBLE PRECISION A(*),VAL

      INTEGER XX,J,K,II,S,POS
      PARAMETER (XX=10)
      DOUBLE PRECISION SPLIT(XX),HA

      NVAL = 0 
      DO 10 K = 1,WLEN
        J = W(K)
        DO 15 II = IP(J)+LENL(J),IP(J)+LENH(J)-1
          HA = A(II)
          IF (NVAL.EQ.0) THEN
            SPLIT(1) = HA
            NVAL = 1
          ELSE
            DO 20 S = NVAL,1,-1
              IF (SPLIT(S).EQ.HA) GO TO 15
              IF (SPLIT(S).GT.HA) THEN
                POS = S + 1
                GO TO 21
              ENDIF
  20        CONTINUE
            POS = 1
  21        DO 22 S = NVAL,POS,-1
              SPLIT(S+1) = SPLIT(S)
  22        CONTINUE
            SPLIT(POS) = HA
            NVAL = NVAL + 1
          ENDIF
          IF (NVAL.EQ.XX) GO TO 11
  15    CONTINUE
  10  CONTINUE
  11  IF (NVAL.GT.0) VAL = SPLIT((NVAL+1)/2)

      RETURN
      END
      
      SUBROUTINE MC64UD(ID,MOD,N,IRN,LIRN,IP,LENC,FC,IPERM,NUM,NUMX,
     &           PR,ARP,CV,OUT)
      IMPLICIT NONE
      INTEGER ID,MOD,N,LIRN,NUM,NUMX
      INTEGER ARP(N),CV(N),IRN(LIRN),IP(N),
     &        FC(N),IPERM(N),LENC(N),OUT(N),PR(N)


      INTEGER I,II,IN1,IN2,J,J1,JORD,K,KK,LAST,NFC,
     &        NUM0,NUM1,NUM2,ID0,ID1

      IF (ID.EQ.1) THEN
        DO 5 I = 1,N
          CV(I) = 0
          ARP(I) = 0
    5   CONTINUE
        NUM1 = N
        NUM2 = N
      ELSE
        IF (MOD.EQ.1) THEN
          DO 8 I = 1,N
            ARP(I) = 0
    8     CONTINUE
        ENDIF
        NUM1 = NUMX
        NUM2 = N - NUMX
      ENDIF
      NUM0 = NUM


      NFC = 0
      ID0 = (ID-1)*N 


      DO 100 JORD = NUM0+1,N

        ID1 = ID0 + JORD
        J = FC(JORD-NUM0)
        PR(J) = -1
        DO 70 K = 1,JORD
          IF (ARP(J).GE.LENC(J)) GO TO 30
          IN1 = IP(J) + ARP(J)
          IN2 = IP(J) + LENC(J) - 1
          DO 20 II = IN1,IN2
            I = IRN(II)
            IF (IPERM(I).EQ.0) GO TO 80
   20     CONTINUE
          ARP(J) = LENC(J)
   30     OUT(J) = LENC(J) - 1
          DO 60 KK = 1,JORD
            IN1 = OUT(J)
            IF (IN1.LT.0) GO TO 50
            IN2 = IP(J) + LENC(J) - 1
            IN1 = IN2 - IN1
            DO 40 II = IN1,IN2
              I = IRN(II)
              IF (CV(I).EQ.ID1) GO TO 40
              J1 = J
              J = IPERM(I)
              CV(I) = ID1
              PR(J) = J1
              OUT(J1) = IN2 - II - 1
              GO TO 70
   40       CONTINUE
   50       J1 = PR(J)
            IF (J1.EQ.-1) THEN
              NFC = NFC + 1
              FC(NFC) = J
              IF (NFC.GT.NUM2) THEN
                LAST = JORD
                GO TO 101
              ENDIF
              GO TO 100
            ENDIF
            J = J1
   60     CONTINUE
   70   CONTINUE

   80   IPERM(I) = J
        ARP(J) = II - IP(J) + 1
        NUM = NUM + 1
        DO 90 K = 1,JORD
          J = PR(J)
          IF (J.EQ.-1) GO TO 95
          II = IP(J) + LENC(J) - OUT(J) - 2
          I = IRN(II)
          IPERM(I) = J
   90   CONTINUE

   95   IF (NUM.EQ.NUM1) THEN
          LAST = JORD
          GO TO 101
        ENDIF
  100 CONTINUE

      LAST = N

  101 DO 110 JORD = LAST+1,N
        NFC = NFC + 1
        FC(NFC) = FC(JORD-NUM0)
  110 CONTINUE

      RETURN
      END

      SUBROUTINE MC64WD(N,NE,IP,IRN,A,IPERM,NUM,
     &           JPERM,OUT,PR,Q,L,U,D) 
      IMPLICIT NONE
      INTEGER N,NE,NUM
      INTEGER IP(N+1),IRN(NE),IPERM(N),
     &        JPERM(N),OUT(N),PR(N),Q(N),L(N)
      DOUBLE PRECISION A(NE),U(N),D(N)


      INTEGER I,I0,II,J,JJ,JORD,Q0,QLEN,JDUM,ISP,JSP,
     &        K,K0,K1,K2,KK,KK1,KK2,UP,LOW
      DOUBLE PRECISION CSP,DI,DMIN,DNEW,DQ0,VJ
      DOUBLE PRECISION RINF,ZERO
      PARAMETER (ZERO=0.0D+0)
      EXTERNAL FD05AD,MC64DD,MC64ED,MC64FD
      DOUBLE PRECISION FD05AD


      RINF = FD05AD(5)

      NUM = 0
      DO 10 K = 1,N
        U(K) = RINF
        D(K) = ZERO
        IPERM(K) = 0
        JPERM(K) = 0
        PR(K) = IP(K)
        L(K) = 0
   10 CONTINUE
      DO 30 J = 1,N
        DO 20 K = IP(J),IP(J+1)-1
          I = IRN(K)
          IF (A(K).GT.U(I)) GO TO 20
          U(I) = A(K)
          IPERM(I) = J
          L(I) = K
   20   CONTINUE
   30 CONTINUE
      DO 40 I = 1,N
        J = IPERM(I)
        IF (J.EQ.0) GO TO 40
        IPERM(I) = 0
        IF (JPERM(J).NE.0) GO TO 40
        NUM = NUM + 1
        IPERM(I) = J
        JPERM(J) = L(I)
   40 CONTINUE
      IF (NUM.EQ.N) GO TO 1000
      DO 95 J = 1,N
        IF (JPERM(J).NE.0) GO TO 95
        K1 = IP(J)
        K2 = IP(J+1) - 1
        IF (K1.GT.K2) GO TO 95
        VJ = RINF
        DO 50 K = K1,K2
          I = IRN(K)
          DI = A(K) - U(I)
          IF (DI.GT.VJ) GO TO 50
          IF (DI.LT.VJ .OR. DI.EQ.RINF) GO TO 55
          IF (IPERM(I).NE.0 .OR. IPERM(I0).EQ.0) GO TO 50
   55     VJ = DI
          I0 = I
          K0 = K
   50   CONTINUE
        D(J) = VJ
        K = K0
        I = I0
        IF (IPERM(I).EQ.0) GO TO 90
        DO 60 K = K0,K2
          I = IRN(K)
          IF (A(K)-U(I).GT.VJ) GO TO 60 
          JJ = IPERM(I)
          KK1 = PR(JJ)
          KK2 = IP(JJ+1) - 1
          IF (KK1.GT.KK2) GO TO 60
          DO 70 KK = KK1,KK2
            II = IRN(KK)
            IF (IPERM(II).GT.0) GO TO 70
            IF (A(KK)-U(II).LE.D(JJ)) GO TO 80
   70     CONTINUE
          PR(JJ) = KK2 + 1
   60   CONTINUE
        GO TO 95
   80   JPERM(JJ) = KK
        IPERM(II) = JJ
        PR(JJ) = KK + 1
   90   NUM = NUM + 1
        JPERM(J) = K
        IPERM(I) = J
        PR(J) = K + 1
   95 CONTINUE
      IF (NUM.EQ.N) GO TO 1000
  
      DO 99 I = 1,N
        D(I) = RINF
        L(I) = 0
   99 CONTINUE


      DO 100 JORD = 1,N

        IF (JPERM(JORD).NE.0) GO TO 100
        DMIN = RINF
        QLEN = 0
        LOW = N + 1
        UP = N + 1
        CSP = RINF
        J = JORD
        PR(J) = -1

        DO 115 K = IP(J),IP(J+1)-1
          I = IRN(K)
          DNEW = A(K) - U(I)
          IF (DNEW.GE.CSP) GO TO 115
          IF (IPERM(I).EQ.0) THEN
            CSP = DNEW
            ISP = K
            JSP = J
          ELSE
            IF (DNEW.LT.DMIN) DMIN = DNEW
            D(I) = DNEW
            QLEN = QLEN + 1
            Q(QLEN) = K
          ENDIF
  115   CONTINUE
        Q0 = QLEN
        QLEN = 0
        DO 120 KK = 1,Q0
          K = Q(KK)
          I = IRN(K)
          IF (CSP.LE.D(I)) THEN
            D(I) = RINF
            GO TO 120
          ENDIF
          IF (D(I).LE.DMIN) THEN
            LOW = LOW - 1
            Q(LOW) = I
            L(I) = LOW
          ELSE
            QLEN = QLEN + 1
            L(I) = QLEN
            CALL MC64DD(I,N,Q,D,L,2)
          ENDIF
          JJ = IPERM(I)
          OUT(JJ) = K
          PR(JJ) = J
  120   CONTINUE

        DO 150 JDUM = 1,NUM

          IF (LOW.EQ.UP) THEN
            IF (QLEN.EQ.0) GO TO 160
            I = Q(1)
            IF (D(I).GE.CSP) GO TO 160
            DMIN = D(I)
  152       CALL MC64ED(QLEN,N,Q,D,L,2)
            LOW = LOW - 1
            Q(LOW) = I
            L(I) = LOW
            IF (QLEN.EQ.0) GO TO 153
            I = Q(1)
            IF (D(I).GT.DMIN) GO TO 153
            GO TO 152
          ENDIF
  153     Q0 = Q(UP-1)
          DQ0 = D(Q0)
          IF (DQ0.GE.CSP) GO TO 160
          UP = UP - 1

          J = IPERM(Q0)
          VJ = DQ0 - A(JPERM(J)) + U(Q0)
          DO 155 K = IP(J),IP(J+1)-1
            I = IRN(K)
            IF (L(I).GE.UP) GO TO 155
            DNEW = VJ + A(K)-U(I)
            IF (DNEW.GE.CSP) GO TO 155
            IF (IPERM(I).EQ.0) THEN
              CSP = DNEW
              ISP = K
              JSP = J
            ELSE
              DI = D(I)
              IF (DI.LE.DNEW) GO TO 155
              IF (L(I).GE.LOW) GO TO 155
              D(I) = DNEW
              IF (DNEW.LE.DMIN) THEN
                IF (L(I).NE.0) 
     *            CALL MC64FD(L(I),QLEN,N,Q,D,L,2)
                LOW = LOW - 1
                Q(LOW) = I
                L(I) = LOW
              ELSE   
                IF (L(I).EQ.0) THEN
                  QLEN = QLEN + 1
                  L(I) = QLEN
                ENDIF
                CALL MC64DD(I,N,Q,D,L,2)
              ENDIF
              JJ = IPERM(I)
              OUT(JJ) = K
              PR(JJ) = J
            ENDIF
  155     CONTINUE
  150   CONTINUE
       
  160   IF (CSP.EQ.RINF) GO TO 190
        NUM = NUM + 1
        I = IRN(ISP)
        IPERM(I) = JSP
        JPERM(JSP) = ISP
        J = JSP
        DO 170 JDUM = 1,NUM
          JJ = PR(J) 
          IF (JJ.EQ.-1) GO TO 180
          K = OUT(J)
          I = IRN(K)
          IPERM(I) = JJ
          JPERM(JJ) = K
          J = JJ
  170   CONTINUE

  180   DO 185 KK = UP,N
          I = Q(KK)
          U(I) = U(I) + D(I) - CSP
  185   CONTINUE 
  190   DO 191 KK = LOW,N
          I = Q(KK)
          D(I) = RINF
          L(I) = 0
  191   CONTINUE 
        DO 193 KK = 1,QLEN
          I = Q(KK)
          D(I) = RINF
          L(I) = 0
  193   CONTINUE

  100 CONTINUE


 1000 DO 200 J = 1,N
        K = JPERM(J)
        IF (K.NE.0) THEN
          D(J) = A(K) - U(IRN(K))
        ELSE
          D(J) = ZERO
        ENDIF
        IF (IPERM(J).EQ.0) U(J) = ZERO
  200 CONTINUE

      IF (NUM.EQ.N) GO TO 1100

      DO 300 J = 1,N
        JPERM(J) = 0
  300 CONTINUE
      K = 0
      DO 310 I = 1,N
        IF (IPERM(I).EQ.0) THEN
          K = K + 1
          OUT(K) = I
        ELSE
          J = IPERM(I)
          JPERM(J) = I
        ENDIF
  310 CONTINUE
      K = 0
      DO 320 J = 1,N
        IF (JPERM(J).NE.0) GO TO 320
        K = K + 1
        JDUM = OUT(K)
        IPERM(JDUM) = J
  320 CONTINUE
 1100 RETURN
      END

      DOUBLE PRECISION FUNCTION FD05AD ( INUM )
      INTEGER INUM
C
C
      DOUBLE PRECISION DC( 5 )
C
C
C
C
      SAVE DC
      DATA DC( 1 ) /    2.220446049250314D-016 /
      DATA DC( 2 ) /    1.110223024625158D-016 /
      DATA DC( 3 ) /    2.225073858507202D-308 /
      DATA DC( 4 ) /    2.225073858507202D-308 /
      DATA DC( 5 ) /    1.797693134862315D+308 /
      IF ( INUM .LE. 0 .OR. INUM .GE. 6 ) THEN
         WRITE(6, 2000) INUM
         STOP
      ELSE
         FD05AD  = DC( INUM )
      ENDIF
      RETURN
 2000 FORMAT( ' INUM =', I3, ' OUT OF RANGE IN FD05A.',
     *        ' EXECUTION TERMINATED.' )
      END
