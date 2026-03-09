C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     header file 'include.h' 
C     - vector and matrix size
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      INTEGER MXNOD,MXELE,MXEQN,MXNX,MXNY,MKGLBL,NUMQPT
      DOUBLE PRECISION SKBC
C
C....<maximum number of nodes>
C
      PARAMETER (MXNOD=10201)
C
C....<maximum number of elements>
C
      PARAMETER (MXELE=10000)
C
C....<maximum number of equations (d.o.f.'s)>
C
      PARAMETER (MXEQN=30402)
C
C....<maximum number of discretization in x direction in fluid domain>
C
      PARAMETER (MXNX=100)
C
C....<maximum number of discretization in y direction in fluid domain>
C
      PARAMETER (MXNY=100)
C
C....<maximum size of 1-D array for assembly global matrix>
C
      PARAMETER (MKGLBL=522405)
C
C....<number of quadrature points>
C
      PARAMETER (NUMQPT=9)
C
C....<blasting coefficient for essential boundary condition>
C
      PARAMETER (SKBC=1.0d23)
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
