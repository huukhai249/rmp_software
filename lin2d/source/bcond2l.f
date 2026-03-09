C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine BCOND 
C     - apply boundary condition for global matrix equation
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE BCOND (NUMNOD,NUMELE,NUMEQN,
     .                  IEQNOD,IEQELE,
     .                  NPBC,UX,UY,
     .                  IROWPT,ICN,
     .                  SKGLBL,FORCE)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER J2DT1D 
C
      INTEGER NUMNOD,NUMELE,NUMEQN,
     .        IEQNOD(MXNOD,2),IEQELE(MXELE),
     .        NPBC(MXNOD),
     .        IROWPT(MXEQN+1),ICN(MKGLBL)
C
      DOUBLE PRECISION UX(MXNOD),UY(MXNOD),
     .                 SKGLBL(MKGLBL),FORCE(MXEQN)
C
      INTEGER INOD,NBC,IEQ,IEL,IKG
C
      INTEGER IFLAG
C
C....<check if all boundary conditions are Dirichlet(0) or not(1)>
C
      IFLAG=0
C
      DO INOD=1,NUMNOD
C
         NBC=NPBC(INOD)
C
         IF (NBC.EQ.1 .OR. NBC.EQ.2 .OR. NBC.EQ.3) THEN
            IFLAG=IFLAG+1
         ENDIF
C
         IF (NBC.NE.0) THEN
C
C..........<traction in x direction>
C
            IF (NBC.EQ.1 .OR. NBC.EQ.3) THEN
               IEQ=IEQNOD(INOD,1)
               FORCE(IEQ)=UX(INOD)
            ENDIF
C
C..........<traction in y direction>
C
            IF (NBC.EQ.1 .OR. NBC.EQ.2) THEN
               IEQ=IEQNOD(INOD,2)
               FORCE(IEQ)=UY(INOD)
            ENDIF
C
C..........<velocity in x direction>
C
            IF (NBC.EQ.2 .OR. NBC.EQ.4) THEN
               IEQ=IEQNOD(INOD,1)
               IKG=J2DT1D(IEQ,IEQ,IROWPT,ICN)
               SKGLBL(IKG)=SKBC*SKGLBL(IKG)
               FORCE(IEQ)=SKGLBL(IKG)*UX(INOD)
            ENDIF
C
C..........<velocity in y direction>
C
            IF (NBC.EQ.3 .OR. NBC.EQ.4) THEN
               IEQ=IEQNOD(INOD,2)
               IKG=J2DT1D(IEQ,IEQ,IROWPT,ICN)
               SKGLBL(IKG)=SKBC*SKGLBL(IKG)
               FORCE(IEQ)=SKGLBL(IKG)*UY(INOD)
            ENDIF
C
         ELSE IF (NBC.LT.0 .OR. NBC.GT.4) THEN
            PRINT*,'UNDEFINED TYPE OF BOUNDARY CONDITION ',NBC 
            PRINT*,'PROGRAM STOPPED'
            STOP
         ENDIF
C
      ENDDO
C
C....<in case of all Dirichlet B.C.>
C
      IF (IFLAG.EQ.0) THEN
         PRINT*,'ALL BOUNDARY CONDITIONS ARE DIRICHLET'
         PRINT*,'   PRESSURE IN ELEMENT 1 IS ASSIGNED BY ZERO'
c        IEQ=IEQELE(1)
c        IKG=J2DT1D(IEQ,IEQ,IROWPT,ICN)
c        SKGLBL(IKG)=SKBC
c        FORCE(IEQ)=0d0
c        IEQ=IEQNOD(1,1)
c        IKG=J2DT1D(IEQ,IEQ,IROWPT,ICN)
c        SKGLBL(IKG)=SKBC
c        FORCE(IEQ)=0d0
      ENDIF
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
