C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine ASBFLD 
C     - assembly of global stiffness matrix component for fluid
C       domain; i.e., for (u,v,p) components.
C     - sparse matrix assembly
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE ASBFLD (IEL,NODSEL,
     .                   IEQNOD,IEQELE,
     .                   SKELEM,SPELEM,
     .                   IROWPT,ICN,SKGLBL)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER IEL,NODSEL(4),
     .        IEQNOD(MXNOD,2),IEQELE(MXELE),
     .        IROWPT(MXEQN+1),ICN(MKGLBL)
C
      DOUBLE PRECISION SKELEM(3,4,4),SPELEM(2,4),
     .                 SKGLBL(MKGLBL)
C
      INTEGER J2DT1D
C
      INTEGER I,II,NR,NROW,J,JJ,NC,NCOL,
     .        ISK,IKGLBL,NEQP
C
      NEQP=IEQELE(IEL)
C
      DO I=1,4
C
         NR=NODSEL(I)
         DO II=1,2
C
C..........<equation number of II-th velocity component of
C.......... the node NR. this produces row number of 2-D
C.......... global stiffness matrix, thought it will be
C.......... transformed into 1-D vector>
C
            NROW=IEQNOD(NR,II)
C
            DO J=1,4
               NC=NODSEL(J)
               DO JJ=1,2
C
C................<similarly, column number of JJ-th velocity 
C................ component of the node NC>
C
                  NCOL=IEQNOD(NC,JJ)
C
C................<determine submatrix table: see subroutine STIFFM>
C................ II=1,JJ=1 : ISK=1
C................ II=2,JJ=2 : ISK=2
C................ II=1,JJ=2 : ISK=3
C................ II=2,JJ=1 : ISK=3
C
                  IF ((II+JJ).EQ.2) THEN
                     ISK=1
                  ELSE IF ((II+JJ).EQ.3) THEN
                     ISK=3
                  ELSE IF ((II+JJ).EQ.4) THEN
                     ISK=2
                  ENDIF
C
                  IKGLBL=J2DT1D(NROW,NCOL,IROWPT,ICN)
                  ICN(IKGLBL)=NCOL
C
                  IF (II.LE.JJ) THEN
                     SKGLBL(IKGLBL)=SKGLBL(IKGLBL)
     .                             +SKELEM(ISK,I,J)
                  ELSE
                     SKGLBL(IKGLBL)=SKGLBL(IKGLBL)
     .                             +SKELEM(ISK,J,I)
                  ENDIF  
C
               ENDDO
            ENDDO
C
C..........<pressure term in velocity node>
C
            IKGLBL=J2DT1D(NROW,NEQP,IROWPT,ICN)
            ICN(IKGLBL)=NEQP
C
            SKGLBL(IKGLBL)=SKGLBL(IKGLBL)+SPELEM(II,I)
C
         ENDDO
C
      ENDDO
C
C....<pressure equation row>
C
      DO J=1,4
C
         NC=NODSEL(J)
C
         DO JJ=1,2
C
            NCOL=IEQNOD(NC,JJ)
C
            IKGLBL=J2DT1D(NEQP,NCOL,IROWPT,ICN)
            ICN(IKGLBL)=NCOL
C
            SKGLBL(IKGLBL)=SKGLBL(IKGLBL)+SPELEM(JJ,J)
C
         ENDDO
C
      ENDDO
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     FUNCTION J2DT1D 
C     - find 1-D index IKGLBL of sparse matrix entry in CRS format
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      INTEGER FUNCTION J2DT1D (NROW,NCOL,IROWPT,ICN)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER NROW,NCOL,
     .        IROWPT(MXEQN+1),ICN(MKGLBL)
C
      INTEGER IKGLBL
C
      DO IKGLBL=IROWPT(NROW),(IROWPT(NROW+1)-1)
C
         IF (ICN(IKGLBL).EQ.NCOL) THEN
C
            J2DT1D=IKGLBL
            GOTO 100
C
         ELSE IF (ICN(IKGLBL).EQ.0) THEN
C
            J2DT1D=IKGLBL
            GOTO 100
C
         ENDIF
C
      ENDDO
C
      PRINT*,'INDEX FINDING ERROR FOR CRS FORMAT'
      PRINT*,'FOR (NROW,NCOL) = ',NROW,NCOL
      PRINT*,'PROGRAM STOPPED'
      STOP
C
100   CONTINUE
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
