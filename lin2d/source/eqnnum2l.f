C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine EQNNUM 
C     - set equation number for each degree of freedom of
C       node (velocity u,v), element (pressure), 
C       collocation point (lagragian multiplier), and 
C       rigid body motion (U,V,\omega).
C       * IEQNOD: equation number of velocity component at a node
C       * IEQELE: equation number of pressure in an element
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE EQNNUM (NUMELE,NUMNOD,NUMEQN,IELNOD,
     .                   IEQNOD,IEQELE)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER NUMELE,NUMNOD,NUMEQN,
     .        IELNOD(MXELE,4),
     .        IEQNOD(MXNOD,2),IEQELE(MXELE)
C
      INTEGER INOD,IEL,IEQ
C
C....<initialize output variables>
C
      DO INOD=1,MXNOD
         IEQNOD(INOD,1)=0
         IEQNOD(INOD,2)=0
      ENDDO
C
      DO IEL=1,MXELE
         IEQELE(IEL)=0
      ENDDO
C
C....<set initial value>
C
      INOD=1
      IEL=1
C
      IEQ=1
C
      DO WHILE (IEQ.LE.NUMEQN)

         IF (INOD.LE.IELNOD(IEL,3)) THEN
C
            IEQNOD(INOD,1)=IEQ
            IEQ=IEQ+1
            IEQNOD(INOD,2)=IEQ
            IEQ=IEQ+1
C
            INOD=INOD+1
C
         ELSE IF (INOD.GT.IELNOD(IEL,3)) THEN
C
            IEQELE(IEL)=IEQ
            IEQ=IEQ+1
C
            IEL=IEL+1
C
         ENDIF
C
      ENDDO
C
C....<another way: all velocity; then pressure.>
C
CC
C      DO INOD=1,NUMNOD
C         IEQNOD(INOD,1)=IEQ
C         IEQ=IEQ+1
C         IEQNOD(INOD,2)=IEQ
C         IEQ=IEQ+1
C      ENDDO
CC
C      DO IEL=1,NUMELE
C         IEQELE(IEL)=IEQ
C         IEQ=IEQ+1
C      ENDDO
C
C      IF (IEQ-1.NE.NUMEQN) THEN
C         PRINT*,'ERROR IN ASSIGNMENT OF EQNNUM'
C         STOP
C      ENDIF
CC
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
