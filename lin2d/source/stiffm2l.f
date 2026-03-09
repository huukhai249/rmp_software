C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine STIFFM 
C     - construct element stiffness matrix for (u,v,p)
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE STIFFM (IQPT,WT,
     .                   DETJ,VISC,
     .                   DNDX1,DNDX2,
     .                   SKELEM,SPELEM)
C
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER IQPT
C
      DOUBLE PRECISION WT(NUMQPT),DETJ,VISC,
     .                 DNDX1(4),DNDX2(4),
     .                 SKELEM(3,4,4),
     .                 SPELEM(2,4)
C
      INTEGER I,J
C
      DOUBLE PRECISION DINFAC
C
      DINFAC=WT(IQPT)*DETJ
C
      DO I=1,4
C
C.......<element stiffness matrix associated with velocity degree
C....... of freedom is composed of three submatrices.
C....... see Techical Note (TN01) for detail>
C
C....... SKELEM(ISK,I,J)
C.......... II=1,JJ=1 : ISK=1
C.......... II=2,JJ=2 : ISK=2
C.......... II=1,JJ=2 : ISK=3
C.......... II=2,JJ=1 : ISK=3
C
C
         DO J=1,I
            SKELEM(1,I,J)=SKELEM(1,I,J)
     .                   +DINFAC*VISC*(2d0*DNDX1(I)*DNDX1(J)
     .                                +DNDX2(I)*DNDX2(J))
            SKELEM(2,I,J)=SKELEM(2,I,J)
     .                   +DINFAC*VISC*(DNDX1(I)*DNDX1(J)
     .                                +2d0*DNDX2(I)*DNDX2(J))
C
C..........<applying symmetry to reduce computation>
C
            IF (I.NE.J) THEN
               SKELEM(1,J,I)=SKELEM(1,I,J)
               SKELEM(2,J,I)=SKELEM(2,I,J)
            ENDIF
         ENDDO
C
         DO J=1,4
            SKELEM(3,I,J)=SKELEM(3,I,J)
     .                   +DINFAC*VISC*(DNDX2(I)*DNDX1(J))
         ENDDO
C
C.......<element stiffness matrix associated with pressure degree
C....... of freedom is composed of two sub-vectors
C....... see Technical Note (TN01) for detail>
C
         SPELEM(1,I)=SPELEM(1,I)+DINFAC*DNDX1(I)
         SPELEM(2,I)=SPELEM(2,I)+DINFAC*DNDX2(I)
C
      ENDDO
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
