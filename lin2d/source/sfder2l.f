C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine SFDER 
C     - obtain value of derivative of shape function at 
C       quadrature point as well as determinant of
C       jacobian matrix
C       * IQPT: index of present quadrature point
C       * IEL: present element number
C       * NODSEL: element connectivity of present element
C
C       * DETJ: determinant of jacobian matrix evaluated at quadrature
C               point
C       * DNDX1: value of derivative of i-th shape function w.r.t 
C                global x coordinate at qudrature point for a given
C                element
C       * DNDX2: value of derivative of i-th shape function w.r.t 
C                global y coordinate at qudrature point for a given
C                element
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE SFDER (IQPT,IEL,NODSEL,
     .                  SF,XCORD,YCORD,
     .                  DETJ,DNDX1,DNDX2)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER IQPT,IEL,NODSEL(4) 
C
      DOUBLE PRECISION SF(3,4,NUMQPT),
     .                 XCORD(MXNOD),YCORD(MXNOD),
     .                 DETJ,
     .                 DNDX1(4),DNDX2(4)
C
      INTEGER I,J,INOD,NODNUM
C
      DOUBLE PRECISION RJAC(2,2),RJACI(2,2)
C
      DO I=1,2
         DO J=1,2
            RJAC(I,J)=0d0
            RJACI(I,J)=0d0
         ENDDO
      ENDDO
C
C....<Jacobian matrix, RJAC, at given quadrature point, given element>
C
      DO INOD=1,4
         NODNUM=NODSEL(INOD)
         DO J=1,2
            RJAC(J,1)=RJAC(J,1)+SF(J+1,INOD,IQPT)*XCORD(NODNUM)
            RJAC(J,2)=RJAC(J,2)+SF(J+1,INOD,IQPT)*YCORD(NODNUM)
         ENDDO
      ENDDO
C
C....<determinant>
C
      DETJ=RJAC(1,1)*RJAC(2,2)-RJAC(1,2)*RJAC(2,1)
      IF (DETJ.LE.0d0) THEN
         PRINT*,'DETERMINANT OF JACOBAIN IS NEGATIVE AT ELEMENT =',IEL
         PRINT*,'PROGRAM STOPPED'
         STOP
      ENDIF
C
C....<inverse jacobian matrix>
C
      RJACI(1,1)=RJAC(2,2)/DETJ
      RJACI(1,2)=-RJAC(1,2)/DETJ
      RJACI(2,1)=-RJAC(2,1)/DETJ
      RJACI(2,2)=RJAC(1,1)/DETJ
C
C....<value of derivative of shape function w.r.t global coordinate>
C
      DO INOD=1,4
         DNDX1(INOD)=RJACI(1,1)*SF(2,INOD,IQPT)
     .              +RJACI(1,2)*SF(3,INOD,IQPT)
         DNDX2(INOD)=RJACI(2,1)*SF(2,INOD,IQPT)
     .              +RJACI(2,2)*SF(3,INOD,IQPT)
      ENDDO
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
