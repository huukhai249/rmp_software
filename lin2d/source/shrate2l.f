C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine SHRATE 
C     - solve total shear rate  at each nodal point
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE SHRATE (NUMNOD,
     .                   IELNOD,NADJEL,IADJEL,IEQNOD,
     .                   XCORD,YCORD,
     .                   FORCE,TNDSRT,TELSRT)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
C....<function call>
C
      DOUBLE PRECISION DNDXI1,DNDXI2
C
      INTEGER NUMNOD,IELNOD(MXELE,4),
     .        NADJEL(MXNOD),IADJEL(MXNOD,4),IEQNOD(MXNOD,2)
C
      DOUBLE PRECISION XCORD(MXNOD),YCORD(MXNOD),
     .                 FORCE(MXEQN),TNDSRT(MXNOD),TELSRT(MXNOD)
C
      INTEGER INOD,IIEL,IEL,I,J,JNOD,II,KNOD,IEQ1,IEQ2,JEL
C
      DOUBLE PRECISION XI,ETA,RJAC(2,2),RJACI(2,2),
     .                 DETJ,DNDX1(4),DNDX2(4),
     .                 EPS11,EPS12,EPS22,DUM
C
C....<total shear rate at node, direct calculation: TNDSRT>
C
      DO INOD=1,NUMNOD
C
         TNDSRT(INOD)=0d0
         DO IIEL=1,NADJEL(INOD)
            IEL=IADJEL(INOD,IIEL)
            DO J=1,4
               IF (INOD.EQ.IELNOD(IEL,J)) THEN
                  JNOD=J
                  GOTO 100
               ENDIF
            ENDDO
C
100         CONTINUE
C
C..........<find local coordinate of the node>
C
            IF (JNOD.EQ.1) THEN
               XI=-1d0
               ETA=-1d0
            ELSE IF (JNOD.EQ.2) THEN
               XI=-1d0
               ETA=1d0
            ELSE IF (JNOD.EQ.3) THEN
               XI=1d0
               ETA=1d0
            ELSE IF (JNOD.EQ.4) THEN
               XI=1d0
               ETA=-1d0
            ELSE
               PRINT*,'ERROR IN FINDING LOCAL NODE: SHRATE'
               PRINT*,'PROGRAM STOPPED'
               STOP
            ENDIF
C
            DO I=1,2
               DO J=1,2
                  RJAC(I,J)=0d0
                  RJACI(I,J)=0d0
               ENDDO
            ENDDO
C
C..........<jacobian matrix evaluated at local coordinate of node>
C
            DO II=1,4
               KNOD=IELNOD(IEL,II)
               RJAC(1,1)=RJAC(1,1)+DNDXI1(XI,ETA,II)*XCORD(KNOD)
               RJAC(1,2)=RJAC(1,2)+DNDXI1(XI,ETA,II)*YCORD(KNOD)
               RJAC(2,1)=RJAC(2,1)+DNDXI2(XI,ETA,II)*XCORD(KNOD)
               RJAC(2,2)=RJAC(2,2)+DNDXI2(XI,ETA,II)*YCORD(KNOD)
            ENDDO
C
C..........<determinant of jacobian matrix>
C
            DETJ=RJAC(1,1)*RJAC(2,2)-RJAC(1,2)*RJAC(2,1)
            IF (DETJ.LE.0d0) THEN
               PRINT*,'DETERMINANT OF JACOBAIN IS NEGATIVE =',IEL
               PRINT*,'PROGRAM STOPPED'
               STOP
            ENDIF
C
C..........<inverse jacobian matrix>
C
            RJACI(1,1)=RJAC(2,2)/DETJ
            RJACI(1,2)=-RJAC(1,2)/DETJ
            RJACI(2,1)=-RJAC(2,1)/DETJ
            RJACI(2,2)=RJAC(1,1)/DETJ
C
C..........<value of derivative of shape function>
C
            DO II=1,4
               DNDX1(II)=RJACI(1,1)*DNDXI1(XI,ETA,II)
     .                    +RJACI(1,2)*DNDXI2(XI,ETA,II)
               DNDX2(II)=RJACI(2,1)*DNDXI1(XI,ETA,II)
     .                    +RJACI(2,2)*DNDXI2(XI,ETA,II)
            ENDDO
C
C
C.......<component of rate of deformation tensor>
C
            EPS11=0d0
            EPS22=0d0
            EPS12=0d0
C
            DO II=1,4
C
               IEQ1=IEQNOD(IELNOD(IEL,II),1)
               IEQ2=IEQNOD(IELNOD(IEL,II),2)
C
               EPS11=EPS11+DNDX1(II)*FORCE(IEQ1)
               EPS22=EPS22+DNDX2(II)*FORCE(IEQ2)
               EPS12=EPS12
     .           +(DNDX2(II)*FORCE(IEQ1)+DNDX1(II)*FORCE(IEQ2))/2d0
C
            ENDDO
C
C..........<total shear rate>
C
            DUM=SQRT(2d0*(EPS11**2+EPS22**2+2d0*EPS12**2))
C
            TNDSRT(INOD)=TNDSRT(INOD)+DUM
C
         ENDDO
C
         TNDSRT(INOD)=TNDSRT(INOD)/DBLE(NADJEL(INOD))
C
      ENDDO
C
C....<total shear rate at node, evaluated by averaging of
C.... total shear rate at center of surrounding element>
C
      DO INOD=1,NUMNOD
C
         TELSRT(INOD)=0d0
C
C.......<if corner node, then apply nodal shear rate obtained above>
C
         IF (NADJEL(INOD).EQ.1) THEN
            TELSRT(INOD)=TNDSRT(INOD)
            GOTO 107
         ENDIF
C
C.......<for each surrounding element>
C
         DO IEL=1,NADJEL(INOD)
            JEL=IADJEL(INOD,IEL)
C
C..........<local coordinate at element center>
C
            XI=0d0
            ETA=0d0
C
            DO I=1,2
               DO J=1,2
                  RJAC(I,J)=0d0
                  RJACI(I,J)=0d0
               ENDDO
            ENDDO
C
C..........<jacobian matrix evaluated at local coordinate of node>
C
            DO II=1,4
               KNOD=IELNOD(JEL,II)
               RJAC(1,1)=RJAC(1,1)+DNDXI1(XI,ETA,II)*XCORD(KNOD)
               RJAC(1,2)=RJAC(1,2)+DNDXI1(XI,ETA,II)*YCORD(KNOD)
               RJAC(2,1)=RJAC(2,1)+DNDXI2(XI,ETA,II)*XCORD(KNOD)
               RJAC(2,2)=RJAC(2,2)+DNDXI2(XI,ETA,II)*YCORD(KNOD)
            ENDDO
C
C
C..........<determinant of jacobian matrix>
C
            DETJ=RJAC(1,1)*RJAC(2,2)-RJAC(1,2)*RJAC(2,1)
            IF (DETJ.LE.0d0) THEN
               PRINT*,'DETERMINANT OF JACOBAIN IS NEGATIVE =',IEL
               PRINT*,'PROGRAM STOPPED'
               STOP
            ENDIF
C
C..........<inverse jacobian matrix>
C
            RJACI(1,1)=RJAC(2,2)/DETJ
            RJACI(1,2)=-RJAC(1,2)/DETJ
            RJACI(2,1)=-RJAC(2,1)/DETJ
            RJACI(2,2)=RJAC(1,1)/DETJ
C
C
C.........<value of derivative of shape function>
C
            DO II=1,4
               DNDX1(II)=RJACI(1,1)*DNDXI1(XI,ETA,II)
     .                    +RJACI(1,2)*DNDXI2(XI,ETA,II)
               DNDX2(II)=RJACI(2,1)*DNDXI1(XI,ETA,II)
     .                    +RJACI(2,2)*DNDXI2(XI,ETA,II)
            ENDDO
C
C..........<component of rate of deformation tensor>
C
            EPS11=0d0
            EPS22=0d0
            EPS12=0d0
C
            DO II=1,4
C
               IEQ1=IEQNOD(IELNOD(JEL,II),1)
               IEQ2=IEQNOD(IELNOD(JEL,II),2)
C
               EPS11=EPS11+DNDX1(II)*FORCE(IEQ1)
               EPS22=EPS22+DNDX2(II)*FORCE(IEQ2)
               EPS12=EPS12
     .              +(DNDX2(II)*FORCE(IEQ1)+DNDX1(II)*FORCE(IEQ2))/2d0
C
C
            ENDDO
C
C..........<total shear rate>
C
            DUM=SQRT(2d0*(EPS11**2+EPS22**2+2d0*EPS12**2))
            TELSRT(INOD)=TELSRT(INOD)+DUM
C
         ENDDO
C
         TELSRT(INOD)=TELSRT(INOD)/NADJEL(INOD)
C
107      CONTINUE
C
      ENDDO
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
