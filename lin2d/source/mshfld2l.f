C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine MSHFLD 
C     - generate mesh for fluid domain
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE MSHFLD (XH,YH,NX,NY,NUMELE,
     .                   XLAYBD,YLAYBD,
     .                   IELNOD,
     .                   XCORD,YCORD,
     .                   NADJEL,IADJEL)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER NX,NY,NUMELE,IELNOD(MXELE,4),
     .        NADJEL(MXNOD),IADJEL(MXNOD,4)
C
      DOUBLE PRECISION XH,YH,
     .                 XLAYBD(0:MXNX),YLAYBD(0:MXNY),
     .                 XCORD(MXNOD),YCORD(MXNOD)
C
      INTEGER I,J,IEL,IX,IY,IPV1,IPV2,INOD,NUMNOD
C
C....<construction of xlaybd & ylaybd>
C
      DO I=0,NX
         XLAYBD(I)=DBLE(I)*(XH/DBLE(NX))
      ENDDO
C
      DO I=0,NY
         YLAYBD(I)=DBLE(I)*(YH/DBLE(NY))
      ENDDO
C
      DO IEL=1,NUMELE
C.......<find indices of element>
         CALL FINDIX(IEL,NX,NY,IX,IY)
C.......<find global node number of pivot point 1 & 2>
         IPV1=(NY+1)*(IX-1)+IY
         IPV2=(NY+1)*IX+(IY+1)
C.......<find nodal connectivity>
         IELNOD(IEL,1)=IPV1
         IELNOD(IEL,2)=IPV1+1
         IELNOD(IEL,3)=IPV2
         IELNOD(IEL,4)=IPV2-1
C.......<find nodal coordinate>
         XCORD(IELNOD(IEL,1))=XLAYBD(IX-1)
         YCORD(IELNOD(IEL,1))=YLAYBD(IY-1)
         XCORD(IELNOD(IEL,2))=XLAYBD(IX-1)
         YCORD(IELNOD(IEL,2))=YLAYBD(IY)
         XCORD(IELNOD(IEL,3))=XLAYBD(IX)
         YCORD(IELNOD(IEL,3))=YLAYBD(IY)
         XCORD(IELNOD(IEL,4))=XLAYBD(IX)
         YCORD(IELNOD(IEL,4))=YLAYBD(IY-1)
      ENDDO
C
C....<generate element topology in fluid mesh
C.... number of element surrounding a node &
C.... element number of them>
C
      DO IEL=1,NUMELE
         DO J=1,4
            INOD=IELNOD(IEL,J)
            NADJEL(INOD)=NADJEL(INOD)+1
            IADJEL(INOD,NADJEL(INOD))=IEL
         ENDDO
      ENDDO
C
      NUMNOD=(NX+1)*(NY+1)
C
C....<writing fluid mesh data>
C
      OPEN(UNIT=31,FILE='fmesh.dat')
C
      WRITE(31,*) '# FLUID DOMAIN BOUNDARY'
      WRITE(31,*) XH,YH
      WRITE(31,*) '# DISCRETIZATION OF FLUID DOMAIN'
      WRITE(31,*) NX,NY
      WRITE(31,*) '# NUMBER OF ELEMENTS AND NUMBER OF NODES'
      WRITE(31,*) NUMELE,NUMNOD
      WRITE(31,*) '# ELEMENT CONNECTIVITY'
      DO IEL=1,NUMELE
         WRITE(31,*) IEL,(IELNOD(IEL,J),J=1,4)
      ENDDO
C
      WRITE(31,*) '# NODAL COORDINATE'
      DO INOD=1,NUMNOD
         WRITE(31,*) INOD,XCORD(INOD),YCORD(INOD)
      ENDDO
C
      CLOSE(31)
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
