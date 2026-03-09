C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine SPECBC 
C     - generate boundary condition for fluid domain.
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE SPECBC (NX,NY,NUMNOD,
     .                   XLAYBD,YLAYBD,
     .                   XCORD,YCORD,
     .                   NADJEL,
     .                   IBCNUM,BCLTS,
     .                   NPBC,UX,UY)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER NX,NY,NUMNOD,
     .        NADJEL(MXNOD),
     .        IBCNUM,NPBC(MXNOD)
C
      DOUBLE PRECISION XLAYBD(0:MXNX),YLAYBD(0:MXNY),
     .                 XCORD(MXNOD),YCORD(MXNOD),
     .                 BCLTS(2,2),
     .                 UX(MXNOD),UY(MXNOD)
C
      INTEGER INOD,NBCNOD
      DOUBLE PRECISION XDUM,YDUM
C
      NBCNOD=0
C
C....<uniform flow in the x-direction with maginitude L(1,1)>
C
      IF (IBCNUM.EQ.0) THEN
         DO INOD=1,NUMNOD
            IF (NADJEL(INOD).NE.4) THEN
               IF (YCORD(INOD).EQ.YLAYBD(NY).OR.
     .            YCORD(INOD).EQ.YLAYBD(0)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=BCLTS(1,1)
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (XCORD(INOD).EQ.XLAYBD(0).OR.
     .                  XCORD(INOD).EQ.XLAYBD(NX)) THEN
C................<(fx,uy)=(0,0) specified>
                  NPBC(INOD)=3
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE
                  PRINT*,'ERROR IN IBCNUM = ',IBCNUM
                  PRINT*,'PROGRAM STOPPED'
                  STOP
               ENDIF
            ENDIF
         ENDDO
C
C....<boundary velocity is determined by the velocity gradient 
C.... tensor (L) and the coordinate of boundary node.
C.... all Dirichlet b.c., so NPBC=4>
C
      ELSE IF (IBCNUM.EQ.1) THEN
C
         DO INOD=1,NUMNOD
            IF (NADJEL(INOD).NE.4) THEN
               NPBC(INOD)=4
               UX(INOD)=BCLTS(1,1)*XCORD(INOD)+BCLTS(1,2)*YCORD(INOD)
               UY(INOD)=BCLTS(2,1)*XCORD(INOD)+BCLTS(2,2)*YCORD(INOD)
               NBCNOD=NBCNOD+1
            ENDIF
         ENDDO
C
      ELSE IF (IBCNUM.EQ.2) THEN
C
C....<boundary velocity is determined by the velocity gradient 
C.... tensor (L) and the relative coordinate of boundary node
C.... based on the center of fluid domain.
C.... all Dirichlet b.c., so NPBC=1>
C
         DO INOD=1,NUMNOD
            IF (NADJEL(INOD).NE.4) THEN
               NPBC(INOD)=4
               XDUM=XCORD(INOD)-(XLAYBD(0)+XLAYBD(NX))/2d0
               YDUM=YCORD(INOD)-(YLAYBD(0)+YLAYBD(NY))/2d0
               UX(INOD)=BCLTS(1,1)*XDUM+BCLTS(1,2)*YDUM
               UY(INOD)=BCLTS(2,1)*XDUM+BCLTS(2,2)*YDUM
               NBCNOD=NBCNOD+1
            ENDIF
         ENDDO
C
      ELSE IF (IBCNUM.EQ.3) THEN
C
C.......<upper surface drag flow>
C
         DO INOD=1,NUMNOD
            IF (NADJEL(INOD).NE.4) THEN
               IF (YCORD(INOD).EQ.YLAYBD(NY)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=BCLTS(1,1)
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (YCORD(INOD).EQ.YLAYBD(0)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (XCORD(INOD).EQ.XLAYBD(0).OR.
     .                  XCORD(INOD).EQ.XLAYBD(NX)) THEN
C................<(fx,uy)=(0,0) specified>
                  NPBC(INOD)=3
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE
                  PRINT*,'ERROR IN IBCNUM = ',IBCNUM
                  PRINT*,'PROGRAM STOPPED'
                  STOP
               ENDIF
            ENDIF
         ENDDO
C
      ELSE IF (IBCNUM.EQ.4) THEN
C
C.......<pressure driven pipe flow>
C
         DO INOD=1,NUMNOD
            IF (NADJEL(INOD).NE.4) THEN
               IF (YCORD(INOD).EQ.YLAYBD(0).OR.
     .             YCORD(INOD).EQ.YLAYBD(NY)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (XCORD(INOD).EQ.XLAYBD(0)) THEN
C
C................<(fx,uy)=(P,0) specified:
C................  fx=(dp/dx)*XH : specifed pressure drop>
C
                  NPBC(INOD)=3
                  UX(INOD)=BCLTS(1,1)*XLAYBD(NX)
     .                    *2d0*(YLAYBD(NY)/NY)/2d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (XCORD(INOD).EQ.XLAYBD(NX)) THEN
C
C................<(fx,uy)=(0,0) specified>
C
                  NPBC(INOD)=3
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE
                  PRINT*,'ERROR IN IBCNUM = ',IBCNUM
                  PRINT*,'PROGRAM STOPPED'
                  STOP
               ENDIF
            ENDIF
         ENDDO
C
      ELSE IF (IBCNUM.EQ.5) THEN
C
C.......<upper surface driven cavity flow>
C
         DO INOD=1,NUMNOD
            IF (NADJEL(INOD).NE.4) THEN
               IF (YCORD(INOD).EQ.YLAYBD(0)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (XCORD(INOD).EQ.XLAYBD(0)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (XCORD(INOD).EQ.XLAYBD(NX)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=0d0
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE IF (YCORD(INOD).EQ.YLAYBD(NY)) THEN
                  NPBC(INOD)=4
                  UX(INOD)=BCLTS(1,1)
                  UY(INOD)=0d0
                  NBCNOD=NBCNOD+1
               ELSE
                  PRINT*,'ERROR IN IBCNUM = ',IBCNUM
                  PRINT*,'PROGRAM STOPPED'
                  STOP
               ENDIF
            ENDIF
         ENDDO
C
      ELSE
C
         PRINT*,'UNDEFINED BOUDNARY CONDITION CODE = ',IBCNUM
         PRINT*,'PROGRAM STOPPED'
         STOP
C
      ENDIF
C
      PRINT*,'NUMBER OF BOUNDARY NODE = ',NBCNOD
C
      IF (NBCNOD.NE.(2*(NX+NY))) THEN
         PRINT*,'ERROR IN FINDING BOUNDARY NODE'
         PRINT*,'PROGRAM STOPPED'
         STOP
      ENDIF
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
