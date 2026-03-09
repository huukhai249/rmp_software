C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
C     STOKES FLOW PROGRAM FINITE ELEMENT METHOD
C     BI-LINEAR VELOCITY AND CONSTANT PRESSURE
C
C     Developed by W.R. Hwang
C     03-01-2005, RMP, GSNU, e-mail: wrhwang@gsnu.ac.kr
C
C   Copyright (C) 2000-2005 Wook Ryol Hwang
C   Permission to copy or distribute this software or documentation
C   in hard copy or soft copy granted only by written license
C   obtained from Wook Ryol Hwang.
C   All rights reserved. No part of this publication may be reproduced,
C   stored in a retrieval system ( e.g., in memory, disk, or core)
C   or be transmitted by any means, electronic, mechanical, photocopy,
C   recording, or otherwise, without written permission from the
C   author.
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      PROGRAM LIN2D
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
C....<mesh data for fluid>
C
      INTEGER NUMELE,NUMNOD,
     .        NX,NY,
     .        IELNOD(MXELE,4),
     .        NADJEL(MXNOD),IADJEL(MXNOD,4)
C
      DOUBLE PRECISION XH,YH,
     .                 XLAYBD(0:MXNX),YLAYBD(0:MXNY),
     .                 XCORD(MXNOD),YCORD(MXNOD)
C
C....<boundary condition for fluid domain>
C
      INTEGER IBCNUM,NPBC(MXNOD)
C
      DOUBLE PRECISION BCLTS(2,2),UX(MXNOD),UY(MXNOD)
C
C....<equation number array>
C
      INTEGER NUMEQN,IEQNOD(MXNOD,2),IEQELE(MXELE)
C
C....<assembled sparse matrix>
C
      INTEGER NKGLBL,ICN(MKGLBL),IROWPT(MXEQN+1),NNZROW(MXEQN)
C
      DOUBLE PRECISION SKGLBL(MKGLBL)
C
C....<viscosity: g-Newtonian>
C
      INTEGER ITRVSC,NTRVSC
      DOUBLE PRECISION VISCA,PLCOEF,EPSIIA,CCRITERIA
C
C....<shape function>
C
      DOUBLE PRECISION SF(3,4,NUMQPT),WT(NUMQPT)
C
C....<time increment>
C
      INTEGER NTSTEP,ITSTEP
C
      DOUBLE PRECISION DELT
C
C....<forcing vector (=unknown vector) and previous unknown>
C
      DOUBLE PRECISION FORCE(MXEQN),VPREV(MXEQN),
     .                 CONVERGE
C
C....<total shear rate at each node: post processing purpose>
C
      DOUBLE PRECISION TNDSRT(MXNOD),TELSRT(MXNOD)
C
C....<dummy variable>
C
      INTEGER I,K
C
C....<initialization>
C
      CALL INIT (IELNOD,XLAYBD,YLAYBD,XCORD,YCORD,
     .           NADJEL,IADJEL,IEQNOD,IEQELE,
     .           NPBC,UX,UY,BCLTS,
     .           SF,WT,VPREV)
C
C....<read input file>
C
      CALL READIN (XH,YH,NX,NY,
     .             IBCNUM,BCLTS,
     .             DELT,NTSTEP,
     .             VISCA,PLCOEF,EPSIIA,CCRITERIA,NTRVSC)
C
      NUMELE=NX*NY
      PRINT*,'NUMBER OF ELEMENTS = ',NUMELE
      IF (NUMELE.GT.MXELE) THEN
         PRINT*,'NUMBER OF ELEMENTS EXCEEDS MAXIMUM VALUE ALLOWED'
         PRINT*,'PROGRAM STOPPED'
         STOP
      ENDIF
C
      NUMNOD=(NX+1)*(NY+1)
      PRINT*,'NUMBER OF TOTAL NODES = ',NUMNOD
      IF (NUMNOD.GT.MXNOD) THEN
         PRINT*,'NUMBER OF NODES EXCEEDS MAXIMUM VALUE ALLOWED'
         STOP
      ENDIF
C
      NUMEQN=2*NUMNOD+NUMELE
C
      PRINT*,'NUMBER OF TOTAL UNKNOWNS = ',NUMEQN
      IF (NUMEQN.GT.MXEQN) THEN
         PRINT*,'NUMBER OF UNKNOWNS EXCEEDS MAXIMUM VALUE ALLOWED'
         PRINT*,'PROGRAM STOPPED'
         STOP
      ENDIF
C
C....<generate mesh for fluid domain>
C
      CALL MSHFLD (XH,YH,NX,NY,NUMELE,
     .             XLAYBD,YLAYBD,
     .             IELNOD,
     .             XCORD,YCORD,
     .             NADJEL,IADJEL)
C
C....<specify boundary condition>
C
      CALL SPECBC (NX,NY,NUMNOD,
     .             XLAYBD,YLAYBD,
     .             XCORD,YCORD,
     .             NADJEL,
     .             IBCNUM,BCLTS,
     .             NPBC,UX,UY)
C
C....<obtain value of shape function at quad. points>
C
      CALL SHAFUN (SF,WT)
C
C....<time integration>
C
      DO ITSTEP=0,NTSTEP
C
         PRINT*,ITSTEP,'-TH TIME STEP'
C
C.......<set equation numbers>
C
         CALL EQNNUM (NUMELE,NUMNOD,NUMEQN,IELNOD,
     .                IEQNOD,IEQELE)
C
C.......<find number of non-zero entries in each row>
C
         CALL FINDRP (NUMELE,NUMNOD,NUMEQN,
     .                IELNOD,NADJEL,IADJEL,
     .                IEQNOD,IEQELE,
     .                NNZROW,IROWPT)
C
         NKGLBL=IROWPT(NUMEQN+1)-1
C
         PRINT*,'TOTAL NUMBER OF NON-ZERO ENTRIES = ',NKGLBL
C
         PRINT*,'CURRENT VALUE OF MAXIMUM ENTIRES = ',MKGLBL
C
         IF (NKGLBL.GT.MKGLBL) THEN
            PRINT*,'NUMBER OF ENTRIES IS LARGER THAN ALLOWED SIZE'
            PRINT*,'PROGRAM STOPPED'
            STOP
         ENDIF
C
         DO ITRVSC=1,NTRVSC
C
            CONVERGE=0d0
            DO I=1,MKGLBL
               SKGLBL(I)=0d0
               ICN(I)=0
            ENDDO
C
            DO I=1,MXEQN
               FORCE(I)=0d0
            ENDDO
C
            CALL SUSFLO (NUMELE,NUMNOD,NUMEQN,
     .                   IEQNOD,IEQELE,
     .                   IELNOD,NADJEL,IADJEL,
     .                   XCORD,YCORD,
     .                   NX,NY,XLAYBD,YLAYBD,
     .                   NPBC,UX,UY,
     .                   IROWPT,ICN,NNZROW,
     .                   NKGLBL,SKGLBL,
     .                   SF,WT,
     .                   VISCA,PLCOEF,EPSIIA,CCRITERIA,
     .                   FORCE,VPREV,CONVERGE)
C
            IF (NTRVSC.GE.2) THEN
               PRINT*,'ERROR NORM = ',CONVERGE
               IF (CONVERGE.LE.CCRITERIA) THEN
                  PRINT*,'CONVERGENCE AT ',ITRVSC,'-TH ITERATION.' 
                  GOTO 800
               ENDIF
            ENDIF
 
         ENDDO
C
800      CONTINUE
C
C.......<evaluate nodal shear rate>
C
         CALL SHRATE (NUMNOD,
     .                IELNOD,NADJEL,IADJEL,IEQNOD,
     .                XCORD,YCORD,
     .                FORCE,TNDSRT,TELSRT)
C
         CALL OUTPUT (ITSTEP,
     .                NUMNOD,NUMELE,
     .                IELNOD,NADJEL,IADJEL,
     .                IEQNOD,IEQELE,
     .                NX,NY,XLAYBD,YLAYBD,
     .                XCORD,YCORD,
     .                IBCNUM,BCLTS,
     .                VISCA,PLCOEF,
     .                FORCE,TNDSRT,TELSRT)
C
      ENDDO
C
C....<close output file>
C
      PRINT*,'----------------------------'
      PRINT*,'HAVE A NICE DAY !! DR. HWANG'
      PRINT*,'----------------------------'
C
      STOP
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
