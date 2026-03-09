C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine FINDRP 
C     - find number of non-zero entries in each row 
C       * NNZROW(K) : # of non-zero entries in each row
C     - for sparse direct solver HSL MA37
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE FINDRP (NUMELE,NUMNOD,NUMEQN,
     .                   IELNOD,NADJEL,IADJEL,
     .                   IEQNOD,IEQELE,
     .                   NNZROW,IROWPT)
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
      INTEGER NUMELE,NUMNOD,NUMEQN,
     .        IELNOD(MXELE,4),NADJEL(MXNOD),IADJEL(MXNOD,4),
     .        IEQNOD(MXNOD,2),IEQELE(MXELE),
     .        NNZROW(MXEQN),IROWPT(MXEQN+1)
C
      INTEGER NROW,INOD,IDOF,IEQ,IEL,JEL
C
C....<first set zeroes for NNZROW and IROWPT>
C
      DO IEQ=1,MXEQN
         NNZROW(IEQ)=0
         IROWPT(IEQ)=0
      ENDDO
      IROWPT(MXEQN+1)=0
C
C....<1. row equations associated with velocity node>
C
      DO INOD=1,NUMNOD
C
         DO IDOF=1,2
C
            NROW=IEQNOD(INOD,IDOF)
C
C. ........<for velocity and pressure in surrounding element>
C
            IF (NADJEL(INOD).EQ.1) THEN
C
C.............<for velocity nodes: 8=2*4>
C
               NNZROW(NROW)=NNZROW(NROW)+8
C
C.............<for element pressure>
C
               NNZROW(NROW)=NNZROW(NROW)+1
C
            ELSE IF (NADJEL(INOD).EQ.2) THEN
C
               NNZROW(NROW)=NNZROW(NROW)+12
               NNZROW(NROW)=NNZROW(NROW)+2
C
            ELSE IF (NADJEL(INOD).EQ.3) THEN
C
               NNZROW(NROW)=NNZROW(NROW)+16
               NNZROW(NROW)=NNZROW(NROW)+3
C
               PRINT*,'*****************************************'
               PRINT*,'NADJEL OF 3 IS NOT POSSIBLE IN THIS CODE '
               PRINT*,'BECAUSE THEY ALWAYS USE SQUARE MESHES.   '
               PRINT*,'MAKE SURE THAT YOU MADE PROPER FLUID MESH'
               PRINT*,'NOW PROGRAM WILL BE STOPPED.             '
               PRINT*,'CHECK YOUR MESH FIRST !!!                '
               PRINT*,'*****************************************'
C
               STOP
C
            ELSE IF (NADJEL(INOD).EQ.4) THEN
C
               NNZROW(NROW)=NNZROW(NROW)+18
               NNZROW(NROW)=NNZROW(NROW)+4
C
            ELSE
               PRINT*,'NUMBER OF SUUROUNDING ELEMENT FOUND = ',
     .                NADJEL(INOD),' WHICH IS IMPROPER.'
               PRINT*,'PROGRAM STOPPED'
               STOP
            ENDIF
C
         ENDDO
C
      ENDDO
C
C....<2. row equations associated element pressure>
C
      DO IEL=1,NUMELE
C
         NROW=IEQELE(IEL)
C
C.......<number of non-zero entries is always 8 in Q1-P0 element>
C
         NNZROW(NROW)=8
C
         IF (IEL.EQ.1) THEN
C
C.......<to specify pressure in case of all Dirichlet B.C.>
C
            NNZROW(NROW)=NNZROW(NROW)+1
C
         ENDIF
C
      ENDDO
C
C....<construct row pointer in CRS format>
C
      IROWPT(1)=1     
C
      DO IEQ=1,NUMEQN
C
         IROWPT(IEQ+1)=NNZROW(IEQ)+IROWPT(IEQ)
C
         IF (NNZROW(IEQ).EQ.0) THEN
            PRINT*,'FIND EMPTY ROW: ROW NUMBER = ',IEQ
            PRINT*,'PROGRAM STOPPED'
            STOP
         ENDIF
C
      ENDDO
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
