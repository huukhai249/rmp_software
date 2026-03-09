C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C     subroutine SUSFLO 
C     - main solver routine
C     - first, construct element stiffness matrix
C     - second, global matrix assembly for fluid domain
C     - solve matrix system by using MA41D sparse direct solver.
C     - programmed by W.R. Hwang, 03-01-2005, RMP, GSNU
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
C
      SUBROUTINE SUSFLO (NUMELE,NUMNOD,NUMEQN,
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
      IMPLICIT NONE
C
      INCLUDE 'include.h'
C
C....<multiplication factors for size of IW and DW in MA41D>
C
      INTEGER MLTPLI,MLTPLD
C
      PARAMETER (MLTPLI=3)
      PARAMETER (MLTPLD=9)
C
      INTEGER J2DT1D
C
      INTEGER NUMELE,NUMNOD,NUMEQN,
     .        IEQNOD(MXNOD,2),IEQELE(MXELE),
     .        IELNOD(MXELE,4),NADJEL(MXNOD),IADJEL(MXNOD,4),
     .        NPBC(MXNOD),IROWPT(MXEQN+1),NNZROW(MXEQN),
     .        ICN(MKGLBL),NKGLBL,
     .        NX,NY
C
      DOUBLE PRECISION XCORD(MXNOD),YCORD(MXNOD),
     .                 UX(MXNOD),UY(MXNOD),
     .                 SKGLBL(MKGLBL),
     .                 SF(3,4,NUMQPT),WT(NUMQPT),
     .                 VISCA,PLCOEF,EPSIIA,CCRITERIA,
     .                 FORCE(MXEQN),VPREV(MXEQN),
     .                 CONVERGE,
     .                 XLAYBD(0:MXNX),YLAYBD(0:MXNY)
C
C....<local variables>
C
      INTEGER IEL,INOD,JNOD,IQPT,IEQ,K,ICOUNT,J,NROW,IKG,
     .        NODSEL(4)
C
      DOUBLE PRECISION VISC,
     .                 DETJ,
     .                 DNDX1(4),DNDX2(4),
     .                 SKELEM(3,4,4),SPELEM(2,4)
C
C....<for MA41D routine>
C
      INTEGER IRN(MKGLBL)
C
      INTEGER LIW,LDW,
     .        JOB,IW(MLTPLI*MKGLBL+12*MXEQN+1),
     .        KEEP(50),ICNTL(20),INFO(20)
C
      DOUBLE PRECISION COLSCA(MXEQN),ROWSCA(MXEQN),
     .                 DW(MLTPLD*MKGLBL),
     .                 CNTL(10),RINFO(20)

C
C....<construct global assembled matrix>
C
      DO IEL=1,NUMELE
C
         DO INOD=1,4
            NODSEL(INOD)=IELNOD(IEL,INOD)
         ENDDO
C
C.......<initialize element stiffness matrix>
C
         DO INOD=1,4
            DO JNOD=1,4
               DO K=1,3
                  SKELEM(K,INOD,JNOD)=0d0
               ENDDO
            ENDDO
C
            DO K=1,2
               SPELEM(K,INOD)=0d0
            ENDDO
         ENDDO
C
         DO IQPT=1,NUMQPT
C
C..........<obtain determinant of jacobian matrix and spatial
C.......... derivatives of shape function w.r.t. global coordinate>
C
            CALL SFDER (IQPT,IEL,NODSEL,
     .                  SF,XCORD,YCORD,
     .                  DETJ,DNDX1,DNDX2)
C
C..........<update value of viscosity in element>     
C
            CALL UPDVSC (IEQNOD,NODSEL,
     .                   DNDX1,DNDX2,
     .                   VPREV,
     .                   VISCA,PLCOEF,EPSIIA,
     .                   VISC)
C
C..........<construct component of element stiffness matrix for fluid>
C
            CALL STIFFM (IQPT,WT,
     .                   DETJ,VISC,
     .                   DNDX1,DNDX2,
     .                   SKELEM,SPELEM)
C
         ENDDO
C
C.......<assemble fluid part of the global stiffness matrix>
C
         CALL ASBFLD (IEL,NODSEL,
     .                IEQNOD,IEQELE,
     .                SKELEM,SPELEM,
     .                IROWPT,ICN,SKGLBL)
C
      ENDDO
C
C....<to assign one element pressure in case of all
C.... Dirichlet B.C.>
C
      NROW=IEQELE(1)
      IKG=J2DT1D(NROW,NROW,IROWPT,ICN)
      ICN(IKG)=NROW
      SKGLBL(IKG)=0d0
C
C....<applying boundary condition for global matrix equation>
C
      CALL BCOND (NUMNOD,NUMELE,NUMEQN,
     .            IEQNOD,IEQELE,
     .            NPBC,UX,UY,
     .            IROWPT,ICN,
     .            SKGLBL,FORCE)
C
C....<normalize global matrix equation>
C
      CALL NRMLIZ (NUMEQN,IROWPT,
     .             SKGLBL,FORCE)
C
C....<construct row index for HSL MA41 in COO format>
C
      ICOUNT=0
      DO IEQ=1,NUMEQN
         DO J=1,NNZROW(IEQ)
            ICOUNT=ICOUNT+1
            IRN(ICOUNT)=IEQ
         ENDDO
      ENDDO
C
      IF (ICOUNT.NE.NKGLBL) THEN
         PRINT*,'ERROR IN CONSTRUCTING ROW INDEX IN COO FORMAT'
         PRINT*,'PROGRAM STOPPED'
         STOP
      ENDIF
C
C
C....<store array length>
C
      LIW=MLTPLI*MKGLBL+12*MXEQN+1
      LDW=MLTPLD*MKGLBL
C
C....<initialize control variable of MA41>
C
      CALL MA41ID(CNTL,ICNTL,KEEP)
C
C....<analyze sparsity pattern, factorize and solve>
C
      JOB=6
C
C....<iterative refinement>
C
      ICNTL(10)=15
      ICNTL(11)=1
C
      CALL MA41AD(JOB,NUMEQN,1,NKGLBL,
     .            IRN,ICN,SKGLBL,FORCE,NUMEQN,
     .            COLSCA,ROWSCA,KEEP,
     .            IW,LIW,DW,LDW,
     .            CNTL,ICNTL,INFO,RINFO)
C
      PRINT*,'----------MA41D RESULT SUMMARY------------'
      PRINT*,'BACKWARD ERROR (1): ',RINFO(7)
      PRINT*,'BACKWARD ERROR (2): ',RINFO(8)
      PRINT*,'FORWARD ERROR     : ',RINFO(9)
      PRINT*,'------------------------------------------'
C
      IF (INFO(1).LT.0) THEN
         PRINT*,'ERROR IN MA41D: INFO(1)= ',INFO(1)
         PRINT*,'PROGRAM STOPPED'
         STOP
      ENDIF
C
C....<convergence check>      
C
      CALL CKNORM (NUMEQN,NUMNOD,
     .             IEQNOD,
     .             VPREV,FORCE,
     .             CONVERGE)
C
C....<saving the present value>
C
      DO IEQ=1,NUMEQN
         VPREV(IEQ)=FORCE(IEQ)
      ENDDO
C
      RETURN
      END
C
C23456CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC012
