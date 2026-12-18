      PROGRAM TESTCS
      IMPLICIT NONE
      INTEGER NDIR, NL0
      DOUBLE PRECISION X, SIGMA, CROSSECTION
      EXTERNAL CROSSECTION

      NL0  = 13
      NDIR = 11
      X    = 20.D0

C     Inicializa o modelo (equivalente ao INITIAL do driver original).
C     Nenhuma chamada previa de CROSSECTION com x <= 10.
      CALL INITIAL(NL0)

      SIGMA = CROSSECTION(X, NDIR, NL0)

      WRITE(*,'(A,ES24.16)') 'SIGMA(20,11,13) = ', SIGMA
      END

!gfortran -ffixed-line-length-none -O0 -fdefault-real-8 -fdefault-double-8 \
!   ref_crossection_x_gt_10.f eventgen.f sampling.f inpoutput.f jetset74dp.f rndm.f \
!  -o /home/barone/SOPHIA_F77/ref_crossection_fortran_x_gt_10