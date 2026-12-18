      ! Programa para calcular a seção de choque de referência
      PROGRAM REFCS
      IMPLICIT NONE
      INTEGER NL0, I, NDIR, J, NX
      INTEGER NUC(2)
      PARAMETER (NX = 400)
      DOUBLE PRECISION X, SIGMA, CROSSECTION, XMIN, XMAX
      EXTERNAL CROSSECTION
      DATA NUC /13, 14/

C     Grade logaritmica de 1e-2 a 1e4 GeV (NX+1 pontos). Mesma formula no Julia.
      XMIN = 1.0D-2
      XMAX = 1.0D4

      DO I = 1, 2
        NL0 = NUC(I)
        CALL INITIAL(NL0)
        DO NDIR = 0, 19
          DO J = 0, NX
            X = XMIN * (XMAX/XMIN)**(DBLE(J)/DBLE(NX))
            SIGMA = CROSSECTION(X, NDIR, NL0)
            WRITE(*,'(I2,1X,I2,1X,ES24.16,1X,ES24.16)') NL0, NDIR, X,
     &                                                  SIGMA
          END DO
        END DO
      END DO
      END


! Compilação com as flags:
! gfortran -ffixed-line-length-none -O0 -fdefault-real-8 -fdefault-double-8 \
!  ref_crossection.f eventgen.f sampling.f inpoutput.f jetset74dp.f rndm.f \
!  -o /tmp/ref_crossection