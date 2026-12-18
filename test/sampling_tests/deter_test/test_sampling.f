      PROGRAM TESTPHOTON
      IMPLICIT NONE
      INTEGER NL0, I, N, L0
      PARAMETER (N = 400)
      DOUBLE PRECISION X, XMIN, XMAX, SMIN, SMAX, S, E
      DOUBLE PRECISION TBB, E0, ALPHA1, ALPHA2, EPSM1, EPSM2, EPSB
      DOUBLE PRECISION PHOTD, PROBINT_PL, FUNCTS
      DOUBLE PRECISION PROB_EPSKT, PROB_EPSPL, VAL
      EXTERNAL PHOTD, PROBINT_PL, FUNCTS, PROB_EPSKT, PROB_EPSPL
      COMMON /INPUT/ TBB, E0, ALPHA1, ALPHA2, EPSM1, EPSM2, EPSB, L0

C     --- inicializacao do nucleo (igual ao driver de referencia) ---
      NL0 = 13
      L0 = NL0
      TBB = 2.725D0
      E0 = 1.0D8
      ALPHA1 = 2.0D0
      ALPHA2 = 2.5D0
      EPSM1 = 1.0D-2
      EPSM2 = 1.0D2
      EPSB = 2.0D1
      CALL INITIAL(NL0)

C     ------------------------------------------------------------------
C     (1) PHOTD(eps, tbb) -> densidade de fotons em eps [eV]
C     ------------------------------------------------------------------
      XMIN = 1.0D-5
      XMAX = 1.0D0
      DO I = 0, N
        X = XMIN * (XMAX/XMIN)**(DBLE(I)/DBLE(N))
        VAL = PHOTD(X, TBB)
        WRITE(*,'(A,3(1X,ES24.16))') 'PHOTD', X, TBB, VAL
      END DO

C     ------------------------------------------------------------------
C     (2) PROBINT_PL(epsi, epsf, p) -> integral de eps^(-p)
C     ------------------------------------------------------------------
      DO I = 0, N
        X = XMIN * (XMAX/XMIN)**(DBLE(I)/DBLE(N))
        VAL = PROBINT_PL(XMIN, X, 2.0D0)
        WRITE(*,'(A,2(1X,ES24.16))') 'PROBINT_PL', X, VAL
      END DO

C     ------------------------------------------------------------------
C     (3) FUNCTS(s) -> (s - mp^2) * sigma_Ngamma, s em GeV^2
C     ------------------------------------------------------------------
      SMIN = 1.1646D0
      SMAX = 1.0D2
      DO I = 0, N
        S = SMIN * (SMAX/SMIN)**(DBLE(I)/DBLE(N))
        VAL = FUNCTS(S)
        WRITE(*,'(A,2(1X,ES24.16))') 'FUNCTS', S, VAL
      END DO

C     ------------------------------------------------------------------
C     (4) PROB_EPSKT(E) e PROB_EPSPL(E) -> grade de energia [eV]
C         Inclui ancoras perto de limiares tipicos:
C           - E ~ m_e/2 = 2.55D-4 GeV  (producao de par)
C           - E ~ m_e   = 5.11D-4 GeV
C           - E ~ 1 GeV, 10 GeV         (transicao cinematica)
C           - E ~ 1e3 GeV               (regime ultra-relativistico)
C         Grade log(1e-4 .. 1e4) + ancoras proximas aos limiares.
C     ------------------------------------------------------------------
      DO I = 0, N
        E = 1.0D-4 * (1.0D4/1.0D-4)**(DBLE(I)/DBLE(N))
        VAL = PROB_EPSKT(E)
        WRITE(*,'(A,2(1X,ES24.16))') 'PROB_EPSKT', E, VAL
        VAL = PROB_EPSPL(E)
        WRITE(*,'(A,2(1X,ES24.16))') 'PROB_EPSPL', E, VAL
      END DO

C     Ancoras explicitas (fora da grade log para nao perder o limiar)
      CALL ANCHOR_EKT(2.55D-4, NL0)
      CALL ANCHOR_EKT(5.11D-4, NL0)
      CALL ANCHOR_EKT(1.00D+00, NL0)
      CALL ANCHOR_EKT(1.00D+01, NL0)
      CALL ANCHOR_EKT(1.00D+03, NL0)
      END

      SUBROUTINE ANCHOR_EKT(E, NL0)
      IMPLICIT NONE
      INTEGER NL0
      DOUBLE PRECISION E, V1, V2
      DOUBLE PRECISION PROB_EPSKT, PROB_EPSPL
      EXTERNAL PROB_EPSKT, PROB_EPSPL
      V1 = PROB_EPSKT(E)
      V2 = PROB_EPSPL(E)
      WRITE(*,'(A,2(1X,ES24.16))') 'PROB_EPSKT', E, V1
      WRITE(*,'(A,2(1X,ES24.16))') 'PROB_EPSPL', E, V2
      END

! From test/sampling_tests/deter_test:
!gfortran -ffixed-line-length-none -O0 -fdefault-real-8 -fdefault-double-8 \
!  test_sampling.f ../../../../SOPHIA_F77/eventgen.f \
!  ../../../../SOPHIA_F77/sampling.f ../../../../SOPHIA_F77/inpoutput.f \
!  ../../../../SOPHIA_F77/jetset74dp.f ../../../../SOPHIA_F77/rndm.f \
!  -o test_sampling