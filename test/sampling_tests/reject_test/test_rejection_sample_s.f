      PROGRAM TEST_REJEICAO_SAMPLE_S
      IMPLICIT NONE
      INTEGER I, N, L0, NL0, K, IUNIT, ISUMMARY, NEPS, J, NGRID
      PARAMETER (N = 100000, NEPS = 6, NGRID = 2000)
      DOUBLE PRECISION TBB, E0, ALPHA1, ALPHA2, EPSB
      DOUBLE PRECISION EPSM1, EPSM2
      DOUBLE PRECISION S, EPS_ARR(NEPS), SMAX_ACT
      DOUBLE PRECISION XMP, PP, SMIN, SGRID, VAL, FMAX
      DOUBLE PRECISION AM(49), AM2(49)
      DOUBLE PRECISION FUNCTS, MAX_F_SAMPLED
      DOUBLE PRECISION SMIN_CHK, SMAX_CHK
      INTEGER OUT_OF_BOUNDS, ABOVE_PMAX
      CHARACTER*32 FNAME
      EXTERNAL SAMPLE_S, FUNCTS

      COMMON /INPUT/ TBB, E0, ALPHA1, ALPHA2, EPSM1, EPSM2, EPSB, L0
      COMMON /S_MASS1/ AM, AM2

      NL0    = 13
      E0     = 1.0D+8
      TBB    = 6000.0D0
      ALPHA1 = 1.5D0
      ALPHA2 = 2.5D0
      EPSB   = 20.0D0
      EPSM1  = 0.1D0
      EPSM2  = 1.0D+4
      L0     = NL0

      CALL INITIAL(NL0)

      XMP  = AM(L0)
      PP   = SQRT(E0*E0 - XMP*XMP)
      SMIN = 1.1646D0

C     Casos: 1) degenerado (smax<=smin), 2..6) intervalos crescentes ate o limiar
      EPS_ARR(1) = 1.0D-11      ! degenerado -> smax = smin
      EPS_ARR(2) = 8.0D-10      ! smax ~ 1.2
      EPS_ARR(3) = 2.8D-9       ! smax ~ 2
      EPS_ARR(4) = 1.03D-8      ! smax ~ 5
      EPS_ARR(5) = 2.03D-8      ! smax ~ 9
      EPS_ARR(6) = 2.28D-8      ! smax = 10 (limiar)

      ISUMMARY = 20
      OPEN(UNIT=ISUMMARY, FILE='fortran_rej_summary.txt',
     &     STATUS='REPLACE')
      WRITE(ISUMMARY,'(A)') '# K eps_fixed smax_actual fmax_grid '//
     &  'N out_of_bounds above_pmax max_f_sampled'
      WRITE(ISUMMARY,'(A)') '#---'

      DO K = 1, NEPS
        SMAX_ACT = MAX(SMIN, XMP*XMP + 2.0D0*EPS_ARR(K)*(E0+PP))

C       Grid scan para max(FUNCTS) em [SMIN, SMAX_ACT]
        FMAX = 0.0D0
        DO J = 1, NGRID
          SGRID = SMIN + DBLE(J-1)/DBLE(NGRID-1) * (SMAX_ACT-SMIN)
          VAL   = FUNCTS(SGRID)
          IF (VAL .GT. FMAX) FMAX = VAL
        END DO

        WRITE(FNAME,'(A,I1,A)') 'fortran_rej_case', K, '.txt'
        IUNIT = 10 + K
        OPEN(UNIT=IUNIT, FILE=TRIM(FNAME), STATUS='REPLACE')

C       Tolerancia de checagem (degenerado retorna smin + U*1e-6)
        IF (SMAX_ACT - SMIN .LE. 1.0D-8) THEN
          SMIN_CHK = SMIN - 1.0D-9
          SMAX_CHK = SMIN + 1.0D-5
        ELSE
          SMIN_CHK = SMIN - 1.0D-9
          SMAX_CHK = SMAX_ACT + 1.0D-9
        END IF

        OUT_OF_BOUNDS = 0
        ABOVE_PMAX    = 0
        MAX_F_SAMPLED = 0.0D0

        DO I = 1, N
          CALL SAMPLE_S(S, EPS_ARR(K))
          WRITE(IUNIT,'(ES24.16)') S
          IF (S .LT. SMIN_CHK .OR. S .GT. SMAX_CHK)
     &      OUT_OF_BOUNDS = OUT_OF_BOUNDS + 1
          VAL = FUNCTS(S)
          IF (VAL .GT. 1300.0D0) ABOVE_PMAX = ABOVE_PMAX + 1
          IF (VAL .GT. MAX_F_SAMPLED) MAX_F_SAMPLED = VAL
        END DO
        CLOSE(IUNIT)

        WRITE(ISUMMARY,
     &   '(I3,1X,ES14.6,1X,ES14.6,1X,ES14.6,1X,I8,1X,I6,1X,I6,1X,ES14.6)')
     &    K, EPS_ARR(K), SMAX_ACT, FMAX, N,
     &    OUT_OF_BOUNDS, ABOVE_PMAX, MAX_F_SAMPLED
      END DO
      CLOSE(ISUMMARY)
      END

!gfortran -ffixed-line-length-none -O2 -fdefault-real-8 -fdefault-double-8 \
!  test_rejection_sample_s.f eventgen.f sampling_fix.f inpoutput.f \
!  jetset74dp.f rndm.f -o test_rejection_sample_s
!./test_rejection_sample_s