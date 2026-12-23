      PROGRAM TEST_MIX_SAMPLE_S
      IMPLICIT NONE
      INTEGER I, N, L0, NL0, K, IUNIT, ISUMMARY, NTARGETS, J, NGRID
      PARAMETER (N = 100000, NTARGETS = 5, NGRID = 2000)
      DOUBLE PRECISION TBB, E0, ALPHA1, ALPHA2, EPSB
      DOUBLE PRECISION EPSM1, EPSM2
      DOUBLE PRECISION S, EPS_FIXED, SMAX_TARGET(NTARGETS), SMAX_ACT
      DOUBLE PRECISION XMP, PP, SMIN, S0, SGRID, H1, H2
      DOUBLE PRECISION AM(49), AM2(49)
      DOUBLE PRECISION FUNCTS, I1, I2, PREJ, FREQREJ, ZSCORE
      INTEGER N_BELOW_S0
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
      S0   = 10.0D0

      SMAX_TARGET(1) =  11.0D0
      SMAX_TARGET(2) =  20.0D0
      SMAX_TARGET(3) =  50.0D0
      SMAX_TARGET(4) = 100.0D0
      SMAX_TARGET(5) = 400.0D0

      ISUMMARY = 20
      OPEN(UNIT=ISUMMARY, FILE='fortran_mix_summary.txt',
     &     STATUS='REPLACE')
      WRITE(ISUMMARY,'(A)')
     &  '# K eps_fixed smax I1 I2 P_rej_theory N n_rej freq_rej z_score'
      WRITE(ISUMMARY,'(A)') '#---'

      DO K = 1, NTARGETS
        EPS_FIXED = (SMAX_TARGET(K) - XMP*XMP)/(2.0D0*(E0+PP))
        SMAX_ACT  = XMP*XMP + 2.0D0*EPS_FIXED*(E0+PP)

C       I1 = integral de FUNCTS sobre [smin, s0]  (midpoint, NGRID pontos)
        I1 = 0.0D0
        H1 = (S0 - SMIN) / DBLE(NGRID)
        DO J = 1, NGRID
          SGRID = SMIN + (DBLE(J)-0.5D0)*H1
          I1 = I1 + FUNCTS(SGRID)
        END DO
        I1 = I1 * H1

C       I2 = integral de FUNCTS sobre [s0, smax]
        I2 = 0.0D0
        H2 = (SMAX_ACT - S0) / DBLE(NGRID)
        DO J = 1, NGRID
          SGRID = S0 + (DBLE(J)-0.5D0)*H2
          I2 = I2 + FUNCTS(SGRID)
        END DO
        I2 = I2 * H2

        PREJ = I1 / (I1 + I2)

        WRITE(FNAME,'(A,I1,A)') 'fortran_mix_case', K, '.txt'
        IUNIT = 10 + K
        OPEN(UNIT=IUNIT, FILE=TRIM(FNAME), STATUS='REPLACE')

        N_BELOW_S0 = 0
        DO I = 1, N
          CALL SAMPLE_S(S, EPS_FIXED)
          WRITE(IUNIT,'(ES24.16)') S
          IF (S .LT. S0) N_BELOW_S0 = N_BELOW_S0 + 1
        END DO
        CLOSE(IUNIT)

        FREQREJ = DBLE(N_BELOW_S0) / DBLE(N)
        ZSCORE  = (FREQREJ - PREJ) /
     &            SQRT(PREJ*(1.0D0-PREJ)/DBLE(N))

        WRITE(ISUMMARY,
     &  '(I3,1X,ES14.6,1X,ES14.6,1X,ES14.6,1X,ES14.6,1X,F8.5,1X,'//
     &  'I8,1X,I8,1X,F8.5,1X,F6.2)')
     &    K, EPS_FIXED, SMAX_ACT, I1, I2, PREJ, N,
     &    N_BELOW_S0, FREQREJ, ZSCORE
      END DO
      CLOSE(ISUMMARY)
      END

!gfortran -ffixed-line-length-none -O2 -fdefault-real-8 -fdefault-double-8 \
!  test_mix_sample_s.f eventgen.f sampling_fix.f inpoutput.f \
!  jetset74dp.f rndm.f -o test_mix_sample_s
!./test_mix_sample_s