      PROGRAM SAMPLE_S_TRANSITION
      IMPLICIT NONE
      INTEGER I, N, L0, NL0, K, IUNIT, ISUMMARY, NTARGETS
      PARAMETER (N = 100000, NTARGETS = 8)
      DOUBLE PRECISION TBB, E0, ALPHA1, ALPHA2, EPSB
      DOUBLE PRECISION EPSM1, EPSM2
      DOUBLE PRECISION S, EPS_FIXED, SMAX_ACTUAL
      DOUBLE PRECISION XMP, PP, SMAX_TARGET(NTARGETS)
      DOUBLE PRECISION AM(49), AM2(49)
      CHARACTER*32 FNAME
      EXTERNAL SAMPLE_S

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

C     Constantes para inverter s_max -> eps_fixed
!      XMP = 0.938D0
      XMP = AM(L0)
      PP  = SQRT(E0*E0 - XMP*XMP)

      SMAX_TARGET(1) =   9.0D0
      SMAX_TARGET(2) =   9.9999D0
      SMAX_TARGET(3) =  10.0D0
      SMAX_TARGET(4) =  10.0001D0
      SMAX_TARGET(5) =  11.0D0
      SMAX_TARGET(6) =  20.0D0
      SMAX_TARGET(7) = 100.0D0
      SMAX_TARGET(8) = 400.0D0

      ISUMMARY = 20
      OPEN(UNIT=ISUMMARY, FILE='transition_summary.txt',
     &     STATUS='REPLACE')

      DO K = 1, NTARGETS
        EPS_FIXED = (SMAX_TARGET(K) - XMP*XMP) /
     &              (2.0D0 * (E0 + PP))
        SMAX_ACTUAL = MAX(1.1646D0, XMP*XMP +
     &                    2.0D0*EPS_FIXED*(E0+PP))

        WRITE(FNAME, '(A,I1,A)') 'fortran_s_case', K, '.txt'
        IUNIT = 10 + K
        OPEN(UNIT=IUNIT, FILE=TRIM(FNAME), STATUS='REPLACE')

        WRITE(ISUMMARY,'(A,I1,A,ES14.6,A,ES14.6,A,ES14.6)') 'CASE ', K,
     &        ' target=', SMAX_TARGET(K), ' actual=', SMAX_ACTUAL,
     &        ' eps_fixed=', EPS_FIXED

        DO I = 1, N
          CALL SAMPLE_S(S, EPS_FIXED)
          WRITE(IUNIT, '(ES24.16)') S
        END DO
        CLOSE(IUNIT)
      END DO
      CLOSE(ISUMMARY)

      END

! gfortran -ffixed-line-length-none -O2 -fdefault-real-8 -fdefault-double-8 \
!  test_transition_sample_s.f eventgen.f sampling_fix.f inpoutput.f \
!  jetset74dp.f rndm.f -o test_transition_sample_s
!./test_transition_sample_s