      PROGRAM SAMPLE_STATS_V20
      IMPLICIT NONE
      INTEGER I, N, L0, NL0
      PARAMETER (N = 100000)
      DOUBLE PRECISION TBB, E0, ALPHA1, ALPHA2, EPSB
      DOUBLE PRECISION EPSM1, EPSM2
      DOUBLE PRECISION EPS, S, EPS_FIXED
      DOUBLE PRECISION EPSMIN, EPSMAX
      EXTERNAL SAMPLE_EPS, SAMPLE_S

C     COMMON /INPUT/ conforme SOPHIA 2.0
      COMMON /INPUT/ TBB, E0, ALPHA1, ALPHA2, EPSM1, EPSM2, EPSB, L0

C     Limites locais passados como argumentos a SAMPLE_EPS
      EPSMIN = 0.1D0
      EPSMAX = 1.0D+4

C     --- Parametros fisicos (DEVEM bater com o gerador Julia) ---
      NL0    = 13
      E0     = 1.0D+8      ! GeV
      TBB    = 6000.0D0    ! K
      ALPHA1 = 1.5D0
      ALPHA2 = 2.5D0
      EPSB   = 20.0D0      ! eV (acima do limiar ~0.71 eV)
      EPSM1  = 0.1D0
      EPSM2  = 1.0D+4
      L0     = NL0

      CALL INITIAL(NL0)

C     (A) sample_eps -- blackbody
      TBB = 6000.0D0
      OPEN(UNIT=11, FILE='fortran_eps_bb_misto.txt', STATUS='UNKNOWN')
      DO I = 1, N
        CALL SAMPLE_EPS(EPS, EPSMIN, EPSMAX)
        WRITE(11, '(ES24.16)') EPS
      END DO
      CLOSE(11)

C     (B) sample_eps -- power law (TBB <= 0 seleciona o regime PL)
      TBB = 0.0D0
      OPEN(UNIT=12, FILE='fortran_eps_pl_misto.txt', STATUS='UNKNOWN')
      DO I = 1, N
        CALL SAMPLE_EPS(EPS, EPSMIN, EPSMAX)
        WRITE(12, '(ES24.16)') EPS
      END DO
      CLOSE(12)

C     (C) sample_s -- so rejeicao (smax ~ 8.9 < s0=10)
      EPS_FIXED = 2.0D-8   ! GeV
      OPEN(UNIT=13, FILE='fortran_s_rej_misto.txt', STATUS='UNKNOWN')
      DO I = 1, N
        CALL SAMPLE_S(S, EPS_FIXED)
        WRITE(13, '(ES24.16)') S
      END DO
      CLOSE(13)

C     (D) sample_s -- misto rejeicao+inversao (smax ~ 401 > s0=10)
      EPS_FIXED = 1.0D-6   ! GeV
      OPEN(UNIT=14, FILE='fortran_s_mix_misto.txt', STATUS='UNKNOWN')
      DO I = 1, N
        CALL SAMPLE_S(S, EPS_FIXED)
        WRITE(14, '(ES24.16)') S
      END DO
      CLOSE(14)

      END


! Compile and run from this directory:
! gfortran -ffixed-line-length-none -O2 -fdefault-real-8 -fdefault-double-8 \
!   test_ramo_misto_sample_s.f ../../../../../SOPHIA_F77/eventgen.f \
!   ../../../../../SOPHIA_F77/sampling_fix.f ../../../../../SOPHIA_F77/inpoutput.f \
!   ../../../../../SOPHIA_F77/jetset74dp.f ../../../../../SOPHIA_F77/rndm.f \
!   -o test_ramo_misto
! ./test_ramo_misto