      PROGRAM TESTCS2
      IMPLICIT NONE
      DOUBLE PRECISION S1, S2, S3, CROSSECTION
      EXTERNAL CROSSECTION

      CALL INITIAL(13)
      S1 = CROSSECTION(20.D0, 11, 13)
      S2 = CROSSECTION(10.D0, 11, 13)
      S3 = CROSSECTION(20.D0, 11, 13)
      WRITE(*,'(A,ES24.16)') 'x=20 (inicial) = ', S1
      WRITE(*,'(A,ES24.16)') 'x=10           = ', S2
      WRITE(*,'(A,ES24.16)') 'x=20 (depois)  = ', S3
      END

!gfortran -ffixed-line-length-none -O0 -fdefault-real-8 -fdefault-double-8 \
!  test_single.f eventgen.f sampling.f inpoutput.f jetset74dp.f rndm.f \
!  -o /tmp/test_single