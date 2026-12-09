      subroutine readlbl(IUOR)
!
      include "impnone.cdk90"
      INTEGER IUOR
!
!AUTEUR   - C. THIBEAULT  AVR 91
!LANGAGE  - FORTRAN
!
      include "oalib.cdk90"
!
!ARGUMENTS-
!    E    - IUOR - NO. D'UNITE FICHIER OBS/RES
!
!MODULES  -
            EXTERNAL CHECDA,READDA,WRITDA
!*
!---------------------------------------------------------------------
!
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
      INTEGER IT
!
!_____LIRE LE LABEL
!
      CALL READDA(IUOR,LABEL,1,1)
      CALL CHECDA(IUOR)
      WRITE(CETIKET,'(A4,A4,A4)') ETIKET(1),ETIKET(2),ETIKET(3)
      WRITE(CGRTMIN,'(A1)') GRTMIN
!
      DO 30 IT=1,NITANL
        WRITE(CITANL(IT),'(A4)') ITANL(IT)
   30 CONTINUE
!
      DO 40 IT=1,NITRES
        WRITE(CITRES(IT),'(A4)') ITRES(IT)
   40 CONTINUE
!
      if (CITRES(4) .NE. 'BIAS') WRITE(6,NML=LSTLAB)
      WRITE(6,600) CETIKET,CGRTMIN
      WRITE(6,601) (CITANL(IT),IT=1,NITANL)
      WRITE(6,602) (CITRES(IT),IT=1,NITRES)
!
  600 FORMAT(1X,'CETIKET ',A12,2X,'CGRTMIN ',A1)
  601 FORMAT(1X,'CITANL ',5(A4,1X))
  602 FORMAT(1X,'CITRES ',5(A4,1X))
      RETURN
      END
