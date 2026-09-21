      subroutine gensup(ICOORD,CLUS,MAXLEV,QLIST,SUPOBS,LATI,LONG,TEMPS,                &
                        SUPERR,SUPCOO,LEV1,LEV2,NCLS,NUMUSED,COMPAT,                    &
                        AGRMNTS,QCOPY,OBSERR,ITEMS,ANTIME,CMOT3)
      include "impnone.cdk90"
      INTEGER ANTIME,ITEMS,LATI,LONG,MAXLEV,NCLS,NUMUSED,TEMPS
      INTEGER ICOORD(3,NCLS), SUPCOO(3), LEV1(NCLS), LEV2(NCLS)
      LOGICAL QLIST(NCLS),QCOPY(NCLS),QGO
      REAL    CLUS(MAXLEV,2*ITEMS+2,NCLS)
      REAL    SUPOBS(MAXLEV,2*ITEMS+2),SUPERR(MAXLEV,ITEMS)
      CHARACTER *9 CMOT3(NCLS)
!
!AUTHOR    - B. BRASNETT  MAY 87
!
!REVISION 001  - B. BRASNETT  SEPT. 88 TEST ALL OBSERVATION ERRORS
!                TO INSURE THAT THE ERRORS USED ARE ALL NON-ZERO
!
!REVISION 002 - B.BRASNETT DEC 88
!               LIMITER L'ERREUR D'OBSERVATION D'UN SUPEROB
!               A OBSERR/MIN(N,3)
!
!LANGUAGE  - FORTRAN
!
      include "oalib.cdk90"
!ARGUMENTS
!    I    - ICOORD - CHAMP QUI CONTIENT LA LATITUDE*100, LA
!                    LONGITUDE*100 ET L'HEURE DES OBSERVATION FAISANT
!                    PARTIE DU CLUSTER
!    I    - CLUS   - RAPPORTS DECODES FAISANT PARTIE DU MEME CLUSTER
!    I    - MAXLEV - NOMBRE MAXIMUM DE NIVEAUX DANS UN CLUSTER
!   I/O   - QLIST  - CHAMP LOGIQUE CORRESPONDANT A CHAQUE RAPPORT DU
!                   CLUSTER:TRUE, RAPPORT A ETE UTILISE DANS LA SUPEROB
!                           FALSE, N'A PAS ETE UTILISE DANS LA SUPEROB
!    O    - SUPOBS - OBSERVATIONS AND RESIDUES GENEREES A PARTIR DES
!                    RAPPORTS DU CLUSTER
!    O    - TEMPS  - TIME OF SUPEROB (HHHHHHMM - A SIX DIGIT NUMBER
!                    OF HOURS SINCE JAN 1, 1950 FOLLOWED BY A TWO
!                    DIGIT NUMBER OF MINUTES)
!    O    - SUPERR - ERREUR D'OBSERVATION POUR LA SUPEROBSERVATION
!    I    - LEV1   - NIVEAU DE DEPART DE CHAQUE RAPPORT
!    I    - LEV2   - NIVEAU D'ARRIVEE DE CHAQUE RAPPORT
!    O    - SUPCOO - CHAMP QUI CONTIENDRA LA LATITUDE*10000, LA
!                    LONGITUDE*10000 ET L'HEURE DE LA SUPEROBSERVATION
!    I    - NCLS   - NOMBRE DE RAPPORTS DANS UN CLUSTER
!    O    - NUMUSED- NOMBRE DE RAPPORTS FAISANT PARTIE D'UNE SUPEROB
!    I    - COMPAT - CHAMP LOGIQUE (TRAVAIL)
!   I/O   - AGRMNTS- CHAMP TRAVAIL A L'ENTREE,
!                    LES INDICES DES OBSERVATIONS UTILISEE A LA SORTIE
!    I    - QCOPY  - CHAMP LOGIQUE (TRAVAIL)
!    I    - OBSERR - ERREUR D'OBSERVATION
!    I    - ITEMS  - NOMBRE MAXIMAL D'ITEMS
!
!    I    - ANTIME - HEURE D'ANALYSE
!NOTE     - OBSERVATIONS HAVING MORE THAN 1 LEVEL ARE COMBINED
!           ONLY IF THEY AGREE AT ALL LEVELS.
!
!*
!-----------------------------------------------------------------------
!
      INTEGER LEV, I, J, MOST, SLAT, SLONG, ISAV, DECIMAL, HOURS,MINUTES
      INTEGER IT, UNIQUE
      LOGICAL COMPAT(NCLS,NCLS)
      REAL    OBSERR(MAXLEV,5,NCLS), CUTOFF(5)
      REAL    TOL,BUDTOL
      INTEGER AGRMNTS(NCLS)
      INTEGER TIME, FIRST
      DATA TOL, BUDTOL /2.2, 1.0/
!
!
!  THE ITEMS TO BE COMBINED ARE:
!     (1) U WIND COMPONENT
!     (2) V WIND COMPONENT
!     (3) HEIGHT
!     (4) TEMPERATURE
!     (5) DEW POINT DEPRESSION
!
!
!  INITIALIZE QLIST.
!
      DO I=1,NCLS
        QCOPY(I) = QLIST(I)
        QLIST(I) = .FALSE.
      end DO
!
!  INITIALIZE COMPAT. START WITH THE ASSUMPTION THAT
!  EVERY OBSERVATION IS CONSISTENT WITH EVERY OTHER OBSERVATION.
!
      DO I=1, NCLS
        DO J=1, NCLS
          COMPAT(I,J) = .TRUE.
          IF (QCOPY(I) .OR. QCOPY(J)) COMPAT(I,J) = .FALSE.
        end DO
      end DO
!
!  IF TWO OBSERVATIONS DO NOT AGREE, SET COMPAT TO FALSE
!
      DO I=1, NCLS
        DO J=1, NCLS
          DO LEV=LEV1(I), LEV2(I)
            IF (ABS(CLUS(LEV1(I),1,I)-CLUS(LEV1(J),1,J)) .GT. TOL .OR.                  &
                LEV1(I) .NE. LEV1(J)) THEN
              COMPAT(I,J) = .FALSE.
            ELSE
              DO IT=1,ITEMS
                CUTOFF(IT) =(OBSERR(LEV,IT,I)+OBSERR(LEV,IT,J))*BUDTOL
              end DO
              DO IT=1,ITEMS
                IF ((CLUS(LEV,IT+6,I) - CLUS(LEV,IT+6,J))**2 .GT.                       &
                    CUTOFF(IT))  COMPAT(I,J) = .FALSE.
              end DO
            ENDIF
          end DO
        end DO
      end DO
!
      DO I=1,NCLS
        AGRMNTS(I) = 0
      end DO
!
!  FOR EACH REPORT BEING CONSIDERED, COUNT THE
!  NUMBER OF REPORTS WITH WHICH IT IS IN AGREEMENT.
!
      DO I=1, NCLS
        DO J=1, NCLS
          IF (COMPAT(I,J)) AGRMNTS(I) = AGRMNTS(I) + 1
        end DO
      end DO
!
!  FIND THE REPORT WHICH AGREES WITH THE MOST OTHER REPORTS
!
      MOST = 1
      DO I=1, NCLS
        IF (AGRMNTS(I) .GT. MOST) THEN
          MOST = AGRMNTS(I)
          ISAV = I
        ENDIF
      end DO
!
!  QLIST MUST CONTAIN .TRUE. FOR THOSE OBSERVATIONS
!  USED IN THIS SUPEROBSERVATION
!
      IF (MOST .GT. 1) THEN
        NUMUSED = NUMUSED +MOST
        DO I=1, NCLS
          IF (COMPAT(I, ISAV)) THEN
            QLIST(I) = .TRUE.
          ENDIF
        end DO
      ENDIF
!
!  PROCEED TO THE AVERAGING STEP IF THERE ARE COMPATIBLE OBSERVATIONS.
!
      IF (MOST .GT. 1) THEN
        J = 1
        DO I=1,NCLS
          IF (QLIST(I)) THEN
            AGRMNTS(J) = I
            J = J + 1
          ENDIF
        end DO
!
!  CHECK FOR DUPLICATE IDENTIFIERS IN THE CLUSTER. DUPLICATES ARE
!  NOT INDEPENDENT INFORMATION.  COUNT THE NUMBER OF INDEPENDENT
!  DATA WITH THE VARIABLE UNIQUE
!
        UNIQUE = MOST
        DO J=1,MOST-1
          DO I=J+1,MOST
            IF (CMOT3(AGRMNTS(J)) .EQ. CMOT3(AGRMNTS(I))) THEN
              UNIQUE = UNIQUE - 1
            ENDIF
          end DO
        end DO
        DO LEV=LEV1(AGRMNTS(1)), LEV2(AGRMNTS(1))
          SUPOBS(LEV,1) = CLUS(LEV,1,AGRMNTS(1))
          SUPOBS(LEV,12)= CLUS(LEV,12,AGRMNTS(1))
          DO IT=1,ITEMS
            SUPOBS(LEV,IT+1) = 0.
            SUPOBS(LEV,IT+6) = 0.
            SUPERR(LEV,IT) = 0.
            QGO = .TRUE.
            DO J=1, MOST
              IF (OBSERR(LEV,IT,AGRMNTS(J)) .LT. 1.E-9) QGO = .FALSE.
            end DO
            IF (QGO) THEN
              DO J=1, MOST
                SUPERR(LEV,IT) = SUPERR(LEV,IT) +                                       &
                                  1./OBSERR(LEV,IT,AGRMNTS(J))
                SUPOBS(LEV,IT+1) = SUPOBS(LEV,IT+1) +                                   &
                    CLUS(LEV,IT+1,AGRMNTS(J))/OBSERR(LEV,IT,AGRMNTS(J))
                SUPOBS(LEV,IT+6)=SUPOBS(LEV,IT+6) + CLUS(LEV,IT+6,                      &
                              AGRMNTS(J))/OBSERR(LEV,IT,AGRMNTS(J))
              end DO
              SUPERR(LEV,IT) = 1./SUPERR(LEV,IT)
              SUPOBS(LEV,IT+1) = SUPOBS(LEV,IT+1)*SUPERR(LEV,IT)
              SUPOBS(LEV,IT+6) = SUPOBS(LEV,IT+6)*SUPERR(LEV,IT)
!
!  IN ORDER TO AVOID REDUCING THE OBS ERROR DISPORPORTIONATELY
!  TO THE ACCURACY OF DATA TYPE, LIMIT OBS ERROR REDUCTION TO
!  A FACTOR OF 3.
!
              IF (UNIQUE .GT. 3) THEN
                SUPERR(LEV,IT) = 0.
                DO J=1,MOST
                  SUPERR(LEV,IT) = SUPERR(LEV,IT) +                                     &
                                   OBSERR(LEV,IT,AGRMNTS(J))
                end DO
                SUPERR(LEV,IT) = SUPERR(LEV,IT)/(3.*MOST)
              ENDIF
              IF (UNIQUE .LT. 1) UNIQUE = 1
              IF (UNIQUE .LE. 2 .AND. UNIQUE .NE. MOST) THEN
                SUPERR(LEV,IT) = 0.
                DO J=1,MOST
                  SUPERR(LEV,IT) = SUPERR(LEV,IT) +                                     &
                                   OBSERR(LEV,IT,AGRMNTS(J))
                end DO
                SUPERR(LEV,IT) = SUPERR(LEV,IT)/                                        &
                                 FLOAT(MOST*UNIQUE)
              ENDIF
            ELSE
              SUPOBS(LEV,IT+1) = -5000.0
              SUPOBS(LEV,IT+6) = -5000.0
            ENDIF
          end DO
        end DO
!
!  NEXT STEP: COMPUTE THE LAT, LONG AND TIME OF THE SUPER OBSERVATION
!
        FIRST = ICOORD(2,AGRMNTS(1))
        SLAT = 0
        SLONG = 0
        TIME = 0
        DO I=1,NCLS
          IF (QLIST(I)) THEN
            SLAT = SLAT + ICOORD(1,I)
            SLONG = SLONG + ICOORD(2,I)
            IF (ICOORD(2,I) .GT. FIRST+3000) SLONG = SLONG - 36000
            IF (ICOORD(2,I) .LT. FIRST-3000) SLONG = SLONG + 36000
            HOURS = (ICOORD(3,I)/100)*100
            DECIMAL = NINT(100.*(FLOAT(ICOORD(3,I) - HOURS)/60.))
            TIME = TIME + HOURS + DECIMAL
          ENDIF
        end DO
!
      LATI = NINT( FLOAT(SLAT)/FLOAT(MOST) + 0.05 )
      LONG = NINT( FLOAT(SLONG)/FLOAT(MOST) + 0.05 )
      IF (LONG .LT. 0) LONG = LONG + 36000
      IF (LONG .GE. 36000) LONG = LONG - 36000
      TEMPS = TIME/MOST
!
      SUPCOO(1) = LATI
      SUPCOO(2) = LONG
      HOURS = (TEMPS/100)*100
      MINUTES = NINT(60.*(0.01*(FLOAT(TEMPS - HOURS))))
      SUPCOO(3) = HOURS + MINUTES
      TEMPS = SUPCOO(3)
      ENDIF
!
      DO I=1,NCLS
        IF (QCOPY(I)) QLIST(I) = .TRUE.
      end DO
      RETURN
      END
