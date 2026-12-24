* Copyright (c) 2026 James Cook
* This code was fun for me to write.  I learned the Fortran language in one day, and transcribed this function over night.
* Cheers!
* PS. They want me to make no money off of my code.
* Fortran F90 multinv() using Newton's method.

     FUNCTION MULTINV ( X )
	    REAL MULTINV, X, Y, T, ONE
     INTEGER C, R
     ONE = 1D0
	    Y = ONE / X
     C = 10000
     R = 1
     DO WHILE ( C .GT. R )
       T = Y * X
       Y = Y * (2D0 - T)
       IF ( T .EQ. ONE ) THEN
         GO TO 40
       END IF
       C = C - 1
40   END DO
     MULTINV = Y
     RETURN
	    END
