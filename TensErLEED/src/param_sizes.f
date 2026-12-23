C  The array sizes of ref-calc, from the dimension file PARAM, as a module
C  for the free-form driver: PARAM is fixed-form source and can only be
C  included from fixed-form source.

      MODULE param_sizes
      IMPLICIT NONE

      INTEGER MIDEG,MNL1,MNL2,MNL,MKNBS,MKNT,MNPUN,MNT0,MNPSI,MNEL
      INTEGER MLMAX,MNLMO,MNLM,MNSITE,MNLTYPE,MNBRAV,MNSUB,MNSTACK
      INTEGER MLMAX1,MLMMAX,MNBRAV2,MNCOMP,MLMT,MNSUB2,MLMG,MLMN
      INTEGER MLM2N,MLMNI

      INCLUDE "PARAM"

      END MODULE param_sizes
