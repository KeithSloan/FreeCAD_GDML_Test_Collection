#ifndef MOMENTS_H
#define MOMENTS_H

#include "InertiaMatrix.hh"
#include "G4ThreeVector.hh"

struct Moments {
  double Volume;
  G4ThreeVector cm;
  InertiaMatrix M;  // inertia matrix about the center of mass
  // Monte Carlo statistics: standard error of each cm coordinate, standard
  // error of the volume (0 when Geant4 gives it exactly), points inside and
  // points thrown.  hits < 0: not estimated by Monte Carlo.
  G4ThreeVector cmErr = G4ThreeVector(0, 0, 0);
  double volErr = 0;
  long hits = -1;
  long trials = 0;

  InertiaMatrix inertiaAboutOrigin();
};


#endif
