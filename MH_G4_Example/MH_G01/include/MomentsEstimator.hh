#ifndef MOMENTSESTIMATOR_H
#define MOMENTSESTIMATOR_H

#include "Moments.hh"
#include <G4VSolid.hh>

class MomentsEstimator
{
public:
  static int nsim;        // Monte Carlo points wanted inside each solid
  static long maxTrials;  // most points thrown per solid (0: 20 x nsim)
  static double maxSeconds;  // time limit per solid (env MH_MC_MAX_SECONDS)
  static MomentsEstimator getEstimator(G4VSolid*);

  inline MomentsEstimator(G4VSolid *solid) {f_solid = solid; };
  virtual Moments estimate();

  bool isBooleanSolid();
  
  
protected:
  G4VSolid* f_solid;

	
};

#endif
