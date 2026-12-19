#include "MomentsEstimator.hh"
#include "MultiUnionMomentsEstimator.hh"

#include "Moments.hh"
#include <CLHEP/Random/RandFlat.h>
#include <G4ios.hh>
#include <G4ReflectedSolid.hh>
#include <G4Point3D.hh>
#include <G4Transform3D.hh>
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <chrono>
#include <cstdlib>

using namespace CLHEP;

int MomentsEstimator::nsim = 1000000;
long MomentsEstimator::maxTrials = 0;
double MomentsEstimator::maxSeconds = 60;

// Box to sample.  For a G4ReflectedSolid (a reflected placement, e.g. the
// GDML mirror tests) BoundingLimits() gave a box with no point of the solid
// in it (Geant4 11.4), so every sample missed and cm /= numIn divided by 0.
// Inside() tests direct*p in the constituent solid, so the reflected solid
// is inverse(direct) applied to the constituent: map the constituent's box.
static void samplingBox(G4VSolid* solid, G4ThreeVector& pmin, G4ThreeVector& pmax)
{
  auto* refl = dynamic_cast<G4ReflectedSolid*>(solid);
  if (refl != nullptr) {
    G4ThreeVector cmin, cmax;
    refl->GetConstituentMovedSolid()->BoundingLimits(cmin, cmax);
    G4Transform3D toReflected = refl->GetDirectTransform3D().inverse();
    pmin = G4ThreeVector(DBL_MAX, DBL_MAX, DBL_MAX);
    pmax = G4ThreeVector(-DBL_MAX, -DBL_MAX, -DBL_MAX);
    for (int i = 0; i < 8; i++) {
      G4Point3D corner((i & 1) ? cmax.x() : cmin.x(),
                       (i & 2) ? cmax.y() : cmin.y(),
                       (i & 4) ? cmax.z() : cmin.z());
      G4Point3D q = toReflected * corner;
      pmin.set(std::min(pmin.x(), q.x()), std::min(pmin.y(), q.y()), std::min(pmin.z(), q.z()));
      pmax.set(std::max(pmax.x(), q.x()), std::max(pmax.y(), q.y()), std::max(pmax.z(), q.z()));
    }
    return;
  }
  solid->BoundingLimits(pmin, pmax);
  // never sample an inverted box
  if (pmin.x() > pmax.x()) { double t = pmin.x(); pmin.setX(pmax.x()); pmax.setX(t); }
  if (pmin.y() > pmax.y()) { double t = pmin.y(); pmin.setY(pmax.y()); pmax.setY(t); }
  if (pmin.z() > pmax.z()) { double t = pmin.z(); pmin.setZ(pmax.z()); pmax.setZ(t); }
}

MomentsEstimator MomentsEstimator::getEstimator(G4VSolid *solid) {
  if (solid->GetEntityType() == "G4MultiUnion") {
	return MultiUnionMomentsEstimator(solid);
  }
  else {
	return MomentsEstimator(solid);
  }
}

bool MomentsEstimator::isBooleanSolid()
{
  G4String entityType = f_solid->GetEntityType();

  return entityType == "G4SubtractionSolid" ||
	entityType == "G4IntersectionSolid" ||
	entityType == "G4UnionSolid" ||
	entityType == "G4MultiUnion";
}


Moments MomentsEstimator::estimate()
{
  Moments moments = {
	0,  //vol
	G4ThreeVector(0, 0, 0), // cm
	InertiaMatrix()
  };

  G4ThreeVector pmin;
  G4ThreeVector pmax;
  samplingBox(f_solid, pmin, pmax);

  // Throw points until nsim of them are inside the solid, or maxTrials have
  // been thrown.  A fixed number of throws left solids that fill little of
  // their box (a long thin polycone, an array) with a few 10^4 points inside
  // and centres of mass off by several standard errors.
  long wanted = nsim;
  long cap = maxTrials > 0 ? maxTrials : 20L * nsim;
  if (cap < wanted) cap = wanted;

  // sums of x, y, z and of their squares and products, over points inside
  double sx = 0, sy = 0, sz = 0;
  double sxx = 0, syy = 0, szz = 0, sxy = 0, sxz = 0, syz = 0;

  // Time limit per solid: a large tessellated solid (Target-Unmeshed) is
  // slow to test, and 20 x nsim throws overran the runner's 600 s per file.
  // MH_MC_MAX_SECONDS overrides it; the standard errors show what was reached.
  double seconds = maxSeconds;
  if (const char* env = std::getenv("MH_MC_MAX_SECONDS")) {
	seconds = std::atof(env);
  }
  auto start = std::chrono::steady_clock::now();
  bool outOfTime = false;

  long numIn = 0;
  long trials = 0;
  while (numIn < wanted && trials < cap) {
	if (seconds > 0 && (trials & 0xFFF) == 0 && trials > 0) {
	  std::chrono::duration<double> spent = std::chrono::steady_clock::now() - start;
	  if (spent.count() > seconds) {
		outOfTime = true;
		break;
	  }
	}
	trials++;
	double x = RandFlat::shoot(pmin.x(), pmax.x());
	double y = RandFlat::shoot(pmin.y(), pmax.y());
	double z = RandFlat::shoot(pmin.z(), pmax.z());
	EInside inside = f_solid->Inside(G4ThreeVector(x, y, z));
	if (inside != kOutside) {
	  numIn++;
	  sx += x; sy += y; sz += z;
	  sxx += x*x; syy += y*y; szz += z*z;
	  sxy += x*y; sxz += x*z; syz += y*z;
	}
  }
  moments.hits = numIn;
  moments.trials = trials;

  if (numIn == 0) {
    // no sample inside: report it instead of dividing by zero
    G4cout << "WARNING: no Monte Carlo point inside solid " << f_solid->GetName()
           << " (" << f_solid->GetEntityType() << ") - volume counted as 0" << G4endl;
    moments.cm = 0.5 * (pmin + pmax);
    return moments;
  }

  double n = (double) numIn;
  G4ThreeVector cm(sx/n, sy/n, sz/n);
  // second moments about the centre of mass, per point
  double cxx = sxx/n - cm.x()*cm.x();
  double cyy = syy/n - cm.y()*cm.y();
  double czz = szz/n - cm.z()*cm.z();
  double cxy = sxy/n - cm.x()*cm.y();
  double cxz = sxz/n - cm.x()*cm.z();
  double cyz = syz/n - cm.y()*cm.z();

  moments.cm = cm;
  moments.cmErr = G4ThreeVector(std::sqrt(std::max(cxx, 0.)/n),
                                std::sqrt(std::max(cyy, 0.)/n),
                                std::sqrt(std::max(czz, 0.)/n));

  double boxVolume = (pmax.x() - pmin.x()) * (pmax.y() - pmin.y()) * (pmax.z() - pmin.z());
  double frac = n / (double) trials;
  double MCVolume = boxVolume * frac;
  double MCVolErr = boxVolume * std::sqrt(frac * (1 - frac) / (double) trials);
  if (isBooleanSolid()) {
	moments.Volume = MCVolume;
	moments.volErr = MCVolErr;
  }
  else {
	// Geant4 knows the volume exactly: scale the inertia by it rather than
	// by the Monte Carlo estimate, which only adds noise
	moments.Volume = f_solid->GetCubicVolume();
	moments.volErr = 0;
  }

  // inertia about the centre of mass
  moments.M = InertiaMatrix(cyy + czz, -cxy, -cxz,
							-cxy, cxx + czz, -cyz,
							-cxz, -cyz, cxx + cyy);
  moments.M *= moments.Volume;

  if (numIn < wanted) {
    G4cout << "NOTE: " << f_solid->GetName() << " fills " << 100*frac
           << " % of its box: " << numIn << " Monte Carlo points inside after "
           << trials << " throws"
           << (outOfTime ? " (time limit reached)" : "") << G4endl;
  }

  return moments;
}
