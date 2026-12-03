// Scorer for ForcedDetectionOrbit
//
// Forced detection for a whole SPECT orbit from ONE photon transport. TsForcedDetectionProjection
// scores one view and kills each photon on its surface, so an orbit of N views costs N separate
// transports of the same object. This scorer keeps N virtual scoring planes, one per view, and
// lets the photon continue: each view is scored at the photon's FIRST crossing of that view's
// plane, exactly as the single-view scorer would have scored it, and that view is then closed for
// the rest of the track.
//
// WHY THIS IS UNBIASED, view by view. The planes are virtual: nothing in the transport sees them,
// so a photon's history up to its first crossing of plane k has the same law here as in the
// single-view deck for view k, where the same photon would be killed at that crossing. The
// single-view estimator is a function of the state at that first crossing; this scorer evaluates
// the same function of the same state. Hence E[view k here] = E[view k, single-view deck] for
// every k. What changes is the joint law: views now share histories, so their Monte Carlo errors
// are positively correlated across views (no change to each view's expectation or variance).
// Later crossings of plane k (a photon re-entering the body and coming back) are ignored, because
// the single-view deck would already have killed that photon.
//
// GEOMETRY. No geometry is built per view. The scorer is attached to ONE parallel-world volume,
// a TsCylinder shell around the rotation axis whose inner radius is at most the closest approach
// of any plane, and tests every step taken inside it against the N planes analytically (a step
// inside the hole cannot reach any plane, so the shell sees every crossing). One parallel
// navigator instead of N overlapping surfaces, which a single parallel world could not hold
// anyway: adjacent views' planes intersect.
//
// VIEW CONVENTION (PyTomography, as in the lab's voxel-patient decks): view k at angle b_k has
// its detector along d = (-sin b, -cos b, 0) from the rotation axis (TOPAS z), so b = 0 is
// anterior (detector at -y) and b = 90 deg the patient's right. Pixel column ix runs along
// u = (cos b, -sin b, 0), row iy along +z. ViewRadii are axis-to-collimator-FRONT-FACE distances;
// the scoring plane is the collimator mid-plane at r + CollimatorLength/2, like the single-view
// scorer. DetectorID in the output is the view index (0 .. N-1).
//
// Every other parameter (collimator, pixels, energy model, ListMode, RecordScatterOrder,
// RouletteTransmissionFraction, ScoreEnergyMin/Max) means exactly what it means for
// ForcedDetectionProjection.

#ifndef TsForcedDetectionOrbit_hh
#define TsForcedDetectionOrbit_hh

#include "TsForcedDetectionProjection.hh"
#include "G4ThreeVector.hh"
#include <vector>

class TsForcedDetectionOrbit : public TsForcedDetectionProjection
{
public:
	TsForcedDetectionOrbit(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM,
						   TsScoringManager* scM, TsExtensionManager* eM,
						   G4String scorerName, G4String quantity,
						   G4String outFileName, G4bool isSubScorer);
	~TsForcedDetectionOrbit();

	G4bool ProcessHits(G4Step*, G4TouchableHistory*);

private:
	struct View {
		G4ThreeVector c;    // center of the scoring plane (collimator mid-plane)
		G4ThreeVector ex;   // pixel column direction (local x)
		G4ThreeVector ey;   // pixel row direction (local y) = +z
		G4ThreeVector ez;   // toward the detector (local z)
		G4double cz;        // c . ez, the plane's distance from the axis
	};
	std::vector<View> fViews;

	G4double fSurfaceHLX;     // half extent of each plane, like the single-view TsBox HLX/HLY
	G4double fSurfaceHLY;
	G4double fSurfaceHLZ;     // half thickness: the photon is scored on the face at local z = -HLZ
	G4double fMinRho2;        // (closest transverse approach of any plane)^2, the step pre-filter

	// Per-track record of which views this photon has already crossed. Geant4 tracks one photon
	// to completion before starting another, so (event, track) identifies the current owner.
	std::vector<char> fClosed;
	G4int fLastEventID;
	G4int fLastTrackID;

	void CheckShell(G4double rMinNeeded, G4double rMaxNeeded, G4double hlNeeded);
};

#endif
