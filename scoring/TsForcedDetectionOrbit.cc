// Scorer for ForcedDetectionOrbit
//
// One transport, every view of a SPECT orbit. See TsForcedDetectionOrbit.hh for the unbiasedness
// argument, the geometry and the view convention; the collimator model is
// TsForcedDetectionProjection's, called through ScoreProjected().

#include "TsForcedDetectionOrbit.hh"

#include "TsParameterManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4Gamma.hh"
#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Exception.hh"

#include <algorithm>
#include <cmath>

TsForcedDetectionOrbit::TsForcedDetectionOrbit(
	TsParameterManager* pM, TsMaterialManager* mM,
	TsGeometryManager* gM, TsScoringManager* scM,
	TsExtensionManager* eM,
	G4String scorerName, G4String quantity,
	G4String outFileName, G4bool isSubScorer)
: TsForcedDetectionProjection(pM, mM, gM, scM, eM, scorerName, quantity, outFileName, isSubScorer),
  fLastEventID(-1), fLastTrackID(-1)
{
	// --- Views ---
	if (!fPm->ParameterExists(GetFullParmName("ViewAngles")) ||
		!fPm->ParameterExists(GetFullParmName("ViewRadii"))) {
		G4cerr << "TsForcedDetectionOrbit: " << GetFullParmName("ViewAngles") << " and "
			   << GetFullParmName("ViewRadii") << " are required (one angle and one"
			   << " axis-to-collimator-face radius per view)." << G4endl;
		fPm->AbortSession(1);
	}
	const G4int nA = fPm->GetVectorLength(GetFullParmName("ViewAngles"));
	const G4int nR = fPm->GetVectorLength(GetFullParmName("ViewRadii"));
	if (nA != nR || nA < 1) {
		G4cerr << "TsForcedDetectionOrbit: ViewAngles has " << nA << " entries and ViewRadii "
			   << nR << "; they must match and be non-empty." << G4endl;
		fPm->AbortSession(1);
	}
	G4double* angles = fPm->GetDoubleVector(GetFullParmName("ViewAngles"), "Angle");
	G4double* radii  = fPm->GetDoubleVector(GetFullParmName("ViewRadii"), "Length");

	G4double axialCenter = 0.0;
	if (fPm->ParameterExists(GetFullParmName("ViewAxialCenter")))
		axialCenter = fPm->GetDoubleParameter(GetFullParmName("ViewAxialCenter"), "Length");

	// Plane extent defaults to the detector itself, which is what a single-view deck gets when it
	// sizes its TsBox to the detector. A photon crossing outside it was never seen by that deck.
	fSurfaceHLX = fDetectorHLX;
	if (fPm->ParameterExists(GetFullParmName("SurfaceHLX")))
		fSurfaceHLX = fPm->GetDoubleParameter(GetFullParmName("SurfaceHLX"), "Length");
	fSurfaceHLY = fDetectorHLY;
	if (fPm->ParameterExists(GetFullParmName("SurfaceHLY")))
		fSurfaceHLY = fPm->GetDoubleParameter(GetFullParmName("SurfaceHLY"), "Length");
	fSurfaceHLZ = 0.05 * mm;
	if (fPm->ParameterExists(GetFullParmName("SurfaceHLZ")))
		fSurfaceHLZ = fPm->GetDoubleParameter(GetFullParmName("SurfaceHLZ"), "Length");

	G4double minCz = 1.0e300, maxCz = 0.0, maxCorner = 0.0;
	for (G4int k = 0; k < nA; ++k) {
		const G4double b = angles[k];
		View v;
		v.ez = G4ThreeVector(-std::sin(b), -std::cos(b), 0.0);
		v.ex = G4ThreeVector(std::cos(b), -std::sin(b), 0.0);
		v.ey = G4ThreeVector(0.0, 0.0, 1.0);
		v.cz = radii[k] + fCollimatorLength / 2.0;
		v.c  = v.cz * v.ez + G4ThreeVector(0.0, 0.0, axialCenter);
		if (radii[k] <= 0.0) {
			G4cerr << "TsForcedDetectionOrbit: ViewRadii[" << k << "] = " << radii[k] / mm
				   << " mm; radii must be positive." << G4endl;
			fPm->AbortSession(1);
		}
		fViews.push_back(v);
		minCz = std::min(minCz, v.cz);
		maxCz = std::max(maxCz, v.cz);
		maxCorner = std::max(maxCorner, std::hypot(v.cz + fSurfaceHLZ, fSurfaceHLX));
	}
	const G4double minRho = minCz - fSurfaceHLZ;
	fMinRho2 = minRho * minRho;
	fClosed.assign(fViews.size(), 0);

	CheckShell(minRho, maxCorner, std::fabs(axialCenter) + fSurfaceHLY);

	G4cout << "TsForcedDetectionOrbit: " << fViews.size() << " views from one transport, planes at "
		   << minCz / mm << "-" << maxCz / mm << " mm from the axis (collimator mid-plane), "
		   << 2 * fSurfaceHLX / mm << " x " << 2 * fSurfaceHLY / mm << " mm each. DetectorID = view"
		   << " index. Each view is scored at the photon's first crossing of its plane; the photon"
		   << " is never killed here." << G4endl;
}


TsForcedDetectionOrbit::~TsForcedDetectionOrbit()
{;}


void TsForcedDetectionOrbit::CheckShell(G4double rMinNeeded, G4double rMaxNeeded, G4double hlNeeded)
{
	// The shell must contain every point of every plane, or crossings outside it are never seen
	// and the views they belong to come out low with nothing in the output to show it.
	const G4String comp = fPm->GetStringParameter(GetFullParmName("Component"));
	const G4String base = "Ge/" + comp + "/";
	G4String type = fPm->ParameterExists(base + "Type") ? fPm->GetStringParameter(base + "Type") : "";
	G4StrUtil::to_lower(type);
	if (type != "tscylinder") {
		G4cerr << "TsForcedDetectionOrbit WARNING: Component \"" << comp << "\" is not a TsCylinder,"
			   << " so its coverage of the scoring planes cannot be checked. Use a parallel-world"
			   << " TsCylinder with RMin <= " << rMinNeeded / mm << " mm, RMax >= " << rMaxNeeded / mm
			   << " mm and HL >= " << hlNeeded / mm << " mm, centered on the rotation axis." << G4endl;
		return;
	}
	const G4double rMin = fPm->ParameterExists(base + "RMin")
		? fPm->GetDoubleParameter(base + "RMin", "Length") : 0.0;
	const G4double rMax = fPm->GetDoubleParameter(base + "RMax", "Length");
	const G4double hl   = fPm->GetDoubleParameter(base + "HL", "Length");
	G4bool offAxis = false;
	for (const char* t : {"TransX", "TransY", "RotX", "RotY"}) {
		if (fPm->ParameterExists(base + t)) {
			const G4String unit = (t[0] == 'T') ? "Length" : "Angle";
			if (fPm->GetDoubleParameter(base + t, unit) != 0.0) offAxis = true;
		}
	}
	if (rMin > rMinNeeded || rMax < rMaxNeeded || hl < hlNeeded || offAxis) {
		G4ExceptionDescription ed;
		ed << "Shell \"" << comp << "\" does not contain every scoring plane.\n"
		   << "  need RMin <= " << rMinNeeded / mm << " mm (has " << rMin / mm << "), RMax >= "
		   << rMaxNeeded / mm << " mm (has " << rMax / mm << "), HL >= " << hlNeeded / mm
		   << " mm (has " << hl / mm << "), and no TransX/TransY/RotX/RotY"
		   << (offAxis ? " (one is set)" : "") << ".\n"
		   << "  Crossings outside the shell would be silently lost.";
		G4Exception("TsForcedDetectionOrbit::CheckShell", "SPECT_FDO_Shell", FatalException, ed);
	}
}


G4bool TsForcedDetectionOrbit::ProcessHits(G4Step* aStep, G4TouchableHistory*)
{
	if (!fIsActive) {
		fSkippedWhileInactive++;
		return false;
	}

	G4Track* track = aStep->GetTrack();
	if (track->GetDefinition() != G4Gamma::GammaDefinition()) return false;

	const G4StepPoint* pre  = aStep->GetPreStepPoint();
	const G4StepPoint* post = aStep->GetPostStepPoint();
	const G4ThreeVector p0 = pre->GetPosition();
	const G4ThreeVector p1 = post->GetPosition();

	// Pre-filter: every plane point lies at transverse distance >= minRho from the axis, and a
	// segment whose two ends are inside that disk stays inside it (the disk is convex).
	if (p0.x() * p0.x() + p0.y() * p0.y() < fMinRho2 &&
		p1.x() * p1.x() + p1.y() * p1.y() < fMinRho2) return false;

	const G4double E_k = pre->GetKineticEnergy();
	if (E_k <= 0.0) return false;

	// New photon: reopen every view.
	const G4int eventID = G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID();
	const G4int trackID = track->GetTrackID();
	if (eventID != fLastEventID || trackID != fLastTrackID) {
		std::fill(fClosed.begin(), fClosed.end(), 0);
		fLastEventID = eventID;
		fLastTrackID = trackID;
	}

	// A photon moves in a straight line along its pre-step direction for the whole step.
	const G4ThreeVector dir = pre->GetMomentumDirection();
	const G4ThreeVector seg = p1 - p0;
	const G4double weight = pre->GetWeight();
	const G4int scatterOrder =
		(track->GetVertexMomentumDirection().dot(dir) < 1.0 - 1e-9) ? 1 : 0;

	G4bool scored = false;
	for (size_t k = 0; k < fViews.size(); ++k) {
		if (fClosed[k]) continue;
		const View& v = fViews[k];
		// Signed distances of the two ends from the plane's front face (local z = -HLZ) and back
		// face (local z = +HLZ). The single-view TsBox sees a photon enter through one of these.
		const G4double z0 = (p0 - v.c).dot(v.ez);
		const G4double z1 = (p1 - v.c).dot(v.ez);
		G4double zFace;
		if (z0 < -fSurfaceHLZ && z1 >= -fSurfaceHLZ)      zFace = -fSurfaceHLZ;   // forward, front face
		else if (z0 > fSurfaceHLZ && z1 <= fSurfaceHLZ)   zFace =  fSurfaceHLZ;   // backward, back face
		else continue;

		const G4double t = (zFace - z0) / (z1 - z0);
		const G4ThreeVector q = p0 + t * seg - v.c;
		const G4double x = q.dot(v.ex);
		const G4double y = q.dot(v.ey);
		if (std::fabs(x) >= fSurfaceHLX || std::fabs(y) >= fSurfaceHLY) continue;   // missed the plate

		// First crossing of this view's surface: the single-view deck would kill the photon here,
		// scored or not, so this view is closed for the rest of the track either way.
		fClosed[k] = 1;
		if (zFace > 0.0) continue;   // entered from behind the detector: absorbed, never scored

		const G4ThreeVector localPos(x, y, zFace);
		const G4ThreeVector localDir(dir.dot(v.ex), dir.dot(v.ey), dir.dot(v.ez));
		if (ScoreProjected(E_k, weight, localPos, localDir, scatterOrder, (G4int)k)) scored = true;
	}
	return scored;
}
