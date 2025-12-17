/*
MIT License
Copyright (c) 2019 Erin Catto (Original 2D)
Copyright (c) 2025 Chris Giles (3D Port)
*/

#include "solver.h"
#include <iostream>
#include <vector>
#include <algorithm>

using namespace Eigen;

// ------------------------------------------------------------------------------------------------
// HELPER STRUCTURES
// ------------------------------------------------------------------------------------------------

struct ClipVertex
{
	Vector3f v;
	int feature; // Simple ID for warm starting
};

// ------------------------------------------------------------------------------------------------
// SAT HELPERS
// ------------------------------------------------------------------------------------------------

// Project a box onto an axis to find its interval [min, max]
static void projectBox(const Vector3f &halfSize, const Vector3f &pos, const Matrix3f &rot, const Vector3f &axis, float &min, float &max)
{
	// The extent is the sum of the projections of the basis vectors
	// radius = |axis . x_axis| * hx + |axis . y_axis| * hy + |axis . z_axis| * hz
	float r = halfSize.x() * std::abs(axis.dot(rot.col(0))) +
			  halfSize.y() * std::abs(axis.dot(rot.col(1))) +
			  halfSize.z() * std::abs(axis.dot(rot.col(2)));

	float centerProj = axis.dot(pos);
	min = centerProj - r;
	max = centerProj + r;
}

// Test a specific axis for overlap. Returns true if there is an overlap.
// Updates minPenetration and bestAxis if this is the new "best" separating axis.
static bool testAxis(const Vector3f &axis, int axisIndex,
					 const Vector3f &pA, const Matrix3f &RA, const Vector3f &hA,
					 const Vector3f &pB, const Matrix3f &RB, const Vector3f &hB,
					 float &minPenetration, int &bestAxis, Vector3f &bestAxisNormal)
{
	// Handle near-zero axes (can happen with parallel edges)
	if (axis.squaredNorm() < 1e-6f)
		return true;

	Vector3f n = axis.normalized();

	float minA, maxA, minB, maxB;
	projectBox(hA, pA, RA, n, minA, maxA);
	projectBox(hB, pB, RB, n, minB, maxB);

	// Check for separation
	if (maxA < minB || maxB < minA)
		return false;

	// Calculate overlap
	float d0 = maxA - minB;
	float d1 = maxB - minA;
	float overlap = std::min(d0, d1);

	if (overlap < minPenetration)
	{
		minPenetration = overlap;
		bestAxis = axisIndex;
		// Ensure normal points from A to B
		Vector3f d = pB - pA;
		bestAxisNormal = (d.dot(n) > 0.0f) ? n : -n;
	}
	return true;
}

// ------------------------------------------------------------------------------------------------
// EDGE-EDGE CONTACT GENERATION
// ------------------------------------------------------------------------------------------------

// Find the closest points on two line segments p1->q1 and p2->q2
static void closestPtSegmentSegment(const Vector3f &p1, const Vector3f &q1,
									const Vector3f &p2, const Vector3f &q2,
									Vector3f &c1, Vector3f &c2)
{
	Vector3f d1 = q1 - p1;
	Vector3f d2 = q2 - p2;
	Vector3f r = p1 - p2;
	float a = d1.dot(d1);
	float e = d2.dot(d2);
	float f = d2.dot(r);

	if (a <= 1e-6f && e <= 1e-6f)
	{
		c1 = p1;
		c2 = p2;
		return;
	}
	if (a <= 1e-6f)
	{
		c1 = p1;
		c2 = p2 + d2 * std::max(0.0f, std::min(1.0f, f / e));
		return;
	}
	if (e <= 1e-6f)
	{
		c2 = p2;
		c1 = p1 + d1 * std::max(0.0f, std::min(1.0f, -d1.dot(r) / a));
		return;
	}

	float c = d1.dot(r);
	float b = d1.dot(d2);
	float denom = a * e - b * b;

	float s = (denom != 0.0f) ? std::max(0.0f, std::min(1.0f, (b * f - c * e) / denom)) : 0.0f;
	float t = (b * s + f) / e;

	if (t < 0.0f)
	{
		t = 0.0f;
		s = std::max(0.0f, std::min(1.0f, -c / a));
	}
	else if (t > 1.0f)
	{
		t = 1.0f;
		s = std::max(0.0f, std::min(1.0f, (b - c) / a));
	}

	c1 = p1 + d1 * s;
	c2 = p2 + d2 * t;
}

// ------------------------------------------------------------------------------------------------
// FACE-FACE CONTACT GENERATION (CLIPPING)
// ------------------------------------------------------------------------------------------------

// Get the face of a box that is most anti-parallel to a given normal
static void getIncidentFace(const Vector3f &h, const Vector3f &pos, const Matrix3f &rot, const Vector3f &normal, ClipVertex outVertices[4])
{
	// 1. Find the local normal
	Vector3f localNormal = rot.transpose() * (-normal); // Inverse rotate

	// 2. Find the index of the most anti-parallel face (largest absolute component)
	int axis = 0;
	if (std::abs(localNormal.y()) > std::abs(localNormal.x()))
		axis = 1;
	if (std::abs(localNormal.z()) > std::abs(localNormal.x()) && std::abs(localNormal.z()) > std::abs(localNormal.y()))
		axis = 2;

	// 3. Determine sign (positive or negative face along that axis)
	float sign = (localNormal(axis) > 0.0f) ? 1.0f : -1.0f;

	// 4. Extract the 4 corners of that face in Local Space
	//    Based on the axis, we fix one coordinate and permute the others.
	//    Box dimensions: x=0, y=1, z=2

	// Basis vectors for the face
	float s[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}}; // CCW winding

	for (int i = 0; i < 4; ++i)
	{
		Vector3f v;
		if (axis == 0)
		{ // X-Face
			v = Vector3f(h.x() * sign, h.y() * s[i][0], h.z() * s[i][1]);
		}
		else if (axis == 1)
		{ // Y-Face
			v = Vector3f(h.x() * s[i][0], h.y() * sign, h.z() * s[i][1]);
		}
		else
		{ // Z-Face
			v = Vector3f(h.x() * s[i][0], h.y() * s[i][1], h.z() * sign);
		}
		// Transform to World Space
		outVertices[i].v = pos + rot * v;
		outVertices[i].feature = axis; // Simple feature tracking
	}
}

// Sutherland-Hodgman Clipping
// Clips a polygon against a plane (defined by normal and offset)
static int clipPolygonToPlane(const ClipVertex *inVertices, int inCount, ClipVertex *outVertices, const Vector3f &normal, float offset)
{
	if (inCount == 0)
		return 0;

	int outCount = 0;
	ClipVertex v1 = inVertices[inCount - 1];
	float d1 = normal.dot(v1.v) - offset;

	for (int i = 0; i < inCount; ++i)
	{
		ClipVertex v2 = inVertices[i];
		float d2 = normal.dot(v2.v) - offset;

		if (d1 <= 0.0f && d2 <= 0.0f)
		{
			// Both inside -> Keep v2
			outVertices[outCount++] = v2;
		}
		else if (d1 <= 0.0f && d2 > 0.0f)
		{
			// Leaving -> Intersection
			float t = d1 / (d1 - d2);
			ClipVertex vInt;
			vInt.v = v1.v + (v2.v - v1.v) * t;
			vInt.feature = v1.feature; // Propagate feature
			outVertices[outCount++] = vInt;
		}
		else if (d1 > 0.0f && d2 <= 0.0f)
		{
			// Entering -> Intersection + v2
			float t = d1 / (d1 - d2);
			ClipVertex vInt;
			vInt.v = v1.v + (v2.v - v1.v) * t;
			vInt.feature = v1.feature;
			outVertices[outCount++] = vInt;
			outVertices[outCount++] = v2;
		}

		v1 = v2;
		d1 = d2;
	}
	return outCount;
}

// ------------------------------------------------------------------------------------------------
// MAIN COLLISION ROUTINE
// ------------------------------------------------------------------------------------------------

#define COLLIDE_DEBUG 0

int Manifold::collide(Rigid *bodyA, Rigid *bodyB, Contact *contacts)
{
	// Cast to Box* to access size member (OBB collision only works with boxes)
	Box *boxA = static_cast<Box *>(bodyA);
	Box *boxB = static_cast<Box *>(bodyB);

	Vector3f pA = bodyA->pose.position;
	Vector3f pB = bodyB->pose.position;
	Matrix3f RA = bodyA->pose.orientation.toRotationMatrix();
	Matrix3f RB = bodyB->pose.orientation.toRotationMatrix();
	Vector3f hA = boxA->size * 0.5f;
	Vector3f hB = boxB->size * 0.5f;

#if COLLIDE_DEBUG
	// Print every frame for step-through debugging
	bool shouldLog = true;
#endif

	float minPen = INFINITY;
	int bestAxis = -1;
	Vector3f normal = Vector3f::Zero();

	// 1. SAT Loop (15 axes)
	// Face axes A (0,1,2)
	for (int i = 0; i < 3; ++i)
		if (!testAxis(RA.col(i), i, pA, RA, hA, pB, RB, hB, minPen, bestAxis, normal))
			return 0;

	// Face axes B (3,4,5)
	for (int i = 0; i < 3; ++i)
		if (!testAxis(RB.col(i), i + 3, pA, RA, hA, pB, RB, hB, minPen, bestAxis, normal))
			return 0;

	// Edge-Edge axes (6..14)
	//
	for (int i = 0; i < 3; ++i)
	{
		for (int j = 0; j < 3; ++j)
		{
			Vector3f axis = RA.col(i).cross(RB.col(j));
			if (!testAxis(axis, 6 + i * 3 + j, pA, RA, hA, pB, RB, hB, minPen, bestAxis, normal))
				return 0;
		}
	}

	// 2. Contact Generation
	int numContacts = 0;

#if COLLIDE_DEBUG
	if (shouldLog)
	{
		std::cout << "=== SAT Result ===" << std::endl;
		std::cout << "bestAxis: " << bestAxis << " (";
		if (bestAxis < 3)
			std::cout << "FaceA axis " << bestAxis;
		else if (bestAxis < 6)
			std::cout << "FaceB axis " << (bestAxis - 3);
		else
			std::cout << "Edge-Edge";
		std::cout << ")" << std::endl;
		std::cout << "minPen: " << minPen << std::endl;
		std::cout << "normal: " << normal.transpose() << std::endl;
		std::cout << "pA: " << pA.transpose() << " hA: " << hA.transpose() << std::endl;
		std::cout << "pB: " << pB.transpose() << " hB: " << hB.transpose() << std::endl;
		std::cout << std::flush;
	}
#endif

	// Add small bias to separate face contacts from edge contacts
	// If the penetration is very small, we might prefer face-face logic for stability

	if (bestAxis < 6)
	{
		// --- FACE-FACE CONTACT ---
		// Identify Reference Face and Incident Face
		Rigid *refBody = (bestAxis < 3) ? bodyA : bodyB;
		Rigid *incBody = (bestAxis < 3) ? bodyB : bodyA;
		Matrix3f RRef = (bestAxis < 3) ? RA : RB;
		Matrix3f RInc = (bestAxis < 3) ? RB : RA;
		Vector3f pRef = (bestAxis < 3) ? pA : pB;
		Vector3f pInc = (bestAxis < 3) ? pB : pA;
		Vector3f hRef = (bestAxis < 3) ? hA : hB;
		Vector3f hInc = (bestAxis < 3) ? hB : hA;

		// Ensure normal points from Reference to Incident
		// If bestAxis < 3, normal is A->B. Ref is A. Normal is Ref->Inc. Correct.
		// If bestAxis >= 3, normal is A->B. Ref is B. Normal is Inc->Ref. Need flip.
		Vector3f refNormal = normal;
		if (bestAxis >= 3)
			refNormal = -normal;

		// Defensive check: ensure refNormal points from reference toward incident
		Vector3f toInc = pInc - pRef;
		if (refNormal.dot(toInc) < 0.0f)
			refNormal = -refNormal;

		// Get Incident Face Vertices (in World Space)
		ClipVertex incidentPoly[8]; // Max 8 after clipping
		getIncidentFace(hInc, pInc, RInc, refNormal, incidentPoly);
		int vertexCount = 4;

#if COLLIDE_DEBUG
		if (shouldLog)
		{
			std::cout << "Incident face vertices:" << std::endl;
			for (int i = 0; i < 4; ++i)
				std::cout << "  v" << i << ": " << incidentPoly[i].v.transpose() << std::endl;
		}
#endif

		// Clip against the 4 side planes of the Reference Face
		// We work in Reference Body's local space for simpler plane definitions?
		// Actually, let's keep it in World Space but use Reference Axes.

		Vector3f sideNormals[4];
		float sideOffsets[4];

		// Find which local axis is the reference normal
		Vector3f localRefNormal = RRef.transpose() * refNormal;
		int refAxisIdx = 0;
		if (std::abs(localRefNormal.y()) > std::abs(localRefNormal.x()))
			refAxisIdx = 1;
		if (std::abs(localRefNormal.z()) > std::abs(localRefNormal.x()) && std::abs(localRefNormal.z()) > std::abs(localRefNormal.y()))
			refAxisIdx = 2;

#if COLLIDE_DEBUG
		if (shouldLog)
		{
			std::cout << "refAxisIdx: " << refAxisIdx << " localRefNormal: " << localRefNormal.transpose() << std::endl;
			std::cout << "hRef: " << hRef.transpose() << std::endl;
		}
#endif

		// Define the 4 side planes of the Reference Box
		int planeIdx = 0;
		for (int i = 0; i < 3; ++i)
		{
			if (i == refAxisIdx)
				continue;

			Vector3f n = RRef.col(i);									  // Positive axis
			float sign = (localRefNormal(refAxisIdx) > 0) ? 1.0f : -1.0f; // Doesn't matter for side planes

			// Plane +
			sideNormals[planeIdx] = n;
			sideOffsets[planeIdx] = n.dot(pRef + n * hRef(i));
			planeIdx++;

			// Plane -
			sideNormals[planeIdx] = -n;
			sideOffsets[planeIdx] = (-n).dot(pRef - n * hRef(i));
			planeIdx++;
		}

		ClipVertex clippedPoly[8];

#if COLLIDE_DEBUG
		if (shouldLog)
		{
			std::cout << "Side planes:" << std::endl;
			for (int i = 0; i < 4; ++i)
				std::cout << "  plane" << i << ": n=" << sideNormals[i].transpose() << " offset=" << sideOffsets[i] << std::endl;
		}
#endif

		// Clip loop
		for (int i = 0; i < 4; ++i)
		{
			int newCount = clipPolygonToPlane(incidentPoly, vertexCount, clippedPoly, sideNormals[i], sideOffsets[i]); // Clip inward (keep material)
																													   // Wait, clipPolygonToPlane keeps points BEHIND the plane (dot - offset <= 0).
																													   // Our side planes point OUTWARD. So we want to keep points BEHIND the outward normal.
																													   // Correct.

#if COLLIDE_DEBUG
			if (shouldLog)
				std::cout << "After clip " << i << ": " << newCount << " vertices" << std::endl;
#endif

			if (newCount == 0)
				return 0;

			// Swap buffers
			vertexCount = newCount;
			for (int k = 0; k < newCount; ++k)
				incidentPoly[k] = clippedPoly[k];
		}

#if COLLIDE_DEBUG
		if (shouldLog)
		{
			std::cout << "After clipping, " << vertexCount << " vertices:" << std::endl;
			for (int i = 0; i < vertexCount; ++i)
				std::cout << "  v" << i << ": " << incidentPoly[i].v.transpose() << std::endl;
		}
#endif

		// Final Filter: Keep only points behind the Reference Face Plane
		// Note: The reference face plane might push the points OUT if we only clip.
		// We actually want points that are penetrating the reference face.
		// Reference Normal points OUT of Ref.
		// We want points where (P - RefCenter) . Normal < hRef
		// Or simply: depth = (P . Normal) - (RefFacePlane) <= 0?
		// Actually, we want to KEEP points that are *below* the reference face surface.

		float refFaceOffset = refNormal.dot(pRef) + hRef(refAxisIdx); // Plane equation of face surface

#if COLLIDE_DEBUG
		if (shouldLog)
		{
			std::cout << "refNormal: " << refNormal.transpose() << std::endl;
			std::cout << "refFaceOffset: " << refFaceOffset << " (pRef=" << pRef.transpose() << " hRef[" << refAxisIdx << "]=" << hRef(refAxisIdx) << ")" << std::endl;
		}
#endif

		for (int i = 0; i < vertexCount; ++i)
		{
			float dist = refNormal.dot(incidentPoly[i].v) - refFaceOffset;

#if COLLIDE_DEBUG
			if (shouldLog)
				std::cout << "  Vertex " << i << ": dist=" << dist << " (threshold 0.01)" << std::endl;
#endif

			// If strictly below (or within epsilon), it's a contact
			if (dist <= 0.01f) // slight epsilon
			{
				if (numContacts >= 4)
					break; // Limit contacts per manifold (4 for 3D face-face)

				contacts[numContacts].normal = normal; // Always A->B
				contacts[numContacts].feature.value = incidentPoly[i].feature;

				// Debug info
				contacts[numContacts].type = (bestAxis < 3) ? Manifold::CONTACT_FACE_A : Manifold::CONTACT_FACE_B;
				contacts[numContacts].axisIndex = bestAxis;

				// Calculate rA and rB (Local offsets from COM)
				// World Point is incidentPoly[i].v
				// But we want the point projected onto the reference face for stability?
				// VBD works well with the penetration depth directly.

				Vector3f contactPoint = incidentPoly[i].v - refNormal * dist; // Project onto surface

				contacts[numContacts].rA = contactPoint - pA;
				contacts[numContacts].rB = contactPoint - pB;

				// Penetration depth (positive for VBD C0)
				// VBD expects C >= 0 for separation?
				// In manifold.cpp: C0.x = penetration + margin.
				// Distance 'dist' is negative for penetration.
				// So penetration = -dist.

				contacts[numContacts].C0 = Vector3f(-dist + COLLISION_MARGIN, 0.0f, 0.0f);

#if COLLIDE_DEBUG
				if (shouldLog)
					std::cout << "    -> CONTACT " << numContacts << " at " << contactPoint.transpose() << std::endl;
#endif

				numContacts++;
			}
		}

#if COLLIDE_DEBUG
		if (shouldLog)
			std::cout << "Total face contacts: " << numContacts << std::endl;
#endif
	}
	else
	{
		// --- EDGE-EDGE CONTACT ---
		// Decode the edge pair index from bestAxis (6 + i*3 + j)
		int code = bestAxis - 6;
		int axisA = code / 3;
		int axisB = code % 3;

		Vector3f nA = RA.col(axisA);
		Vector3f nB = RB.col(axisB);

		// Find the specific edges on the perimeter that are closest
		// (The ones that create the separating axis direction)

		// Center of edge A?
		// We need to find which of the 4 edges parallel to axisA is the one involved.
		// Project center difference onto the other axes.
		Vector3f d = pB - pA;

		// For Body A, we want the edge that maximizes dot(n, support).
		// Normal points A->B. Support A is in direction Normal.
		// Support B is in direction -Normal.

		auto getEdge = [&](Box *body, int axisIdx, Vector3f dir, Vector3f &p1, Vector3f &p2)
		{
			Matrix3f R = body->pose.orientation.toRotationMatrix();
			Vector3f h = body->size * 0.5f;
			Vector3f localDir = R.transpose() * dir;

			// Find face signs for the other two axes
			Vector3f s = Vector3f::Zero();
			for (int i = 0; i < 3; ++i)
			{
				if (i == axisIdx)
					continue;
				s(i) = (localDir(i) > 0) ? h(i) : -h(i);
			}

			// Edge runs along axisIdx
			// Center of edge in local space:
			Vector3f edgeCenter = s;

			Vector3f localP1 = edgeCenter;
			localP1(axisIdx) = h(axisIdx);
			Vector3f localP2 = edgeCenter;
			localP2(axisIdx) = -h(axisIdx);

			p1 = body->pose.position + R * localP1;
			p2 = body->pose.position + R * localP2;
		};

		Vector3f p1A, p2A, p1B, p2B;
		getEdge(boxA, axisA, normal, p1A, p2A);
		getEdge(boxB, axisB, -normal, p1B, p2B);

		Vector3f cA, cB;
		closestPtSegmentSegment(p1A, p2A, p1B, p2B, cA, cB);

		// Average contact point
		Vector3f contactPt = (cA + cB) * 0.5f;

		contacts[0].normal = normal;
		contacts[0].rA = contactPt - pA;
		contacts[0].rB = contactPt - pB;
		contacts[0].feature.value = 100; // arbitrary

		// Debug info
		contacts[0].type = Manifold::CONTACT_EDGE;
		contacts[0].axisIndex = bestAxis;

		// Depth
		contacts[0].C0 = Vector3f(minPen + COLLISION_MARGIN, 0.0f, 0.0f);
		numContacts = 1;
	}

	return numContacts;
}