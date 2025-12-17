/*
 * Copyright (c) 2025 Chris Giles
 *
 * Permission to use, copy, modify, distribute and sell this software
 * and its documentation for any purpose is hereby granted without fee,
 * provided that the above copyright notice appear in all copies.
 * Chris Giles makes no representations about the suitability
 * of this software for any purpose.
 * It is provided "as is" without express or implied warranty.
 */

#include "solver.h"
#include "renderer.h"
#include <iostream>
#include <algorithm>

using namespace Eigen;

// Helper to build an orthonormal basis from a normal vector
// Returns two tangents (u, v) perpendicular to n
// Required by initialize() to set up friction rows
static void computeBasis(const Vector3f &n, Vector3f &u, Vector3f &v)
{
    if (std::abs(n.x()) >= 0.57735f)
        u = Vector3f(n.y(), -n.x(), 0.0f);
    else
        u = Vector3f(0.0f, n.z(), -n.y());

    u.normalize();
    v = n.cross(u).normalized();
}

Manifold::Manifold(Solver *solver, Rigid *bodyA, Rigid *bodyB)
    : Force(solver, bodyA, bodyB), numContacts(0)
{
    // Force constructor already sets proper defaults:
    // stiffness = INFINITY (hard constraint)
    // fmin = -INFINITY, fmax = INFINITY
    // lambda = 0, penalty = 0
    //
    // The actual bounds for contact (fmin=0 for normal, friction cone)
    // are set dynamically in computeConstraint() based on the current forces
}

bool Manifold::initialize()
{
    // 1. Calculate combined friction
    friction = std::sqrt(bodyA->friction * bodyB->friction);

    // 2. Backup previous frame's warm-start data
    Contact oldContacts[4];
    float oldPenalty[MAX_ROWS];
    float oldLambda[MAX_ROWS];
    bool oldStick[4];
    int oldNumContacts = numContacts;

    for (int i = 0; i < 4; ++i)
    {
        oldContacts[i] = contacts[i];
        oldStick[i] = contacts[i].stick;
    }
    for (int i = 0; i < MAX_ROWS; ++i)
    {
        oldPenalty[i] = penalty[i];
        oldLambda[i] = lambda[i];
    }

    // 3. Run Collision Detection (SAT/Clipping)
    // This calls the static collide() function you already implemented
    numContacts = collide(bodyA, bodyB, contacts);

    // 4. Warm-start: Match new contacts to old ones based on feature IDs
    for (int i = 0; i < numContacts; i++)
    {
        int base = i * 3; // 3 rows per contact

        // Default to zero
        penalty[base + 0] = penalty[base + 1] = penalty[base + 2] = 0.0f;
        lambda[base + 0] = lambda[base + 1] = lambda[base + 2] = 0.0f;

        for (int j = 0; j < oldNumContacts; j++)
        {
            if (contacts[i].feature.value == oldContacts[j].feature.value)
            {
                int oldBase = j * 3;

                // Feature matched: Copy accumulated impulses (lambda) and penalty stiffness
                penalty[base + 0] = oldPenalty[oldBase + 0]; // Normal
                penalty[base + 1] = oldPenalty[oldBase + 1]; // Tangent u
                penalty[base + 2] = oldPenalty[oldBase + 2]; // Tangent v
                lambda[base + 0] = oldLambda[oldBase + 0];
                lambda[base + 1] = oldLambda[oldBase + 1];
                lambda[base + 2] = oldLambda[oldBase + 2];
                contacts[i].stick = oldStick[j];

                // If it was sticking previously, assume the contact points haven't drifted
                // This improves stability for static stacking
                if (oldStick[j])
                {
                    contacts[i].rA = oldContacts[j].rA;
                    contacts[i].rB = oldContacts[j].rB;
                }
            }
        }
    }

    // 5. Precompute Jacobians (Spatial Vectors)
    for (int i = 0; i < numContacts; i++)
    {
        Vector3f n = contacts[i].normal; // Normal A->B
        Vector3f rA = contacts[i].rA;    // Offset from COM A to contact
        Vector3f rB = contacts[i].rB;    // Offset from COM B to contact

        // Compute tangent direction 'u' for friction
        Vector3f u, v;
        computeBasis(n, u, v);

        // --- Row 0: Normal Constraint (Non-penetration) ---
        // C = penetration depth (positive when penetrating)
        // ∂C/∂x_A = +n (moving A in +n direction increases separation)
        // ∂C/∂x_B = -n (moving B in -n direction increases separation)
        contacts[i].JAn.head<3>() = n;
        contacts[i].JAn.tail<3>() = rA.cross(n);
        contacts[i].JBn.head<3>() = -n;
        contacts[i].JBn.tail<3>() = -rB.cross(n);

        // --- Row 1: Friction Constraint (Tangent u) ---
        contacts[i].JAt.head<3>() = u;
        contacts[i].JAt.tail<3>() = rA.cross(u);
        contacts[i].JBt.head<3>() = -u;
        contacts[i].JBt.tail<3>() = -rB.cross(u);

        // --- Row 2: Friction Constraint (Tangent v) --- (Paper Eq. 15)
        contacts[i].JAb.head<3>() = v;
        contacts[i].JAb.tail<3>() = rA.cross(v);
        contacts[i].JBb.head<3>() = -v;
        contacts[i].JBb.tail<3>() = -rB.cross(v);
    }

    return numContacts > 0;
}

void Manifold::computeConstraint(float alpha)
{
    // Paper Section 3.6 (Eq. 18): α prevents explosive error correction for PERSISTING contacts
    // For NEW contacts (no warm-started lambda), we need full penetration response (α=0)
    // For PERSISTING contacts, use α=0.95 to gradually correct accumulated error
    const float persistAlpha = 0.95f; // Paper: α = 0.95 for persisting contacts

    for (int i = 0; i < numContacts; i++)
    {
        int base = i * 3; // 3 rows per contact (Paper Eq. 15)

        // Determine if this is a new or persisting contact based on warm-started lambda
        // If lambda > 0 or penalty > PENALTY_MIN, contact persisted and has accumulated impulse
        bool isNewContact = (std::abs(lambda[base + 0]) < 1e-6f) && (penalty[base + 0] <= PENALTY_MIN + 1e-6f);
        float contactAlpha = isNewContact ? 0.0f : persistAlpha;

        // Retrieve 6DOF displacement vectors (Linear + Angular) from Initial Pose
        Vector6f dpA = bodyA->pose.getDelta(bodyA->initial);
        Vector6f dpB = bodyB->pose.getDelta(bodyB->initial);

        // --- 1. Normal Constraint (Index base + 0) ---
        // C = C0 * (1 - α) + J * Δx  (Paper Eq. 18)
        // New contacts: α=0, full C0 used for immediate response
        // Persisting: α=0.95, only 5% of accumulated error corrected per frame
        float C_normal = contacts[i].C0.x() * (1.0f - contactAlpha);
        C_normal += contacts[i].JAn.dot(dpA) + contacts[i].JBn.dot(dpB);
        C[base + 0] = C_normal;

        // --- 2. Friction Constraint Tangent u (Index base + 1) ---
        float C_friction_u = contacts[i].C0.y() * (1.0f - contactAlpha);
        C_friction_u += contacts[i].JAt.dot(dpA) + contacts[i].JBt.dot(dpB);
        C[base + 1] = C_friction_u;

        // --- 3. Friction Constraint Tangent v (Index base + 2) ---
        float C_friction_v = contacts[i].C0.z() * (1.0f - contactAlpha);
        C_friction_v += contacts[i].JAb.dot(dpA) + contacts[i].JBb.dot(dpB);
        C[base + 2] = C_friction_v;

        // --- 4. Update Friction Limits (Coulomb Cone) ---
        // Paper Section 3.3: ||λ_tb^+|| ≤ μ * λ_n^+
        // Use λ^+ = k*C + λ (the force that will be applied this iteration)
        float lambdaPlus_n = penalty[base + 0] * C[base + 0] + lambda[base + 0];
        float normalImpulse = std::max(0.0f, lambdaPlus_n); // Normal can only push
        float frictionBound = normalImpulse * friction;

        // Apply limits to the Normal Row (only pushes, never pulls)
        fmin[base + 0] = 0.0f;
        fmax[base + 0] = INFINITY;

        // Apply limits to both Friction Rows
        fmin[base + 1] = -frictionBound;
        fmax[base + 1] = frictionBound;
        fmin[base + 2] = -frictionBound;
        fmax[base + 2] = frictionBound;

        // --- 5. Check Sticking State ---
        // If friction force is within cone (and movement is small), mark as sticking
        float frictionMag = std::sqrt(lambda[base + 1] * lambda[base + 1] +
                                      lambda[base + 2] * lambda[base + 2]);
        contacts[i].stick = (frictionMag < frictionBound) &&
                            (std::abs(contacts[i].C0.y()) < STICK_THRESH) &&
                            (std::abs(contacts[i].C0.z()) < STICK_THRESH);
    }
}

void Manifold::computeDerivatives(Rigid *body)
{
    // Populate the flattened 'J' array used by the Solver main loop
    for (int i = 0; i < numContacts; i++)
    {
        int base = i * 3; // 3 rows per contact

        if (body == bodyA)
        {
            J[base + 0] = contacts[i].JAn; // Normal Row
            J[base + 1] = contacts[i].JAt; // Friction Row (tangent u)
            J[base + 2] = contacts[i].JAb; // Friction Row (tangent v)
        }
        else if (body == bodyB)
        {
            J[base + 0] = contacts[i].JBn;
            J[base + 1] = contacts[i].JBt;
            J[base + 2] = contacts[i].JBb;
        }
    }
}

// Helper to get face vertices for a box
static void getBoxFaceVertices(const Box *box, int axisIdx, bool positiveFace, Vector3f outVerts[4])
{
    Vector3f h = box->size * 0.5f;
    Matrix3f R = box->pose.orientation.toRotationMatrix();
    Vector3f p = box->pose.position;

    float sign = positiveFace ? 1.0f : -1.0f;
    float s[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}}; // CCW winding

    for (int i = 0; i < 4; ++i)
    {
        Vector3f v;
        if (axisIdx == 0) // X-Face
            v = Vector3f(h.x() * sign, h.y() * s[i][0], h.z() * s[i][1]);
        else if (axisIdx == 1) // Y-Face
            v = Vector3f(h.x() * s[i][0], h.y() * sign, h.z() * s[i][1]);
        else // Z-Face
            v = Vector3f(h.x() * s[i][0], h.y() * s[i][1], h.z() * sign);

        outVerts[i] = p + R * v;
    }
}

void Manifold::draw() const
{
    if (!SHOW_CONTACTS)
        return;

    // Colors for different contact types
    Vector3f colorFaceA(1.0f, 0.5f, 0.0f);    // Orange - Face of body A (reference)
    Vector3f colorFaceB(0.0f, 1.0f, 1.0f);    // Cyan - Face of body B (reference)
    Vector3f colorEdge(1.0f, 0.0f, 1.0f);     // Magenta - Edge-edge
    Vector3f colorIncident(1.0f, 1.0f, 0.0f); // Yellow - Incident face

    std::vector<LineVertex> points;
    std::vector<LineVertex> lines;
    points.reserve(numContacts * 2);
    lines.reserve(numContacts * 10);

    float normalLength = 0.5f;

    // Draw the reference face (only once, from first contact)
    if (numContacts > 0 && contacts[0].type != CONTACT_EDGE)
    {
        bool isFaceA = (contacts[0].type == CONTACT_FACE_A);
        Box *refBody = static_cast<Box *>(isFaceA ? bodyA : bodyB);
        Box *incBody = static_cast<Box *>(isFaceA ? bodyB : bodyA);
        int refAxisIdx = contacts[0].axisIndex % 3;

        // Determine if it's the positive or negative face
        // The normal points from A to B, so for FaceA reference, the contact face
        // is the one facing toward B (positive if normal is positive direction)
        Vector3f refNormal = contacts[0].normal;
        if (!isFaceA)
            refNormal = -refNormal; // For FaceB, normal points B->A, so flip to get B's outward normal

        Vector3f localRefNormal = refBody->pose.orientation.toRotationMatrix().transpose() * refNormal;
        bool positiveFace = (localRefNormal(refAxisIdx) > 0);

        Vector3f refColor = isFaceA ? colorFaceA : colorFaceB;

        // Draw reference face outline
        Vector3f refVerts[4];
        getBoxFaceVertices(refBody, refAxisIdx, positiveFace, refVerts);

        for (int j = 0; j < 4; ++j)
        {
            lines.push_back({refVerts[j], refColor});
            lines.push_back({refVerts[(j + 1) % 4], refColor});
        }
        // Draw diagonal for visibility
        lines.push_back({refVerts[0], refColor});
        lines.push_back({refVerts[2], refColor});

        // Draw incident face (the face of the other body being clipped)
        // Find which face of incBody is most anti-parallel to refNormal
        Vector3f incLocalNormal = incBody->pose.orientation.toRotationMatrix().transpose() * (-refNormal);
        int incAxisIdx = 0;
        if (std::abs(incLocalNormal.y()) > std::abs(incLocalNormal.x()))
            incAxisIdx = 1;
        if (std::abs(incLocalNormal.z()) > std::abs(incLocalNormal(incAxisIdx)))
            incAxisIdx = 2;
        bool incPositiveFace = (incLocalNormal(incAxisIdx) > 0);

        Vector3f incVerts[4];
        getBoxFaceVertices(incBody, incAxisIdx, incPositiveFace, incVerts);

        for (int j = 0; j < 4; ++j)
        {
            lines.push_back({incVerts[j], colorIncident});
            lines.push_back({incVerts[(j + 1) % 4], colorIncident});
        }
        // Draw diagonal for visibility
        lines.push_back({incVerts[0], colorIncident});
        lines.push_back({incVerts[2], colorIncident});
    }

    for (int i = 0; i < numContacts; i++)
    {
        // Choose color based on contact type
        Vector3f color;
        switch (contacts[i].type)
        {
        case CONTACT_FACE_A:
            color = colorFaceA;
            break;
        case CONTACT_FACE_B:
            color = colorFaceB;
            break;
        case CONTACT_EDGE:
            color = colorEdge;
            break;
        default:
            color = Vector3f(1.0f, 1.0f, 1.0f);
        }

        // Visualize the contact points in World Space
        Vector3f pA = bodyA->pose.position + contacts[i].rA;
        Vector3f pB = bodyB->pose.position + contacts[i].rB;
        Vector3f contactPt = (pA + pB) * 0.5f;

        // Draw points on both bodies
        points.push_back({pA, color});
        points.push_back({pB, color});

        // Draw contact normal (white line from contact point)
        Vector3f normalEnd = contactPt + contacts[i].normal * normalLength;
        lines.push_back({contactPt, Vector3f(1.0f, 1.0f, 1.0f)});
        lines.push_back({normalEnd, Vector3f(1.0f, 1.0f, 1.0f)});
    }

    g_Renderer->drawPoints(points, 8.0f);
    g_Renderer->drawLines(lines, 3.0f);
}